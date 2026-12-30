function file = run_ipopt(srcFile, startFrom, tag, extra)
%RUN_IPOPT  저장된 해와 같은 문제 (설정 · 격자 · 제약 · 목적) 를 IPOPT 로 다시 풂. 천이 · 역천이 공용.
%   file = RUN_IPOPT(srcFile, startFrom, tag, extra)
%     srcFile    해 파일 이름 (두 Results 폴더에서 찾음) 또는 경로
%     startFrom  'sol' 저장된 해에서 출발, 'start' 그 해를 풀 때 쓴 출발점에서 출발
%     tag        결과 이름 꼬리 : <srcFile>_ipopt<tag>.mat · _log.txt  (이미 있으면 멈춤)
%     extra      prob 에 덧붙일 설정 (예 struct('maxIter', 300))
%   예 : run_ipopt('Gravity_original_v4', 'sol', '_fromSol')
if nargin < 2 || isempty(startFrom), startFrom = 'sol'; end
if nargin < 3, tag = ''; end
if nargin < 4, extra = struct(); end
cap = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(cap);   path_bridge();
addpath(fullfile(cap, 'Transition', 'Runner'), fullfile(cap, 'BackTransition', 'Runner'));   % 재생 판정
[~, name] = fileparts(srcFile);
if ~isfile(srcFile)
    dirs = {fullfile(cap, 'Transition', 'Results'), fullfile(cap, 'BackTransition', 'Results')};
    hit  = find(cellfun(@(d) isfile(fullfile(d, [name '.mat'])), dirs), 1);
    if isempty(hit), error('run_ipopt:file', '해 파일 없음 : %s', srcFile); end
    srcFile = fullfile(dirs{hit}, [name '.mat']);
end
file = fullfile(fileparts(srcFile), [name '_ipopt' tag '.mat']);
logFile = strrep(file, '.mat', '_log.txt');
if isfile(file) || isfile(logFile), error('run_ipopt:exists', '결과 파일이 이미 있음 : %s', file); end

W = load(srcFile, 'sol', 'info');
isBack = isfield(W.info.prob, 'landing');
prob = W.info.prob;
if strcmp(startFrom, 'sol'), prob.warmStart = W.sol; end
if isfield(extra, 'warmStart'), startFrom = 'extra.warmStart'; end
prob.buildOnly = false;   prob.checkGrad = false;   prob.verbose = 'off';   prob.replay = false;   prob.parJac = 0;
prob.maxIter = 500;   prob.ipopt = struct('max_wall_time', 600);   prob.logFile = logFile;
fe = fieldnames(extra);
for k = 1:numel(fe), prob.(fe{k}) = extra.(fe{k}); end

if isBack, P = back_transition_problem(W.info.p, prob); else, P = transition_problem(W.info.p, prob); end
[sol, info] = ipopt_solver(P);
prob = info.prob;                                 % 자유 T 면 푼 T 로 바뀐 설정
saveInfo = rmfield(info, intersect(fieldnames(info), {'nlc', 'obj'}));   % 함수 핸들은 문제 전체를 끌고 저장됨
save(file, 'sol', 'prob', 'saveInfo');
try
    [sol.replay, sol.pass, sol.report] = P.replay(sol, P.p, prob);
catch err
    fprintf('재생 판정 실패 : %s\n', err.message);
end
Pb = P;   Pb.prob.buildOnly = true;   Pb.prob.logFile = '';
[~, i0] = fmincon_solver(Pb);
[J0, ~, a0] = planObjectiveG(P.V0, P);   [J1, ~, a1] = planObjectiveG(info.sc.*info.Vh, P);
[c0, e0] = i0.nlc(i0.Vh);
lines = {
    sprintf('summary %s, 출발 %s', name, startFrom)
    sprintf('%s, exitflag %d, 결과 점 %s (반복 %d / %d), 시간 %.1f s', info.output.status, info.exitflag, ...
            info.resultPoint, info.output.resultIter, info.output.iterations, info.solveTime)
    sprintf('목적 J : 출발 %.6g -> 해 %.6g  (원본 해 기록 %.6g)', J0, J1, W.info.fval)
    sprintf('원본 식 검사 : 등식 %.2e (출발 %.2e), 부등식 %.2e (출발 %.2e), 직선 부등식 %.2e, 범위 %.2e', ...
            info.maxDefect, max(abs(e0)), info.maxPathViolation, max([c0; 0]), info.maxLinViolation, info.maxBoundViolation)
    };
nm = {'S', 'K', 'Qq', 'Qqd', 'B', 'C', 'Dev', 'Z', 'TJ', 'SB', 'E', 'T'};
for k = 1:numel(nm), lines{end+1} = sprintf('  %-4s 출발 %10.4g -> 해 %10.4g', nm{k}, a0.(nm{k}), a1.(nm{k})); end %#ok<AGROW>
if isfield(sol, 'pass'), lines{end+1} = sprintf('재생 판정 pass = %d', all(sol.pass)); end
fid = fopen(logFile, 'a');
for k = 1:numel(lines), fprintf('%s\n', lines{k});   fprintf(fid, '%s\n', lines{k}); end
fclose(fid);
info = saveInfo;
save(file, 'sol', 'info', 'prob');
fprintf('저장 : %s\n', file);
end
