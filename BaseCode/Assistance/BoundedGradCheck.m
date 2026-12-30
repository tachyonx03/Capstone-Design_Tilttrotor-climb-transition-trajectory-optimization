function [valid, err, info] = BoundedGradCheck(fun, x0, lb, ub, isConstraint, varargin)
%BOUNDEDGRADCHECK  범위 (lb / ub) 를 아는 기울기 검사 (2026-11-07). CHECKGRADIENTS 대신.
%
%   [valid, err, info] = BOUNDEDGRADCHECK(fun, x0, lb, ub, isConstraint, Name, Value, ...)
%     fun           목적 [f, g] = fun(x)  또는  제약 [c, ceq, GC, GCeq] = fun(x)
%                   (GC, GCeq = nVar x 줄, FMINCON 방향)
%     x0, lb, ub    검사 점과 범위 (솔버가 받는 것과 같은 크기 조정 변수)
%     isConstraint  true = 제약, false = 목적
%     Name-Value    'Tolerance' 1e-6 (CHECKGRADIENTS 기본값과 같음), 'Step' eps^(1/3),
%                   'Display' 'on' | 'off', 'nTop' 10 (나쁜 칸 목록 길이)
%   valid  제약 = [부등식 통과, 등식 통과], 목적 = 통과 (CHECKGRADIENTS 와 같은 모양)
%   err    블록별 상대 차이 (변수 x 줄, sparse) : .Inequality .Equality 또는 .Objective
%          -> GRADIENTAUDITG 에 그대로 넘김
%   info   칸 분류 개수 · 고정 / 좁은 칸 번호 · 블록별 최대 차이 · 나쁜 칸 목록 · 시간
%
%   왜 : CHECKGRADIENTS 는 범위를 받는 입력이 없어서 모든 칸을 앞뒤로 흔듦.  지도 곡선
%   전사 (11-06) 뒤로 출발 노드 s = 0, 끝 노드 s = 1 이 고정 칸 -> 범위 밖으로 흔들면
%   BSPLINE_PATH 가 거부 (곡선 밖).  값을 0 ~ 1 로 잘라 넣으면 실제 움직인 거리와
%   나누는 간격이 달라져 판정이 틀림 -> 칸마다 움직일 공간을 보고 차분 방식을 고름.
%
%   칸마다 (h = Step x max(1, |x0_j|))
%     위 · 아래 모두 h 이상 공간      중앙 차분              (f(x+h) - f(x-h)) / 2h
%     위로만 2h 이상 (하한에 붙음)     안쪽 2 차 한쪽 차분    (-3 f(x) + 4 f(x+h) - f(x+2h)) / 2h
%     아래로만 2h 이상 (상한에 붙음)   안쪽 2 차 한쪽 차분    ( 3 f(x) - 4 f(x-h) + f(x-2h)) / 2h
%     lb = ub                          고정 : 검사 제외, info.fixedVars 로 따로 셈
%     그 밖 (범위 폭 < 2h)             좁음 : 검사 제외, info.narrowVars 로 따로 셈
%   세 차분 모두 오차가 h^2 에 비례 (2 차 정확도).  고정 칸 기울기를 0 으로 바꾸는 게
%   아니라, 솔버가 못 움직이는 칸이라 전체 검사에서 분류만 따로 함.
%   상대 차이 = |해석 - 수치| / max(1, |해석|)   (GRADIENTAUDITG 와 같은 정의)
%
%   See also GRADIENTAUDITG, FMINCON_SOLVER, CHECKGRADIENTS.
opt = struct('Tolerance', 1e-6, 'Step', eps^(1/3), 'Display', 'on', 'nTop', 10);
for k = 1:2:numel(varargin)
    if ~isfield(opt, varargin{k})
        error('BoundedGradCheck:option', '모르는 옵션 ''%s''.', varargin{k});
    end
    opt.(varargin{k}) = varargin{k+1};
end
x0 = x0(:);   lb = lb(:);   ub = ub(:);   n = numel(x0);
if numel(lb) ~= n || numel(ub) ~= n
    error('BoundedGradCheck:size', 'x0, lb, ub 길이가 같아야 함.');
end
tStart = tic;

% ---- 해석 기울기와 기준 값 ------------------------------------------------
if isConstraint
    [c0, ceq0, GC, GCeq] = fun(x0);
    names = {'Inequality', 'Equality'};
    F0 = {c0(:), ceq0(:)};
    At = {GC.', GCeq.'};                 % 줄 x 변수 : 열 j 꺼내기가 빠름
else
    [f0, g] = fun(x0);
    names = {'Objective'};
    F0 = {f0};
    At = {g(:).'};
end
nb = numel(names);
nRow = cellfun(@numel, F0);

% ---- 칸마다 수치 기울기 ---------------------------------------------------
method = zeros(n, 1);                    % 0 중앙, 1 위쪽 한쪽, -1 아래쪽 한쪽, 2 고정, 3 좁음
keep = 1e-9;                             % 이보다 작은 상대 차이는 저장 안 함 (반올림 수준)
T = cell(nb, 1);                         % [변수 줄 상대차이 해석 수치]
for b = 1:nb, T{b} = zeros(0, 5); end
for j = 1:n
    h  = opt.Step * max(1, abs(x0(j)));
    up = ub(j) - x0(j);   dn = x0(j) - lb(j);
    if up >= h && dn >= h
        method(j) = 0;
        Fp = evalAt(fun, x0, j,  h, isConstraint);
        Fm = evalAt(fun, x0, j, -h, isConstraint);
        fd = cellfun(@(a, c) (a - c) / (2*h), Fp, Fm, 'UniformOutput', false);
    elseif up >= 2*h
        method(j) = 1;
        F1 = evalAt(fun, x0, j,  h,   isConstraint);
        F2 = evalAt(fun, x0, j,  2*h, isConstraint);
        fd = cellfun(@(a0, a1, a2) (-3*a0 + 4*a1 - a2) / (2*h), F0, F1, F2, 'UniformOutput', false);
    elseif dn >= 2*h
        method(j) = -1;
        F1 = evalAt(fun, x0, j, -h,   isConstraint);
        F2 = evalAt(fun, x0, j, -2*h, isConstraint);
        fd = cellfun(@(a0, a1, a2) (3*a0 - 4*a1 + a2) / (2*h), F0, F1, F2, 'UniformOutput', false);
    else
        if ub(j) <= lb(j), method(j) = 2; else, method(j) = 3; end
        continue
    end
    for b = 1:nb
        a = full(At{b}(:, j));
        d = abs(a - fd{b}) ./ max(1, abs(a));
        r = find(d > keep);
        if ~isempty(r)
            T{b} = [T{b}; [repmat(j, numel(r), 1), r, d(r), a(r), fd{b}(r)]];
        end
    end
end

% ---- 정리 ----------------------------------------------------------------
err = struct();
info.nVar      = n;
info.nCentral  = nnz(method == 0);
info.nForward  = nnz(method == 1);
info.nBackward = nnz(method == -1);
info.fixedVars  = find(method == 2);
info.narrowVars = find(method == 3);
info.method    = method;
info.tolerance = opt.Tolerance;
info.worst = struct('block', {}, 'var', {}, 'row', {}, 'relDiff', {}, ...
                    'analytic', {}, 'fd', {}, 'method', {});
valid = true(1, nb);
for b = 1:nb
    t = T{b};
    err.(names{b}) = sparse(t(:,1), t(:,2), t(:,3), n, nRow(b));
    if isempty(t)
        info.maxRel.(names{b}) = 0;
    else
        [~, o] = sort(t(:,3), 'descend');
        t = t(o, :);
        info.maxRel.(names{b}) = t(1, 3);
        for k = 1:min(opt.nTop, size(t, 1))
            info.worst(end+1) = struct('block', names{b}, 'var', t(k,1), 'row', t(k,2), ...
                'relDiff', t(k,3), 'analytic', t(k,4), 'fd', t(k,5), 'method', method(t(k,1)));
        end
    end
    valid(b) = info.maxRel.(names{b}) <= opt.Tolerance;
end
info.time = toc(tStart);

if strcmpi(opt.Display, 'on')
    fprintf('BoundedGradCheck (%s) : 변수 %d = 중앙 %d / 위쪽 한쪽 %d / 아래쪽 한쪽 %d / 고정 %d / 좁음 %d, %.1f s\n', ...
            strjoin(names, ' · '), n, info.nCentral, info.nForward, info.nBackward, ...
            numel(info.fixedVars), numel(info.narrowVars), info.time);
    for b = 1:nb
        if valid(b), verdict = '통과'; else, verdict = '불합격'; end
        fprintf('  %-10s 줄 %5d : 최대 상대 차이 %.2e (허용 %.0e) -> %s\n', ...
                names{b}, nRow(b), info.maxRel.(names{b}), opt.Tolerance, verdict);
    end
end
end

%% ------------------------------------------------------------------------
function F = evalAt(fun, x0, j, dx, isConstraint)
%EVALAT  칸 j 를 dx 만큼 옮긴 점의 값 (블록별 cell).
x = x0;   x(j) = x(j) + dx;
if isConstraint
    [c, ceq] = fun(x);
    F = {c(:), ceq(:)};
else
    F = {fun(x)};
end
end
