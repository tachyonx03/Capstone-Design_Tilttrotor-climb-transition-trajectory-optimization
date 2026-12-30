function [sol, info] = ipopt_solver(P)
%IPOPT_SOLVER  FMINCON_SOLVER 와 같은 문제를 CasADi + IPOPT 로 풂. 입출력 형식도 같음.
%   [sol, info] = IPOPT_SOLVER(P)   P = TRANSITION_PROBLEM · BACK_TRANSITION_PROBLEM 의 출력
%
%   식      등식 · 부등식 ROWSCASADI, 목적 OBJECTIVECASADI (정확한 1 · 2 차 미분)
%   크기    변수 · 직선 줄의 크기 조정은 FMINCON_SOLVER 의 buildOnly 출력을 그대로 씀
%   검사    info.maxDefect · maxPathViolation · fval 은 원본 식 (NONLINEARCONSTRAINTS, PLANOBJECTIVEG) 으로 계산
%
%   prob 설정
%     buildOnly  풀지 않음. sol = 출발점을 저장 형식으로 바꾼 것, info.nlp = 문제 함수
%     maxIter    최대 반복
%     logFile    반복마다 한 줄 남길 파일 (목적, 제약 오차). 같은 폴더의 STOP 파일로 멈춤, 빈 값 = 없음
%     casadi     PLANTCASADI 의 선택 설정 (.table .epsV .epsWash)
%     ipopt      IPOPT 선택 설정 구조체, 아래 기본값을 덮어씀 (예 struct('max_wall_time', 600))
%   info.exitflag  1 수렴, 0 반복 · 시간 제한, -1 그 밖 (info.output.status 에 IPOPT 상태), -99 오류로 끊김
%   info.resultPoint  수렴 = 'end'.  끊김 = 지나간 점 중 허용 오차 안에서 목적이 가장 작은 점 ('bestfeasible'),
%                     없으면 제약 오차가 가장 작은 점 ('leastViol'), 끝 점이 더 나으면 'end'  (ITERKEEP)
prob = P.prob;   L = P.L;
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
if isempty(which('casadi.MX')), addpath(fullfile(root, 'External', 'casadi-3.8.2')); end

%% 문제 만들기
Pb = P;   Pb.prob.buildOnly = true;   Pb.prob.logFile = '';
[~, info] = fmincon_solver(Pb);
info.prob = prob;
sc = info.sc;   V0h = info.Vh;
o = struct('epsV', 1e-5, 'epsWash', 1e-8);
o = merge(o, prob, 'casadi');

Vh = casadi.MX.sym('Vh', L.nTot);   V = sc.*Vh;
[ceq, c, W] = rowsCasadi(V, P, o);
J   = objectiveCasadi(V, P, W);
As  = sparse(info.A).*sc.';   bs = info.bineq(:);
Ae  = sparse(info.Aeq);       be = info.beq(:);
g   = [ceq; c; casadi.DM(As)*Vh];
lbg = [zeros(numel(ceq), 1); -inf(numel(c) + numel(bs), 1)];
ubg = [zeros(numel(ceq) + numel(c), 1); bs];
if ~isempty(be), g = [g; casadi.DM(Ae)*Vh];   lbg = [lbg; be];   ubg = [ubg; be]; end

info.casadi = o;
if prob.buildOnly
    info.nlp = struct('F', casadi.Function('nlp', {Vh}, {J, g}), 'x', Vh, 'f', J, 'g', g, 'lbg', lbg, 'ubg', ubg, ...
                      'nEq', numel(ceq), 'nIneq', numel(c), 'count', W.count);
    sol = unpack(sc.*V0h, P);
    return
end

%% 풀기
ip = struct('max_iter', prob.maxIter, 'tol', 1e-6, 'constr_viol_tol', 1e-6, 'acceptable_iter', 0, ...
            'mu_init', 1e-4, 'bound_push', 1e-6, 'bound_frac', 1e-6, 'slack_bound_push', 1e-6, 'slack_bound_frac', 1e-6, ...
            'linear_solver', 'mumps', 'print_level', 5);
ip = merge(ip, prob, 'ipopt');
stall = 0;   if isfield(prob, 'stallStop') && ~isempty(prob.stallStop), stall = prob.stallStop; end
if ~isempty(prob.logFile)
    fid = fopen(prob.logFile, 'w');
    fprintf(fid, 'IPOPT  노드 %d  변수 %d  제약 %d\n%6s %12s %14s\n', L.N, L.nTot, numel(lbg), 'iter', 'objective', 'infeasibility');
    fclose(fid);
end
keep = IterKeep(info.lbScaled, info.ubScaled, lbg, ubg, ip.constr_viol_tol, prob.logFile, stall);
S = casadi.nlpsol('S', 'ipopt', struct('x', Vh, 'f', J, 'g', g), ...
                  struct('ipopt', ip, 'print_time', true, 'error_on_fail', false, 'iteration_callback', keep));
tStart = tic;
try
    r  = S('x0', V0h, 'lbx', info.lbScaled, 'ubx', info.ubScaled, 'lbg', lbg, 'ubg', ubg);
    st = S.stats();
    last = struct('x', full(r.x), 'f', full(r.f), 'viol', keep.violation(full(r.x), full(r.g)), 'iter', st.iter_count);
catch err
    if isempty(keep.last.x), rethrow(err); end
    last = keep.last;
    st = struct('success', false, 'return_status', ['error : ' err.message], 'iter_count', last.iter);
end
info.solveTime = toc(tStart);

pick = last;   info.resultPoint = 'end';
if ~st.success
    if ~isempty(keep.best.x)
        if ~(last.viol <= keep.tol && last.f <= keep.best.f), pick = keep.best;   info.resultPoint = 'bestfeasible'; end
    elseif ~(last.viol <= keep.least.viol)
        pick = keep.least;   info.resultPoint = 'leastViol';
    end
end
info.usedBestFeasible = strcmp(info.resultPoint, 'bestfeasible');
Vh = pick.x;
info.Vh = Vh;
info.output = struct('status', st.return_status, 'iterations', st.iter_count, 'resultIter', pick.iter, ...
                     'constrviolation', pick.viol, 'endViolation', last.viol, 'endFval', last.f, 'ipopt', ip, 'stats', st);
keep.note(sprintf('done %s, 결과 점 %s (반복 %d) : 목적 %.6g, 오차 %.2e', st.return_status, info.resultPoint, pick.iter, pick.f, pick.viol));
info.exitflag = -1;
if st.success, info.exitflag = 1;
elseif strncmp(st.return_status, 'error', 5), info.exitflag = -99;
elseif any(strcmp(st.return_status, {'Maximum_Iterations_Exceeded', 'Maximum_WallTime_Exceeded', 'Maximum_CpuTime_Exceeded'}))
    info.exitflag = 0;
end

%% 원본 식으로 검사 · 저장 형식
[cc, ee] = info.nlc(Vh);
info.fval             = info.obj(Vh);
info.maxDefect        = max(abs(ee));
info.maxPathViolation = max([cc; 0]);
info.maxLinViolation  = max([As*Vh - bs; 0]);
info.maxBoundViolation = max([info.lbScaled - Vh; Vh - info.ubScaled; 0]);
Vsol = sc.*Vh;
if ~isempty(be), info.maxLinEqGap = max(abs(P.Aeq*Vsol - P.beq)); end
info.limitMargin = [];
if L.T > 0                                     % 푼 T 로 시간축과 설정을 다시
    T  = Vsol(L.T);   P = timeGridG(Vsol, P);   P.tk = [0; cumsum(P.dtk(:))];
    prob.mesh = prob.mesh*(T/prob.T);   prob.T = T;   prob.Tplan = P.tk(end);
    P.prob = prob;   P.solHead.Ttrans = T;   P.solHead.Tplan = P.tk(end);
    info.prob = prob;
end
[sol, info.maxTubeGap] = unpack(Vsol, P);
if prob.replay && ~isempty(P.replay)
    [sol.replay, sol.pass, sol.report] = P.replay(sol, P.p, prob);
end
end

%% ------------------------------------------------------------------------
function [sol, gap] = unpack(Vsol, P)
%UNPACK  변수 -> 저장 형식 (FMINCON_SOLVER 의 Unpack 과 같음)
L = P.L;   tk = P.tk;   N = L.N;   nx = L.nx;   nz = L.nz;   nu = L.nu;   nMid = L.nMid;
sol = P.solHead;
if isfield(L, 'nTab') && L.nTab > 0, sol.tiltTabC = Vsol(L.tab); end
v = reshape(Vsol(1:L.nv*N), L.nv, N);
sol.t  = tk(:).';
sol.x  = v(1:nx, :);   sol.z = v(nx + (1:nz), :);   sol.u = v(nx + nz + (1:nu), :);   sol.as = v(L.as, :);
sol.xm = reshape(Vsol(L.nv*N + (1:nx*nMid)), nx, nMid);
sol.tm = (tk(1:end-1) + tk(2:end)).'/2;
sol.cp = [Vsol(L.cp.xe) Vsol(L.cp.h)];
sol.s  = sol.x(L.s, :);    sol.sd  = sol.x(L.sd, :);
sol.sm = sol.xm(L.s, :);   sol.sdm = sol.xm(L.sd, :);
Pn = s_to_position(sol.s,  sol.cp, sol.knots, sol.splineP);
Pm = s_to_position(sol.sm, sol.cp, sol.knots, sol.splineP);
hN = Vsol(L.pos.h).';   xN = Vsol(L.pos.xe).';
th = sol.x(4, :);   uu = sol.x(1, :);   ww = sol.x(2, :);
hd = uu.*sin(th) - ww.*cos(th);   xd = uu.*cos(th) + ww.*sin(th);
dt = diff(tk(:)).';
sol.x(5, :)  = hN;   sol.x(6, :) = xN;
sol.xm(5, :) = 0.5*(hN(1:end-1) + hN(2:end)) + (dt/8).*(hd(1:end-1) - hd(2:end));
sol.xm(6, :) = 0.5*(xN(1:end-1) + xN(2:end)) + (dt/8).*(xd(1:end-1) - xd(2:end));
sol.curvePos = Pn.';   sol.curvePosM = Pm.';
sol.posState = true;   sol.curveTube = P.prob.curveTube;
gap = max(vecnorm([xN; hN] - Pn.', 2, 1));
end

function s = merge(s, prob, name)
if ~isfield(prob, name) || isempty(prob.(name)), return, end
f = fieldnames(prob.(name));
for i = 1:numel(f), s.(f{i}) = prob.(name).(f{i}); end
end
