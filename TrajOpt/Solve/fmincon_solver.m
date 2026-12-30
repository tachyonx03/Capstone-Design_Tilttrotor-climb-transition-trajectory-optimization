function [sol, info] = fmincon_solver(P)
%FMINCON_SOLVER  Scale, hand to FMINCON, unpack (TrajOpt, 2).
%   [sol, info] = FMINCON_SOLVER(P)   P from a problem file (TRANSITION_PROBLEM,
%   BACK_TRANSITION_PROBLEM).  The problem files decide WHAT is solved; this
%   file only HOW: the 2026-10-07 optimisers' main-function tail, unchanged
%   apart from what was retired on 2026-11-01 (free final time, minAz,
%   maxMargin, tilt trace, interior start push).
%
%   P fields read here
%     p prob L tk dtk     aircraft, settings (after defaults), VAR_INDEX, grid
%     V0 lb ub A b one    start, bounds, linear rows, per-node scales
%     oneCp               제어점 [xe h] 크기
%     Aeq beq             직선 등식, 없으면 생략
%     lm                  limit margins: items w lo hi
%     info                what the problem file already put on info
%     solHead             the problem's own leading fields of sol
%     replay              @(sol, p, prob) -> [replay, pass, report], or []
%     + everything NONLINEARCONSTRAINTS and PLANOBJECTIVEG read
%
%   MODES (prob)
%     buildOnly  return the problem exactly as FMINCON would get it, no solve
%                (info.obj, info.nlc, info.Vh, info.sc, info.lbScaled, ...)
%     checkGrad  analytic gradients against bound-aware finite differences
%                (BOUNDEDGRADCHECK, 2026-11-07), then stop
%     logFile    one line per iteration on disk; with stallStop, a STOP file
%                or a stall ends the run with the iterate kept (STOPCHECKG)
%
%   RESULT POINT (info.resultPoint 'end' | 'bestfeasible' | 'leastViol')
%     수렴 (exitflag > 0)   끝 점
%     끊김 (exitflag <= 0)  지나간 점 중 허용 오차 안에서 목적이 가장 작은 점,
%                           없으면 지나간 점 중 오차가 가장 작은 점 (끝 점보다 작을 때)
p    = P.p;   prob = P.prob;   L = P.L;   tk = P.tk;
N    = L.N;   nx = L.nx;   nz = L.nz;   nu = L.nu;   nv = L.nv;
nMid = L.nMid;   nTot = L.nTot;   nL = L.nL;
info = P.info;
V0 = P.V0;   lb = P.lb;   ub = P.ub;   A = P.A;   bineq = P.b;   one = P.one;
Aeq = [];   beq = [];                          % 직선 등식, 없으면 빈 값
if isfield(P, 'Aeq') && ~isempty(P.Aeq), Aeq = P.Aeq;   beq = P.beq; end

%% ---- Scaling -----------------------------------------------------------
%   Every unknown divided by its own size, so FMINCON sees O(1) numbers.
sc = [repmat(one, N, 1); repmat(one(1:nx), nMid, 1)];
if L.nCp > 0                                   % 제어점 [xe 9 개; h 9 개]
    if ~isfield(P, 'oneCp') || numel(P.oneCp) ~= 2
        error('fmincon_solver:oneCp', 'P.oneCp (제어점 [xe; h] 크기) 없음.');
    end
    sc = [sc; repmat(P.oneCp(1), L.nCp, 1); repmat(P.oneCp(2), L.nCp, 1)];
end
if isfield(L, 'nPos') && L.nPos > 0            % 위치 [xe N 개; h N 개] (2026-11-07) : 제어점과 같은 크기
    sc = [sc; repmat(P.oneCp(1), L.nPos, 1); repmat(P.oneCp(2), L.nPos, 1)];
end
if nL > 0, sc = [sc; 0.1*ones(nL, 1)]; end
if L.T > 0, sc = [sc; prob.T]; end             % 자유 T 칸 (맨 끝, 2026-11-07)
if isfield(L, 'tubeW') && L.tubeW > 0, sc = [sc; prob.curveTube]; end   % 통로 폭 칸 (T 뒤, 2026-11-08)
if isfield(L, 'nTab') && L.nTab > 0, sc = [sc; (pi/2)*ones(L.nTab, 1)]; end   % 틸트 표 칸 [rad] (맨 끝)
if any([numel(sc), numel(V0), numel(lb), numel(ub)] ~= nTot)
    error('fmincon_solver:size', 'V0, lb, ub and the scales need nTot = %d entries.', nTot);
end
info.scale = one;
% 직선 등식 스케일 : 열 = 변수 크기 (A 와 같음), 줄 = 그 줄의 가장 큰 계수로 나눔
%   → 위반 1e-6 = 그 축 크기의 백만분의 1 (HSDEFECTSG 와 같은 기준)
AeqS = [];   beqS = [];
if ~isempty(Aeq)
    AeqS = Aeq * spdiags(sc, 0, nTot, nTot);
    rs   = full(max(abs(AeqS), [], 2));
    AeqS = spdiags(1 ./ rs, 0, numel(rs), numel(rs)) * AeqS;
    beqS = beq ./ rs;
end

toPhys = @(Vh) sc .* Vh;
obj    = @(Vh) scaledObjective(Vh, sc, P);
nlc    = @(Vh) scaledCon(Vh, sc, P);

% PROGRESS FILE.  A long solve over a programmatic bridge shows nothing until
% it returns; writing from the OutputFcn puts one line per iteration on disk
% as it happens, so a run can be watched - or given up on - while it runs.
if ~isempty(prob.logFile)
    logFid = fopen(prob.logFile, 'w');
    if logFid > 0
        fprintf(logFid, '%s  nodes %d  unknowns %d\n', datestr(now,'HH:MM:SS'), N, nTot);
        fprintf(logFid, '%6s %12s %14s %12s\n', 'iter', 'objective', 'infeasibility', 'step');
        fclose(logFid);
    end
end
stallHist = zeros(1, 0);    % objective per iteration, read by LOGPROGRESS (stop test)
lastGood  = struct('Vh', [], 'fval', NaN, 'viol', Inf, 'iter', 0);   % 마지막 정상 반복 : LOGPROGRESS 가 채움, 오류로 죽어도 이 점을 저장
leastViol = lastGood;                                                % 지나간 반복 중 제약 오차가 가장 작은 점 : LOGPROGRESS 가 채움

opts = optimoptions('fmincon', 'Algorithm', 'interior-point', ...
    'MaxFunctionEvaluations', 4e6, 'MaxIterations', prob.maxIter, ...
    'OptimalityTolerance', 1e-6, 'ConstraintTolerance', 1e-6, ...   % 둘 다 fmincon 기본값
    'SpecifyObjectiveGradient', true, ...
    'SpecifyConstraintGradient', prob.conGrad, ...
    'Display', prob.verbose, 'UseParallel', prob.useParallel, ...
    'HessianApproximation', prob.hessApprox, ...
    'SubproblemAlgorithm', prob.subAlg);
opts = optimoptions(opts, 'OutputFcn', @logProgress);
if isfield(prob, 'feasMode') && ~isempty(prob.feasMode) && prob.feasMode
    % 실행 가능 모드 : 제약 위반이 잘 안 줄면 제약 만족점 찾기에 집중 (보통 SubproblemAlgorithm 'cg' 와 같이)
    opts = optimoptions(opts, 'EnableFeasibilityMode', true);
end
if ~isempty(prob.barrier)
    % How blurred the problem is on the first step.  The default 0.1 walks
    % away from a warm start that is already almost feasible; a small value
    % aims it near where we start (IPOPT's warm-start mu_init ~ 1e-6).
    opts = optimoptions(opts, 'InitBarrierParam', prob.barrier);
end

if prob.buildOnly
    info.prob = prob;   info.p = p;   info.nlc = nlc;   info.obj = obj;
    info.Vh = V0./sc;   info.sc = sc;   info.lbScaled = lb./sc;   info.ubScaled = ub./sc;
    info.A = A;   info.bineq = bineq;   info.Aeq = AeqS;   info.beq = beqS;
    sol = struct('buildOnly', true);
    return
end
if nL > 0
    % Each margin starts at half the room the start already has on its own
    % rows (after the build-only return on purpose: a build-only problem
    % keeps m = 0, i.e. the rows exactly at the limits the judge uses).
    V0(L.marginCols) = lmStart(V0, sc, nlc, A, bineq, L.marginCols, P.lm.lo, P.lm.hi);
    info.m0 = V0(L.marginCols).';
end
if prob.checkGrad
    % Every hand-written Jacobian block is a place where a wrong index looks
    % exactly like a hard problem.  Run this after touching any gradient.
    % 경계를 아는 검사 (2026-11-07, BOUNDEDGRADCHECK) : CHECKGRADIENTS 는 범위 입력이
    % 없어 고정 칸 (출발 s = 0 · 끝 s = 1) 을 곡선 밖으로 흔들었음.  솔버가 받는
    % 크기 조정 변수와 그 범위 그대로 검사.
    xS = V0./sc;   lbS = lb./sc;   ubS = ub./sc;
    fprintf('BoundedGradCheck : %d variables ...\n', nTot);
    [okC, errC, infC] = BoundedGradCheck(nlc, xS, lbS, ubS, true);
    [okO, errO, infO] = BoundedGradCheck(obj, xS, lbS, ubS, false);
    audit = [gradientAuditG(nlc, xS, errC, true, 5, lbS, ubS), ...
             gradientAuditG(obj, xS, errO, false, 3, lbS, ubS)];
    info.checkGrad = struct('constraint', all(okC), 'objective', all(okO), ...
                            'audit', audit, 'suspect', any(~[audit.converged]), ...
                            'detailCon', infC, 'detailObj', infO);
    info.prob = prob;   info.p = p;
    info.nlc = nlc;   info.Vh = V0./sc;
    sol = struct('checkGradOnly', true);   % no trajectory: nothing was solved
    fprintf('checkGradients : constraint %d , objective %d\n', all(okC), all(okO));
    return
end

tStart = tic;
% NaN 방어 · 오류 시 저장 (2026-11-08, 역천이 79 회 뒤 죽은 실행, Backup/20261108_솔버_NaN방어/내용.txt) :
%   시도 점에 NaN · Inf 가 있으면 계산 없이 NaN 을 돌려줘 FMINCON 이 그 점을 버리게 함 (오류를 던지면 실행 전체가 죽음).
%   그래도 FMINCON 이 오류로 끝나면 마지막 정상 반복으로 평소처럼 풀고 저장 (exitflag -99, 기록에 'error' 줄)
[c0, ceq0] = nlc(V0./sc);
objG = @(Vh) guardedObj(Vh, obj);
nlcG = @(Vh) guardedCon(Vh, nlc, numel(c0), numel(ceq0), prob.logFile);
try
    [Vh, fval, exitflag, out] = fmincon(objG, V0./sc, A.*sc.', bineq, AeqS, beqS, ...
                                        lb./sc, ub./sc, nlcG, opts);
catch solveErr
    if isempty(lastGood.Vh), rethrow(solveErr); end
    Vh = lastGood.Vh;   fval = lastGood.fval;   exitflag = -99;
    out = struct('iterations', lastGood.iter, 'funcCount', NaN, 'message', solveErr.message, ...
                 'constrviolation', lastGood.viol);
    if ~isempty(prob.logFile)
        fid = fopen(prob.logFile, 'a');
        if fid > 0
            fprintf(fid, 'error %s (마지막 정상 반복 %d 저장) : %s\n', datestr(now,'HH:MM:SS'), lastGood.iter, solveErr.message);
            fclose(fid);
        end
    end
end
% 결과 점 : 수렴 (exitflag > 0) = 끝 점.  끊김 (반복 한도 · STOP 등, exitflag <= 0) = 지나간 점 중
%   허용 오차 안에서 목적이 가장 작은 점 (FMINCON output.bestfeasible),
%   그런 점이 없으면 지나간 점 중 오차가 가장 작은 점 (끝 점보다 작을 때)
info.resultPoint = 'end';
if exitflag <= 0
    endViol = out.constrviolation;   endFval = fval;   newViol = endViol;
    if isfield(out, 'bestfeasible') && ~isempty(out.bestfeasible)
        Vh = out.bestfeasible.x(:);   fval = out.bestfeasible.fval;   newViol = out.bestfeasible.constrviolation;
        info.resultPoint = 'bestfeasible';
    elseif leastViol.viol < endViol
        Vh = leastViol.Vh(:);   fval = leastViol.fval;   newViol = leastViol.viol;
        info.resultPoint = 'leastViol';
        info.leastViolIter = leastViol.iter;
    end
    if ~strcmp(info.resultPoint, 'end') && ~isempty(prob.logFile)
        fid = fopen(prob.logFile, 'a');
        if fid > 0
            fprintf(fid, '%s 사용 : 오차 %.2e -> %.2e, 목적 %.6g -> %.6g\n', ...
                    info.resultPoint, endViol, newViol, endFval, fval);
            fclose(fid);
        end
    end
end
info.usedBestFeasible = strcmp(info.resultPoint, 'bestfeasible');
Vsol = toPhys(Vh);
if ~isempty(Aeq), info.maxLinEqGap = max(abs(Aeq*Vsol - beq)); end   % [m]
info.nlc       = nlc;      % handle and point, so the constraints and their
info.Vh        = Vh;       % gradients can be re-evaluated outside this file
info.solveTime = toc(tStart);
info.exitflag  = exitflag;
info.fval      = fval;
if nL > 0
    info.limitMargin = struct('items', {P.lm.items}, 'w', P.lm.w, 'min', P.lm.lo, 'max', P.lm.hi, ...
                              'value', (Vh(L.marginCols) .* sc(L.marginCols)).');
    if ~isempty(prob.logFile)
        fid = fopen(prob.logFile, 'a');
        if fid > 0
            fprintf(fid, 'limitMargin %s\n', strjoin(compose('%s %.4f', ...
                    string(P.lm.items(:)), info.limitMargin.value(:)), ', '));
            fclose(fid);
        end
    end
else
    info.limitMargin = [];
end
info.output    = out;
sol = P.solHead;
if L.T > 0
    % 자유 T (2026-11-07) : 푼 T 로 시간축 다시 만듦. 천이 격자는 같은 비율로 늘고 줄어듦
    Tsol = Vsol(L.T);
    tk   = [0; cumsum(P.dtk0 + Tsol*P.dtkT)];
    prob.mesh  = prob.mesh * (Tsol / prob.T);
    prob.T     = Tsol;
    prob.Tplan = tk(end);
    sol.Ttrans = Tsol;
    sol.Tplan  = tk(end);
end
if isfield(L, 'tubeW') && L.tubeW > 0, sol.tubeW = Vsol(L.tubeW); end   % 통로 폭 변수의 해 [m] (2026-11-08)
if isfield(L, 'nTab') && L.nTab > 0, sol.tiltTabC = Vsol(L.tab); end      % 틸트 표 값 [rad] (속력 격자 = sol.tiltTabV)
info.prob      = prob;
info.p         = p;

%% ---- Unpack -----------------------------------------------------------
sol.t = tk.';
sol.x = zeros(nx, N);  sol.z = zeros(nz, N);  sol.u = zeros(nu, N);  sol.as = zeros(1, N);
for k = 1:N
    v = Vsol((k-1)*nv + (1:nv));
    sol.x(:,k) = v(1:nx);  sol.z(:,k) = v(nx+(1:nz));  sol.u(:,k) = v(nx+nz+(1:nu));
    sol.as(k)  = v(L.as);
end
% Airframe states halfway through each interval: the cubic the solver solved.
sol.xm = reshape(Vsol(nv*N + (1:nx*nMid)), nx, nMid);
sol.tm = (tk(1:end-1) + tk(2:end)).'/2;
% s · s_d 는 따로 두고, x 5 · 6 줄에는 곡선 위치 [h; xe] (바깥 파일이 위치로 읽음)
sol.cp  = [Vsol(L.cp.xe) Vsol(L.cp.h)];
sol.s   = sol.x(L.s,:);    sol.sd  = sol.x(L.sd,:);
sol.sm  = sol.xm(L.s,:);   sol.sdm = sol.xm(L.sd,:);
Pn = s_to_position(sol.s,  sol.cp, sol.knots, sol.splineP);
Pm = s_to_position(sol.sm, sol.cp, sol.knots, sol.splineP);
if isfield(L, 'nPos') && L.nPos > 0
    % 위치 통로 (2026-11-07) : x 5 · 6 줄 = 위치 변수 (지면 속도 적분), 가운데 점 = 에르미트.
    %   곡선 위 점은 sol.curvePos / sol.curvePosM [xe; h] 로 따로
    hN = Vsol(L.pos.h).';   xN = Vsol(L.pos.xe).';
    th = sol.x(4,:);   uu = sol.x(1,:);   ww = sol.x(2,:);
    hd = uu.*sin(th) - ww.*cos(th);   xd = uu.*cos(th) + ww.*sin(th);
    dt = diff(tk(:)).';
    sol.x(5,:)  = hN;   sol.x(6,:) = xN;
    sol.xm(5,:) = 0.5*(hN(1:end-1) + hN(2:end)) + (dt/8).*(hd(1:end-1) - hd(2:end));
    sol.xm(6,:) = 0.5*(xN(1:end-1) + xN(2:end)) + (dt/8).*(xd(1:end-1) - xd(2:end));
    sol.curvePos  = Pn.';   sol.curvePosM = Pm.';
    sol.posState  = true;   sol.curveTube = prob.curveTube;
    info.maxTubeGap = max(vecnorm([xN; hN] - Pn.', 2, 1));     % [m] 노드에서 곡선 위 점과의 최대 거리
else
    sol.x(5,:)  = Pn(:,2).';   sol.x(6,:)  = Pn(:,1).';
    sol.xm(5,:) = Pm(:,2).';   sol.xm(6,:) = Pm(:,1).';
end
[c, ceq] = nlc(Vh);
info.maxDefect = max(abs(ceq));            % scaled: relative to each state's size
info.maxPathViolation = max([c; 0]);

if prob.replay && ~isempty(P.replay)
    [sol.replay, sol.pass, sol.report] = P.replay(sol, p, prob);
end

%% ------------------------------------------------------------------------
    function stop = logProgress(xNow, ov, state)
    %LOGPROGRESS  One line per iteration, appended to prob.logFile.  Opened
    %   and closed each time so the file is readable while the solve runs.
    stop = false;
    if ~any(strcmp(state, {'init','iter','done'})), return, end
    if ~strcmp(state, 'done') && all(isfinite(xNow))
        lastGood = struct('Vh', xNow, 'fval', ov.fval, 'viol', ov.constrviolation, 'iter', ov.iteration);
        if ov.constrviolation < leastViol.viol, leastViol = lastGood; end
    end
    if isempty(prob.logFile), return, end
    fid = fopen(prob.logFile, 'a');
    if fid < 0, return, end
    if strcmp(state, 'done')
        fprintf(fid, 'done %s\n', datestr(now,'HH:MM:SS'));
    else
        fprintf(fid, '%6d %12.6g %14.4e %12.4g', ...
                ov.iteration, ov.fval, ov.constrviolation, ov.stepsize);
        if L.T > 0, fprintf(fid, ' %10.4f', sc(L.T)*xNow(L.T)); end     % 자유 T 값 [s]
        fprintf(fid, '\n');
    end
    % STOP WITH THE ITERATE KEPT (2026-10-09, STOPCHECKG): a STOP file in the
    % log's folder, or prob.stallStop iterations without progress while feasible.
    if strcmp(state, 'iter')
        stallHist(end+1) = ov.fval;
        [stop, why] = stopCheckG(prob.logFile, stallHist, ov.constrviolation, prob.stallStop);
        if stop, fprintf(fid, 'stop %s (%s)\n', datestr(now,'HH:MM:SS'), why); end
    end
    fclose(fid);
    end
end

%% ========================================================================
function [J, g] = scaledObjective(Vh, sc, P)
%SCALEDOBJECTIVE  PLANOBJECTIVEG in the scaled unknowns: d/dVh = sc .* d/dV.
[J, gPhys] = planObjectiveG(sc .* Vh, P);
g = gPhys .* sc;
end

function [J, g] = guardedObj(Vh, obj)
%GUARDEDOBJ  시도 점에 NaN · Inf 가 있으면 계산 없이 NaN (FMINCON 이 그 점을 버리고 다시 시도, 2026-11-08).
if all(isfinite(Vh))
    [J, g] = obj(Vh);
else
    J = NaN;   g = nan(size(Vh));
end
end

function varargout = guardedCon(Vh, nlc, nC, nEq, logFile)
%GUARDEDCON  GUARDEDOBJ 의 제약 쪽. 줄 수는 출발점 값과 같게, 버린 점은 기록에 한 줄.
if all(isfinite(Vh))
    [varargout{1:nargout}] = nlc(Vh);
    return
end
if ~isempty(logFile)
    fid = fopen(logFile, 'a');
    if fid > 0
        fprintf(fid, 'nonfinite trial %s : %d / %d\n', datestr(now,'HH:MM:SS'), nnz(~isfinite(Vh)), numel(Vh));
        fclose(fid);
    end
end
nV  = numel(Vh);
res = {nan(nC, 1), nan(nEq, 1), sparse(nV, nC), sparse(nV, nEq)};
varargout = res(1:nargout);
end

function varargout = scaledCon(Vh, sc, P)
%SCALEDCON  NONLINEARCONSTRAINTS in the scaled unknowns, chain rule on the gradients.
if nargout <= 2
    [varargout{1:nargout}] = NonlinearConstraints(sc.*Vh, P);
else
    [c, ceq, GC, GCeq] = NonlinearConstraints(sc.*Vh, P);
    varargout = {c, ceq, sc.*GC, sc.*GCeq};
end
end

function m0 = lmStart(V0, sc, nlc, A, b, cols, lo, hi)
%LMSTART  Each margin starts at half the room the start has on its own rows:
%   every row an item touches is linear in that margin, so raising one margin
%   at a time to 0.1 and differencing gives each row's slope, and -row(0) /
%   slope is where it reaches its limit.  Then clipped into [lo, hi]; a fixed
%   margin (Min = Max within 2e-4) starts in the middle of its band.
%   cols = 여유 칸 번호 (L.marginCols)
nL = numel(cols);
V0(cols) = 0;
r0 = [nlc(V0 ./ sc); A*V0 - b];
m0 = zeros(nL, 1);
for i = 1:nL
    V1 = V0;   V1(cols(i)) = 0.1;
    s  = ([nlc(V1 ./ sc); A*V1 - b] - r0) / 0.1;
    k  = s > 1e-9;
    room  = min([-r0(k) ./ s(k); Inf]);
    m0(i) = min(max(0.5*room, 1e-3), 0.25);
    if hi(i) - lo(i) < 2e-4
        m0(i) = 0.5*(lo(i) + hi(i));                        % a fixed margin (Min = Max)
    else
        m0(i) = min(max(m0(i), lo(i) + 1e-4), hi(i) - 1e-4);   % inside its own range
    end
end
end
