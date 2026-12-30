function out = run_profileTransition(opt)
%RUN_PROFILETRANSITION  천이 프로파일 궤적 : 경과 지정 -> 시점별 역산 -> 한계 검사 -> 재생
%   out = RUN_PROFILETRANSITION()        기본 설정
%   out = RUN_PROFILETRANSITION(opt)     opt 의 필드만 바꿔서 실행 (기본값 = defaults)
%
%   1) 수평 속도 Vx(t), 상승률 Vz(t), 틸트(Vx) 를 식으로 지정
%      틸트 = 직선 : 0 -> tiltO -> tiltA -> tiltB (거의 유지) -> 기울기 tiltSlope 로 V90 에서 90 deg, 모서리만 둥글림
%      수평 가속도 = 3차 곡선 (6 s (1 - s)) 과 "피치 0 에서 그 틸트가 낼 수 있는 가속도" 중 작은 쪽 (부드럽게 이음)
%      -> 출발 때 기수를 숙이지 않음
%   2) 피치 · 앞로터 · 뒤로터 · 엘리베이터를 역산 : 시점마다 힘 2 식 + 피치 모멘트 1 식 + 배분 1 식
%      피치 각속도 · 각가속도 = 이웃 시점 피치의 차분 -> 모든 시점의 식을 한꺼번에 풂 (목적함수 없음, 식 수 = 미지수 수)
%      배분 = Vnr 까지 엘리베이터 지정 (deG), 그 뒤 뒤로터를 천이 끝까지 서서히 0
%   3) 로터 명령 = 회전수 + 지연 x 변화율
%   4) 판정 셋을 따로 : 균형 (식을 만족하나) · 한계 (구동기 · 받음각 · 틸트) · 재생 (계획 명령 + LQR, v4 와 같은 판정기)
%   5) opt.vary = true 면 후류 · 면내항력을 바꿔 같은 경과 · 틸트로 다시 역산
%   opt.seq = true 면 순차 천이 : Tclimb 초에 순항 고도까지 수직 상승 -> 정지 -> 고도 유지 천이 (dip · Vz0 · T1 · T3 안 씀)
%   opt.gap = true 면 틸트 직선 위에서 낼 수 있는 최대 수직 가속 표만 출력 (dip · deG 근거)
%   한계값 = Transition\Results\Gravity_original_v4.mat 의 prob.

if nargin < 1, opt = struct(); end
opt = defaults(opt);
env = setupEnv(opt);
ws  = warning('off', 'all');   back = onCleanup(@() warning(ws)); %#ok<NASGU>

P    = makeProfile(opt, env);
P    = makeTilt(P, opt);
if opt.gap, out = gapMap(P, opt, env);   return, end
B    = solveAll(P, opt, env);
chk  = checkLimits(P, B, opt, env);
printChecks(P, B, chk);

out = struct('opt', opt, 'P', P, 'B', B, 'chk', chk);
out.sol = makeSol(P, B, opt);
if opt.replay
    [out.replayText, out.R, out.fb, out.pass, out.report] = evalc('replayTrackedG(out.sol, env.p, env.prob)');
    printReport(out);
end
if opt.vary, out.vary = varyModel(P, B, opt, env); end
if opt.plot, out.fig = drawAll(out, env); end
if ~isempty(opt.tag)
    dirR = fullfile(fileparts(mfilename('fullpath')), 'Results');
    if ~isfolder(dirR), mkdir(dirR); end
    sv = rmfield(out, intersect(fieldnames(out), {'fig'}));   save(fullfile(dirR, [opt.tag '.mat']), '-struct', 'sv');
end
end

%% ------------------------------------------------------------------------
function opt = defaults(opt)
d.T       = 25;                          % [s] 천이 시간
d.Vz0     = 2.5;                         % [m/s] 관문 상승률
d.T1      = 7.5;                         % [s] 상승률 Vz0 -> Vm
d.T3      = 4;                           % [s] 상승률 -> 0
d.dip     = [0.55 1.0 13.50];            % 상승률 낮춤 : [크기 m/s, 걸리는 시간 s, 가운데 수평 속력 m/s]  (근거 : opt.gap)
d.tiltO   = [0.50 8.2];                  % [수평 속력 m/s, 틸트 deg] 출발 직선 끝 (기울기 16.4 < 상한 17)
d.tilt0   = 0.045;                       % [deg] 속력 0 에서 먼저 여는 틸트 (최적화기 기울기 허용 오차 0.05 안), 1 초에 걸쳐
d.capUse  = 0.94;                        % 피치 0 에서 낼 수 있는 가속도 중 쓰는 비율
d.tiltA   = [3.6 39.8];                  % 두 번째 직선 끝
d.tiltB   = [12.5 42.2];                   % 유지 구간 직선이 지나는 점
d.tiltSlope = 17;                        % [deg/(m/s)] 마지막 직선 기울기 (요구사항 상한)
d.V90     = 16.2;                        % [m/s] 틸트 90 deg 속력 (요구사항)
d.round   = [0.3 0.7 0.9 0.3];           % [m/s] 모서리 둥글림 폭 (tiltO, tiltA, 유지 끝, 90 deg)
d.deG     = [-9 10.5 13.8];              % 엘리베이터 지정값 : 0 -> deG(1) [deg], 수평 속력 deG(2) ~ deG(3) [m/s]  (뒤로터가 덜 급하게 줄게)
d.Vnr     = 14.0;                        % [m/s] 이 속력부터 뒤로터 지정 (천이 끝에 0)
d.blend   = 1.0;                         % [m/s] 배분 (엘리베이터 지정 -> 뒤로터 지정) 전환 폭
d.dipOrder = 5;                          % 상승률 낮춤 곡선 차수 (3 / 5)
d.dt      = 0.05;                        % [s] 역산 간격
d.thetaMin = 0;                          % [deg] 피치 하한, 이륙 포함 (v4 계획과 같음)
d.vary    = false;   d.gap = false;
d.aMax    = inf;                         % [m/s2] 수평 가속도 목표 상한 (3 차 곡선과 부드럽게 이음)
d.aRange  = [0.95 1.15];                 % 3 차 곡선 배율을 찾는 범위
d.seq     = false;                       % 순차 천이
d.Tclimb  = 20;                          % [s] 순차 : 수직 상승 시간
d.Tramp   = 3;                           % [s] 순차 : 상승률 0 -> 최대, 최대 -> 0 에 걸리는 시간
if isfield(opt, 'seq') && opt.seq         % 순차 : 고도가 고정이라 틸트를 낮게 유지, 틸트 40 ~ 50 deg 는 고도 물결로 통과
    d.wave  = [0.0497 1.96 13.46];         % [크기 m (경로 허용 5 cm 안), 폭 s, 가운데 수평 속력 m/s]
    d.T     = 23;          d.aMax  = 1.245;       d.aRange = [0.7 3];
    d.tiltO = [1 15];      d.tiltA = [8 32];      d.tiltB  = [13 35.5];      d.round = [0.3 0.7 0.8 0.3];
    d.deG   = [-14.7 10 13];d.Vnr   = 14.6;
end
d.replay  = true;   d.plot = true;   d.tag = '';
f = fieldnames(d);
for k = 1:numel(f), if ~isfield(opt, f{k}), opt.(f{k}) = d.(f{k}); end, end
end

function env = setupEnv(~)
cap = fileparts(fileparts(mfilename('fullpath')));
addpath(cap);   path_bridge();   addpath(fullfile(cap, 'Transition', 'Runner'));
persistent keep
if isempty(keep)
    L = load(fullfile(cap, 'Transition', 'Results', 'Gravity_original_v4.mat'), 'info');
    q = L.info.prob;
    q = rmfield(q, intersect(fieldnames(q), {'warmStart', 'objRef', 'logFile'}));
    q.buildOnly = true;   q.replay = false;   q.verbose = 'off';   q.checkGrad = false;   q.objRef = [];
    [~, Q] = evalc('transition_problem(vtolParamsGravityG(), q)');
    cst = Q.cst;   cst.speedRate = [];       % 가속도는 지정값이라 따로 검사
    p = L.info.p;                            % v4 계획 · 재생과 같은 기체 설정 (뒤로터 정지 허용 등)
    keep = struct('p', p, 'cst', cst, 'nX', Q.L.nX, 'prob', L.info.prob, 'gr', p.aero.g, 'cap', cap);
    [keep.pUp, keep.pDn] = pitchLimG(p);
    keep.tau = lagTauG(p);
    keep.tp  = trimPointsG(p);
    keep.opt = optimoptions('lsqnonlin', 'Display', 'off', 'MaxIterations', 150, 'FunctionTolerance', 1e-16, ...
                            'StepTolerance', 1e-12, 'OptimalityTolerance', 1e-12);
end
env = keep;
end

function y = S3(x),  x = min(max(x,0),1);   y = 3*x.^2 - 2*x.^3; end
function y = dS3(x), x = min(max(x,0),1);   y = 6*x.*(1 - x); end
function y = S5(x),  x = min(max(x,0),1);   y = x.^3.*(10 - 15*x + 6*x.^2); end
function y = dS5(x), x = min(max(x,0),1);   y = 30*x.^2.*(1 - x).^2; end
function y = S7(x),  x = min(max(x,0),1);   y = x.^4.*(35 - 84*x + 70*x.^2 - 20*x.^3); end

%% ---- 1 : 경과 지정 -------------------------------------------------------
function P = makeProfile(opt, env)
pr  = env.prob;   Vend = pr.Vend;   hG = pr.takeoff.hGate;   Tto = pr.takeoff.T;
if opt.seq, Tto = opt.Tclimb; end
Tu  = 2*(Tto - hG/opt.Vz0);              % 이륙 : 0 -> Vz0 를 Tu 초에, 나머지는 일정 (높이 hG)
tEnd = Tto + opt.T + pr.settle.T;
t   = 0:0.001:tEnd+1e-9;
s   = (t - Tto)/opt.T;
[ft, ~] = tiltFun(opt);   seed = opt.tilt0*S7(t - Tto);   cap = capTable(opt, env);
Acur = 1;   i0  = find(t > Tto, 1);   i1 = find(t <= Tto + opt.T + 1e-9, 1, 'last');
A   = fzero(@(A) lastOf(goV(A)) - Vend, opt.aRange);     % 끝 속력이 Vend 가 되는 3차 곡선 배율
[Vx, ax] = goV(A);
x   = cumtrapz(t, Vx);
if opt.seq
    Tu = opt.Tramp;   Vc = pr.dH/(Tto - Tu);   Vm = 0;
    Vz = Vc*(S3(t/Tu) - S3((t - Tto + Tu)/Tu));   az = Vc*(dS3(t/Tu) - dS3((t - Tto + Tu)/Tu))/Tu;
    tc = interp1(Vx(Vx > 1 & s < 1), t(Vx > 1 & s < 1), opt.wave(3));   Tb = opt.wave(2);
    u  = (1 + cos(min(max(2*pi*(t - tc)/Tb, -pi), pi)))/2;      % 고도 물결 : 2 초에 걸쳐 -크기, Tb 동안 +크기 까지 올랐다 내려옴, 2 초에 걸쳐 0
    hw = opt.wave(1)*(2*u.^2 - S7((t - tc + Tb/2 + 2)/2) + S7((t - tc - Tb/2)/2));
    vw = gradient(hw, 0.001);   Vz = Vz + vw;   az = az + gradient(vw, 0.001);
else
tDip = interp1(Vx(Vx > 1 & s < 1), t(Vx > 1 & s < 1), opt.dip(3)) - opt.dip(2)/2;
b1  = (t - Tto)/opt.T1;    b3 = (t - Tto - opt.T + opt.T3)/opt.T3;   bd = (t - tDip)/opt.dip(2);
if opt.dipOrder == 5, Sd = @S5;   dSd = @dS5; else, Sd = @S3;   dSd = @dS3; end
f0  = opt.Vz0*S3(t/Tu) - opt.Vz0*S3(b1) - opt.dip(1)*(Sd(bd) - S3(b3));      % Vz = f0 + Vm f1
f1  = S3(b1) - S3(b3);
Vm  = (pr.dH - trapz(t, f0)) / trapz(t, f1);
Vz  = f0 + Vm*f1;
az  = opt.Vz0*dS3(t/Tu)/Tu + (Vm - opt.Vz0)*dS3(b1)/opt.T1 - opt.dip(1)*dSd(bd)/opt.dip(2) - (Vm - opt.dip(1))*dS3(b3)/opt.T3;
end
h   = cumtrapz(t, Vz);
k   = round((0:opt.dt:tEnd+1e-9)/0.001) + 1;
P   = struct('t', t(k), 'Vx', Vx(k), 'ax', ax(k), 'Vz', Vz(k), 'az', az(k), 'x', x(k), 'h', h(k), ...
             'Tto', Tto, 'Vm', Vm, 'Tu', Tu);
P.seed = seed(k);
P.gam = atan2(P.Vz, P.Vx);   P.gam(1) = pi/2;
P.V   = hypot(P.Vx, P.Vz);
    function [V, a] = goV(A)
        Acur = A;   V = zeros(size(t));   a = V;   hs = t(2) - t(1);
        for i = i0:i1
            k1 = acc(V(i-1), i-1);   V(i) = V(i-1) + hs*acc(V(i-1) + hs/2*k1, i-1);   a(i) = acc(V(i), i);
        end
        V(i1+1:end) = V(i1);
    end
    function y = acc(v, i)
        c = max(min(opt.capUse*cap(min(v, 6), min(ft(v) + seed(i), 45)), opt.aMax), 0);   r = max(ref0(i), 0);
        y = c*r/max((c^6 + r^6)^(1/6), 1e-12);
    end
    function y = ref0(i), y = Acur*Vend*dS3(s(i))/opt.T; end
end

function y = lastOf(V), y = V(end); end

function F = capTable(opt, env)
% 피치 0, 상승률 Vz0 에서 낼 수 있는 앞방향 가속도 (수평 속력, 틸트)
Vzc = opt.Vz0;   if opt.seq, Vzc = 0; end
v = [0 0.5 1 2 3 4 6];   d = [0 2 5 10 20 30 45];   a = zeros(numel(v), numel(d));   of = optimoptions('fsolve', 'Display', 'off');
for i = 1:numel(v)
    y = [1.18; 1.27; 0];
    for j = 1:numel(d)
        K = @(q) struct('Vx', v(i), 'Vz', Vzc, 'ax', q(3), 'az', 0);
        y = fsolve(@(q) balance([0; 100*q(1:2); 0], K(q), deg2rad(d(j)), 0, 0, env), y, of);   a(i, j) = y(3);
    end
end
F = griddedInterpolant({v, d}, a, 'spline');
end

%% ---- 틸트 : 수평 속력의 함수 ------------------------------------------------
function P = makeTilt(P, opt)
[P.tiltFun, P.Vsw] = tiltFun(opt);
P.tilt = deg2rad(P.tiltFun(P.Vx) + P.seed);   P.tilt(P.t <= P.Tto) = 0;   P.tilt = min(P.tilt, pi/2);   P.tilt(P.Vx >= opt.V90) = pi/2;
end

function [f, Vs] = tiltFun(opt)
O  = opt.tiltO;   A = opt.tiltA;   C = opt.tiltB;   w = opt.round;
s0 = O(2)/O(1);   s1 = (A(2) - O(2))/(A(1) - O(1));   s2 = (C(2) - A(2))/(C(1) - A(1));   s3 = opt.tiltSlope;
Ve = opt.V90 - w(4)/2;                                  % 마지막 모서리 가운데
Vs = (90 - s3*Ve - A(2) + s2*A(1))/(s2 - s3);           % 유지 직선과 마지막 직선이 만나는 속력
f  = @(V) s0*V + (s1 - s0)*bend(V - O(1), w(1)) + (s2 - s1)*bend(V - A(1), w(2)) + (s3 - s2)*bend(V - Vs, w(3)) - s3*bend(V - Ve, w(4));
end

function y = bend(x, w)
% 기울기가 폭 w 안에서 0 -> 1 로 부드럽게 바뀌는 꺾임
s = min(max(x/w + 0.5, 0), 1);   y = w*(s.^3 - s.^4/2) + max(x - w/2, 0);
end

function y = deOf(V, opt), y = deg2rad(opt.deG(1))*S3((V - opt.deG(2))/(opt.deG(3) - opt.deG(2))); end

%% ---- 역산 : 모든 시점의 식을 한꺼번에 -----------------------------------------
function B = solveAll(P, opt, env)
N  = numel(P.t);   dt = opt.dt;   sc = [deg2rad(10); 50; 50; deg2rad(20)];
iS = find(P.Vx >= opt.Vnr, 1);   tS = P.t(iS);   tE = P.Tto + opt.T;
A  = struct('de', deOf(P.Vx, opt), 'w', S3((P.Vx - opt.Vnr)/opt.blend), 'nRef', 90*(1 - S3((P.t - tS)/(tE - tS))));
lb = zeros(4, N);   ub = lb;   Y = lb;   y = [0; env.tp.hover.u(1); env.tp.hover.u(2); 0];   kk = 1:N;
if dt < 0.05 - 1e-9                                     % 촘촘한 간격 : 0.05 s 답을 출발값으로
    o2 = opt;   o2.dt = 0.05;   P2 = makeTilt(makeProfile(o2, env), o2);   B2 = solveAll(P2, o2, env);
    Y  = interp1(P2.t, [B2.theta; B2.y].', P.t, 'pchip').';   kk = [];
end
for k = kk                                             % 출발값 : 각속도 0 으로 시점마다
    [lb(:, k), ub(:, k)] = boxOf(P, k, opt, env);
    fun = @(v) rowsAt(v.*sc, P1(P, k), P.tilt(k), 0, 0, A, k, sc, env);
    y   = sc.*lsqnonlin(fun, min(max(y, lb(:, k) + 1e-7), ub(:, k) - 1e-7)./sc, lb(:, k)./sc, ub(:, k)./sc, env.opt);
    Y(:, k) = y;
end
if ~isempty(kk), Y(1,:) = smoothdata(Y(1,:), 'gaussian', round(0.5/dt)); end     % 출발값만 다듬음 (답은 아래 뉴턴법이 식을 만족할 때까지 다시 구함)
S  = repmat(sc, 1, N);   B.iter = 0;
for it = 1:4
    A.nRef = Y(3, iS)*(1 - S3((P.t - tS)/(tE - tS)));
    [Y, rn, nk] = newton(Y, S, @(Z) allRows(Z, P, A, sc, dt, env));   B.iter = B.iter + nk;
end
B.res = rn;                                             % 남은 오차 (한계는 여기서 안 넣음 -> checkLimits 가 검사)
[q, qd] = pitchRate(Y(1,:), dt);
B.theta = Y(1,:);   B.q = q;   B.qd = qd;   B.y = Y(2:4,:);   B.row = zeros(1, N);   B.e = zeros(3, N);
for k = 1:N
    [B.e(:, k), c] = balance(Y(:, k), P1(P, k), P.tilt(k), q(k), qd(k), env);
    B.row(k) = max(c);
end
B.nd  = [gradient(B.y(1,:), dt); gradient(B.y(2,:), dt)];
B.cmd = [B.y(1,:) + env.tau(2)*B.nd(1,:);  max(B.y(2,:) + env.tau(3)*B.nd(2,:), 0);  P.tilt;  B.y(3,:)];
B.tiltRate = gradient(P.tilt, dt);   B.deRate = gradient(B.y(3,:), dt);
B.alpha = B.theta - P.gam;
end

function [Y, rn, k] = newton(Y, S, fun)
% F(Y) = 0.  줄이 안 줄면 감쇠 (LM) 를 키움
mu = 0;   [F, J] = fun(Y);   rn = norm(F);
for k = 1:60
    if max(abs(F)) < 1e-9, break, end
    if mu == 0, d = -(J\F); else, d = -((J.'*J + mu*speye(size(J)))\(J.'*F)); end
    d = reshape(d, size(Y));   la = min(1, 1/max(abs(d(:))));   ok = false;
    for j = 1:6
        Yn = Y + la*d.*S;   Fn = fun(Yn);
        if norm(Fn) < rn, ok = true;   break, end
        la = la/2;
    end
    if ok
        dr = (rn - norm(Fn))/rn;   Y = Yn;   [F, J] = fun(Y);   rn = norm(F);   mu = mu/10*(mu > 1e-9);
        if dr < 1e-6, break, end
    else
        if mu > 1e3, break, end
        mu = max(10*mu, 1e-6);
    end
end
end

function [q, qd] = pitchRate(th, dt)
a  = [th(1), th, th(end)];
q  = (a(3:end) - a(1:end-2))/(2*dt);   qd = (a(3:end) - 2*a(2:end-1) + a(1:end-2))/dt^2;
end

function r = rowsAt(y, K, tilt, q, qd, A, k, sc, env)
r = [balance(y, K, tilt, q, qd, env); (1 - A.w(k))*(y(4) - A.de(k))/sc(4) - A.w(k)*(y(3) - A.nRef(k))/sc(3)];
end

function [F, J] = allRows(Y, P, A, sc, dt, env)
N = size(Y, 2);   F = rowsAll(Y);
if nargout < 2, F = F(:);   return, end
I = [];   JJ = [];   V = [];   h = 1e-5;
for i = 1:4
    nC = 1 + 2*(i == 1);                                % 피치만 이웃 시점 식에 들어감
    for c = 1:nC
        a  = c:nC:N;   Yp = Y;   Yp(i, a) = Yp(i, a) + h*sc(i);
        D  = (rowsAll(Yp) - F)/h;
        for off = -(nC > 1):(nC > 1)
            b = a + off;   ok = b >= 1 & b <= N;   ak = a(ok);   bk = b(ok);
            I  = [I; reshape((1:4).' + 4*(bk - 1), [], 1)]; %#ok<AGROW>
            JJ = [JJ; repelem(i + 4*(ak - 1), 4).']; %#ok<AGROW>
            V  = [V; reshape(D(:, bk), [], 1)]; %#ok<AGROW>
        end
    end
end
J = sparse(I, JJ, V, 4*N, 4*N);   F = F(:);
    function R = rowsAll(Z)
        [q, qd] = pitchRate(Z(1,:), dt);   R = zeros(4, N);
        for k = 1:N, R(:, k) = rowsAt(Z(:, k), P1(P, k), P.tilt(k), q(k), qd(k), A, k, sc, env); end
    end
end

function K = P1(P, k)
K = struct('Vx', P.Vx(k), 'Vz', P.Vz(k), 'ax', P.ax(k), 'az', P.az(k));
end

function [lb, ub] = boxOf(P, k, opt, env)
[aU, aD] = AlphaConstraint(P.V(k), env.p);
lo = -deg2rad(1);   if P.t(k) > P.Tto + 1e-9, lo = deg2rad(opt.thetaMin); end
lb = [max(lo, P.gam(k) - aD); env.p.rotor.nMin; 0; -env.prob.elevMax];
ub = [min(env.pUp, P.gam(k) + aU); env.prob.nMax; env.prob.nMax; env.prob.elevMax];
end

function [e, c] = balance(z, K, tilt, q, qd, env)
% z = [피치; 앞로터; 뒤로터; 엘리베이터].  e = [기체축 앞뒤 g; 기체축 상하 g; 피치 각가속도 rad/s2]
s = sin(z(1));   cs = cos(z(1));
u = K.Vx*cs + K.Vz*s;   w = K.Vx*s - K.Vz*cs;
g = PointConstraint([u; w; q; z(1); 0; 0; tilt; z(2); z(3); z(4); z(2); z(3); tilt; z(4); 0], env.p, env.cst, env.nX);
e = [(g(1) - (K.ax*cs + K.az*s - q*w))/env.gr
     (g(2) - (K.ax*s - K.az*cs + q*u))/env.gr
     g(3) - qd];
c = g(env.nX+1:end);
end

%% ---- 6 : 한계 검사 --------------------------------------------------------
function chk = checkLimits(P, B, opt, env)
pr = env.prob;   chk = struct('name', {}, 'value', {}, 'limit', {}, 'pass', {}, 'at', {});
[aU, aD] = AlphaConstraint(P.V, env.p);
use = max(B.alpha./aU, -B.alpha./aD);   use(P.V < 0.2) = 0;
add('힘 균형 오차 [g]',               max(abs(B.e(1:2,:))), 0.005);
add('모멘트 균형 오차 [rad/s2]',       abs(B.e(3,:)), 0.05);
add('앞 로터 명령 [rpm]',             60*B.cmd(1,:), 60*pr.nMax);
add('뒤 로터 명령 [rpm]',             60*B.cmd(2,:), 60*pr.nMax);
add('앞 로터 변화율 [rev/s2]',         abs(B.nd(1,:)), pr.rotorRateAcc);
add('뒤 로터 변화율 [rev/s2]',         abs(B.nd(2,:)), pr.rotorRateAcc);
add('엘리베이터 [deg]',               abs(rad2deg(B.y(3,:))), rad2deg(pr.elevMax));
add('엘리베이터 속도 [deg/s]',         abs(rad2deg(B.deRate)), rad2deg(pr.elevRate));
add('틸트 속도 [deg/s]',              abs(rad2deg(B.tiltRate)), rad2deg(pr.tiltRate));
add('틸트 기울기 초과, 시간 노드마다 [deg]', nodeSlope(P, rad2deg(pr.tiltTabSlopeMax)), rad2deg(pr.tiltTabMidTol));
add('틸트 되돌아감 [deg]',             -rad2deg(diff(P.tilt)), 0);
add('피치 최대 [deg]',                rad2deg(B.theta), rad2deg(env.pUp));
add('기수 숙임, 이륙 포함 [deg]',      -rad2deg(B.theta), -opt.thetaMin + 0.005);
add('받음각 / 허용값',                use, 1);
add('전진비 · VRS 줄 (<= 0)',         B.row, 1e-6);
add('수평 가속도 [m/s2]',             P.ax, 1.2);
add('상승률 [m/s]',                   P.Vz, pr.climbMax);
add('수평거리 [m]',                   P.x, pr.xMax);
    function add(nm, v, lim)
        [m, i] = max(v);
        chk(end+1) = struct('name', nm, 'value', m, 'limit', lim, 'pass', m <= lim*(1 + 1e-6*sign(lim)) + 1e-9, 'at', P.t(min(i, numel(P.t))));
    end
end

function y = nodeSlope(P, S)
% 최적화기 (TiltFreeConstraint) 와 같은 식 : 이웃 시점의 틸트 증가 - S x 속력 증가, 천이 첫 노드 포함
i = find(P.t <= P.Tto + 1e-9, 1, 'last');   y = [zeros(1, i-1), rad2deg(diff(P.tilt(i:end))) - S*diff(P.Vx(i:end))];
end

%% ---- 모델을 바꿔 다시 역산 (경과 · 틸트 그대로) ----------------------------------
function V = varyModel(P, B, opt, env)
nm = {'후류 속도 75 %', '후류 속도 50 %', '면내항력 2 배'};   V = struct('name', nm, 'B', [], 'chk', []);
fprintf('모델을 바꿔 같은 속도 · 상승률 · 틸트로 다시 역산\n');
for i = 1:3
    e = env;
    if i < 3, e.p.wash.kwScale = 0.75 - 0.25*(i - 1);
    else, e.p.rotor.kInPlane = 2*e.p.rotor.kInPlane;   e.p.rotor.fInPlane = 2*e.p.rotor.fInPlane; end
    V(i).B = solveAll(P, opt, e);   V(i).chk = checkLimits(P, V(i).B, opt, e);
    bad = {V(i).chk(~[V(i).chk.pass]).name};   if isempty(bad), bad = {'없음'}; end
    fprintf('  %-16s 피치 최대 %.1f, 원래와 피치 차이 최대 %.1f deg, 불합격 : %s\n', nm{i}, rad2deg(max(V(i).B.theta)), ...
            rad2deg(max(abs(V(i).B.theta - B.theta))), strjoin(strtrim(bad), ', '));
end
end

%% ---- 13 ~ 14.5 m/s : 틸트 직선 위에서 낼 수 있는 최대 수직 가속 -----------------------
function G = gapMap(P, opt, env)
Vg = 13:0.1:14.4;   deL = [0 -3 -5 -7.5 -10 -12];   az = nan(numel(Vg), numel(deL));   nR = az;
tr = P.Vx > 1 & P.t < P.Tto + opt.T - 0.1;   sc = [50; 50; 5];
of = optimoptions('fsolve', 'Display', 'off', 'FunctionTolerance', 1e-14);
fprintf('최대 수직 가속 [m/s2] (뒤로터 rev/s), 가로 = 엘리베이터 [deg], 피치 · 받음각 한계 안\n   Vx  틸트  필요');   fprintf('%12.1f', deL);   fprintf('\n');
for i = 1:numel(Vg)
    K = struct('Vx', Vg(i), 'Vz', interp1(P.Vx(tr), P.Vz(tr), Vg(i)), 'ax', interp1(P.Vx(tr), P.ax(tr), Vg(i)), 'az', 0);
    need = interp1(P.Vx(tr), P.az(tr), Vg(i));   gm = atan2(K.Vz, K.Vx);   [aU, ~] = AlphaConstraint(hypot(K.Vx, K.Vz), env.p);
    for j = 1:numel(deL)
        y = [128; 95; 0];
        for th = linspace(min(env.pUp, gm + aU), deg2rad(4), 30)
            fun = @(v) balance([th; v(1:2).*sc(1:2); deg2rad(deL(j))], setfield(K, 'az', v(3)*sc(3)), deg2rad(P.tiltFun(Vg(i))), 0, 0, env); %#ok<SFLD>
            [v, e] = fsolve(fun, y./sc, of);
            if norm(e) < 1e-6 && v(2) > 0 && v(1)*sc(1) < env.prob.nMax
                y = v.*sc;   if ~(y(3) <= az(i, j)), az(i, j) = y(3);   nR(i, j) = y(2); end
            end
        end
    end
    fprintf('%5.1f %5.1f %5.2f', Vg(i), P.tiltFun(Vg(i)), need);   fprintf(' %5.2f (%3.0f)', [az(i, :); nR(i, :)]);   fprintf('\n');
end
G = struct('V', Vg, 'de', deL, 'az', az, 'nR', nR);
end

function printChecks(P, B, chk)
fprintf('상승률 Vm %.3f m/s, 틸트 전환 속력 %.2f m/s, 끝 : 수평 %.1f m, 고도 %.2f m\n', P.Vm, P.Vsw, P.x(end), P.h(end));
fprintf('힘 균형 오차 > 0.005 g : %s\n', spans(P, max(abs(B.e(1:2,:))) > 0.005));
fprintf('모멘트 오차 > 0.05 rad/s2 : %s\n', spans(P, abs(B.e(3,:)) > 0.05));
fprintf('역산 반복 %d 번, 남은 오차 %.1e\n', B.iter, B.res);
isB = contains({chk.name}, '균형');   v = {'불합격', '합격'};
fprintf('판정 1 균형 : %s\n판정 2 한계 : %s\n', v{1 + all([chk(isB).pass])}, v{1 + all([chk(~isB).pass])});
for c = chk
    mk = 'PASS';   if ~c.pass, mk = 'FAIL'; end
    fprintf('  %-34s %10.3f  한계 %9.3f  %s  (t = %.1f s)\n', c.name, c.value, c.limit, mk, c.at);
end
end

function s = spans(P, i)
if ~any(i), s = '없음';   return, end
d = diff([0, i, 0]);   a = find(d == 1);   b = find(d == -1) - 1;   s = '';
for k = 1:min(numel(a), 6)
    s = [s, sprintf('%.2f~%.2f s [Vx %.1f~%.1f, 틸트 %.0f~%.0f]  ', P.t(a(k)), P.t(b(k)), P.Vx(a(k)), P.Vx(b(k)), rad2deg(P.tilt(a(k))), rad2deg(P.tilt(b(k))))]; %#ok<AGROW>
end
if numel(a) > 6, s = [s, sprintf('... 총 %d 구간', numel(a))]; end
end

%% ---- 재생용 꼴 -------------------------------------------------------------
function sol = makeSol(P, B, opt)
c = cos(B.theta);   s = sin(B.theta);
x = [P.Vx.*c + P.Vz.*s;  P.Vx.*s - P.Vz.*c;  B.q;  B.theta;  P.h;  P.x];
z = [P.tilt;  B.y(1,:);  B.y(2,:);  B.y(3,:)];
n = numel(P.t);   if mod(n, 2) == 0, n = n - 1; end
a = 1:2:n;   b = 2:2:n-1;                                   % 노드 / 중점
sol = struct('t', P.t(a), 'x', x(:, a), 'z', z(:, a), 'u', B.cmd(:, a), 'tm', P.t(b), 'xm', x(:, b), ...
             'commandMode', 'continuous', 'Ttakeoff', P.Tto, 'Ttrans', opt.T);
end

function printReport(out)
mk = 'FAIL';   if out.pass, mk = 'PASS'; end
fprintf('판정 3 재생 : %s\n', mk);
for it = out.report.items
    m = 'PASS';   if ~it.pass, m = 'FAIL'; end
    fprintf('  %-28s %12.4g  한계 %12.4g  %s  %s\n', it.name, it.value(1), it.limit(1), m, it.note);
end
end

%% ---- 그림 ------------------------------------------------------------------
function fig = drawAll(out, env)
P = out.P;   B = out.B;   hasR = isfield(out, 'R');
fig = figure('Color', 'k', 'Position', [60 60 1500 900], 'Name', 'Profile transition');
tl  = tiledlayout(fig, 3, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
Tto = P.Tto;   c1 = [0.35 0.75 1];   c2 = [1 0.6 0.25];   cr = [1 1 1];
ax = panel('horizontal distance [m]', 'altitude [m]');   plot(ax, P.x, P.h, 'Color', c1, 'LineWidth', 1.8);
if hasR, plot(ax, out.R.x(6,:), out.R.x(5,:), '--', 'Color', cr); end
ax = panel('time [s]', 'speed [m/s]');   plot(ax, P.t, P.Vx, 'Color', c1, 'LineWidth', 1.8);   plot(ax, P.t, P.Vz, 'Color', c2, 'LineWidth', 1.8);   leg(ax, {'V_x', 'V_z'});
ax = panel('time [s]', 'acceleration [m/s^2]');   plot(ax, P.t, P.ax, 'Color', c1, 'LineWidth', 1.8);   plot(ax, P.t, P.az, 'Color', c2, 'LineWidth', 1.8);   leg(ax, {'a_x', 'a_z'});
ax = panel('horizontal speed [m/s]', 'tilt [deg]');   plot(ax, P.Vx, rad2deg(P.tilt), 'Color', c1, 'LineWidth', 1.8);
ax = panel('time [s]', 'angle [deg]');   plot(ax, P.t, rad2deg(B.theta), 'Color', c1, 'LineWidth', 1.8);
al = rad2deg(B.alpha);   al(P.V < 4) = nan;   plot(ax, P.t, al, 'Color', c2, 'LineWidth', 1.8);   leg(ax, {'pitch', 'alpha (V > 4)'});
yline(ax, 10, ':', 'Color', [0.6 0.6 0.6], 'HandleVisibility', 'off');   yline(ax, -4, ':', 'Color', [0.6 0.6 0.6], 'HandleVisibility', 'off');
ax = panel('time [s]', 'rotor speed [rpm]');   plot(ax, P.t, 60*B.y(1,:), 'Color', c1, 'LineWidth', 1.8);   plot(ax, P.t, 60*B.y(2,:), 'Color', c2, 'LineWidth', 1.8);
if hasR, plot(ax, out.R.t, 60*out.R.uAct(1,:), '--', 'Color', cr);   plot(ax, out.R.t, 60*out.R.uAct(2,:), '--', 'Color', cr); end
yline(ax, 60*env.prob.nMax, ':', 'Color', [0.6 0.6 0.6], 'HandleVisibility', 'off');   leg(ax, {'front', 'rear'});
ax = panel('time [s]', 'rotor accel [rev/s^2]');   plot(ax, P.t, B.nd(1,:), 'Color', c1, 'LineWidth', 1.4);   plot(ax, P.t, B.nd(2,:), 'Color', c2, 'LineWidth', 1.4);
yline(ax, [-50 50], ':', 'Color', [0.6 0.6 0.6], 'HandleVisibility', 'off');   leg(ax, {'front', 'rear'});
ax = panel('time [s]', 'elevator [deg]');   plot(ax, P.t, rad2deg(B.y(3,:)), 'Color', c1, 'LineWidth', 1.8);   yline(ax, [-15 15], ':', 'Color', [0.6 0.6 0.6]);
if hasR, plot(ax, out.R.t, rad2deg(out.R.uAct(4,:)), '--', 'Color', cr); end
ax = panel('time [s]', 'balance error');   plot(ax, P.t, max(abs(B.e(1:2,:))), 'Color', c1);   plot(ax, P.t, abs(B.e(3,:)), 'Color', c2);   leg(ax, {'force [g]', 'moment [rad/s^2]'});
    function a = panel(xl, yl)
        a = nexttile(tl);   hold(a, 'on');   grid(a, 'on');
        set(a, 'Color', 'k', 'XColor', 'w', 'YColor', 'w', 'GridColor', [0.5 0.5 0.5], 'FontSize', 9);
        xlabel(a, xl);   ylabel(a, yl);
        if strcmp(xl, 'time [s]'), xline(a, Tto, ':', 'Color', [0.5 0.5 0.5], 'HandleVisibility', 'off');   xlim(a, [0 P.t(end)]); end
    end
    function leg(a, nm)
        legend(a, nm, 'TextColor', 'w', 'Color', 'k', 'EdgeColor', [0.4 0.4 0.4], 'Location', 'best');
    end
end
