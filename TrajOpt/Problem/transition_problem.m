function P = transition_problem(p, prob)
%TRANSITION_PROBLEM  천이 (호버 -> 순항) 문제.  P = TRANSITION_PROBLEM(p, prob)
%   흐름 · 설정 = PLAN_PROBLEM (천이 · 역천이 공통).  이 파일 = 천이 전용 부품 :
%     TRIMGUESS     첫 출발값 (준정상 이륙 + 천이 경로, 명령은 노드마다 LSQNONLIN)
%     MAPGUESS      출발값 -> 지도 곡선 (이륙 수직 + 천이) 맞춤
%     TERMINALROWS  끝 조건 줄 (순항 도달 · 정착)
%     REPLAYCHECK   재생 판정 (CHECKTRAJECTORYG)
if nargin < 2, prob = []; end
ra = isstruct(prob) && isfield(prob, 'pathShape') && strcmpi(prob.pathShape, 'rightAngle');   % 직각 경로 (PLAN_PROBLEM)
parts = struct('name', 'transition_problem', 'dir', 'fwd', ...
               'guess', @trimGuess, 'mapGuess', @(varargin) mapGuess(varargin{:}, ra), ...
               'terminalRows', @terminalRows, 'replay', @replayCheck);
P = plan_problem(p, prob, parts);
end

%% ------------------------------------------------------------------------
function [c, GC] = terminalRows(E, P, wantJac)
%TERMINALROWS  Cruise reached and settled, as bands (<= 0) at every terminal
%   node: ground vertical and forward acceleration (what cruise MEANS: the
%   accelerations against the ground, not the rotating body axes), pitch
%   acceleration, climb rate, front rotor and elevator at rest, pitch rate,
%   and the airspeed within +-term.V of Vend.  16 rows per node.
%   F(5:6) 는 s_d · a_s 라서 상승률 · 전방 속도는 기체 속도로 계산
prob = P.prob;   L = P.L;   nv = L.nv;   nTot = L.nTot;
X = E.X;   F = E.F;
iT  = prob.termNodes(:).';
nCTper = 16;
c  = zeros(nCTper*numel(iT), 1);
for m = 1:numel(iT)
    kt  = iT(m);
    fT  = F(:, kt);
    sth = sin(X(4,kt));   cth = cos(X(4,kt));
    qN  = X(3,kt);
    hDot  = X(1,kt)*sth - X(2,kt)*cth;           % climb rate
    xeDot = X(1,kt)*cth + X(2,kt)*sth;           % ground forward speed
    hdd  = fT(1)*sth - fT(2)*cth + qN*xeDot;     % ground vertical acceleration
    xedd = fT(1)*cth + fT(2)*sth - qN*hDot;      % ground forward acceleration
    V2 = X(1,kt)^2 + X(2,kt)^2;
    c(nCTper*(m-1) + (1:nCTper)) = ...
         [ band(hdd,     prob.term.acc)
           band(xedd,    prob.term.acc)
           band(fT(3),   prob.term.qdot)
           band(hDot,    prob.term.hdot)
           band(fT(8),   prob.term.rest_n)
           band(fT(10),  prob.term.rest_e)
           band(qN,      prob.term.q)
           (V2 - (prob.Vend + prob.term.V)^2) / prob.Vend^2
           ((prob.Vend - prob.term.V)^2 - V2) / prob.Vend^2 ];
end
GC = [];
if ~wantJac, return, end
Jn = E.Jn;
eU = zeros(1, nv);  eU(1)  = 1;         % x = [ub wb q theta s s_d], u_b is 1st
eW = zeros(1, nv);  eW(2)  = 1;         % w_b is 2nd
eQ = zeros(1, nv);  eQ(3)  = 1;         % q is 3rd
eT = zeros(1, nv);  eT(4)  = 1;         % theta is 4th
tol  = [prob.term.acc, prob.term.acc, prob.term.qdot, prob.term.hdot, ...
        prob.term.rest_n, prob.term.rest_e, prob.term.q];
iC = zeros(nCTper*nv*numel(iT), 1);  jC = iC;  vC = iC;  nc = 0;
for m = 1:numel(iT)
    kt  = iT(m);
    fT  = F(:, kt);
    sth = sin(X(4,kt));   cth = cos(X(4,kt));   qN = X(3,kt);
    hDot  = X(1,kt)*sth - X(2,kt)*cth;
    xeDot = X(1,kt)*cth + X(2,kt)*sth;
    gH = sth*eU - cth*eW + xeDot*eT;              % d(hDot)  / d(block)
    gX = cth*eU + sth*eW - hDot*eT;               % d(xeDot) / d(block)
    gHdd  =  sth*Jn{kt}(1,:) - cth*Jn{kt}(2,:) + qN*gX ...
             + (fT(1)*cth + fT(2)*sth)*eT + xeDot*eQ;
    gXedd =  cth*Jn{kt}(1,:) + sth*Jn{kt}(2,:) - qN*gH ...
             + (-fT(1)*sth + fT(2)*cth)*eT - hDot*eQ;
    gList = { gHdd, gXedd, Jn{kt}(3,:), gH, Jn{kt}(8,:), Jn{kt}(10,:), eQ };
    BT = zeros(nCTper, nv);
    for j = 1:numel(gList)
        gRow = gList{j} / tol(j);
        BT(2*j-1, :) =  gRow;
        BT(2*j,   :) = -gRow;
    end
    BT(end-1, 1) =  2*X(1,kt) / prob.Vend^2;     % upper speed band
    BT(end-1, 2) =  2*X(2,kt) / prob.Vend^2;
    BT(end,   1) = -2*X(1,kt) / prob.Vend^2;     % lower speed band
    BT(end,   2) = -2*X(2,kt) / prob.Vend^2;
    [iC, jC, vC, nc] = addTripletsG(iC, jC, vC, nc, nCTper*(m-1) + (1:nCTper).', ...
                                    (kt-1)*nv + (1:nv), BT);
end
GC = sparse(jC(1:nc), iC(1:nc), vC(1:nc), nTot, nCTper*numel(iT));
end

function r = band(v, tol)
%BAND  |v| <= tol as two rows <= 0, in units of tol.
r = [ v/tol - 1
     -v/tol - 1 ];
end

%% ------------------------------------------------------------------------
function [R, pass, report] = replayCheck(sol, p, prob)
%REPLAYCHECK  The commands alone, linearly interpolated, through the run
%   loop at its fine step, judged by CHECKTRAJECTORYG (open loop).
inputFcn = @(t, x, z, pp, s) deal(planCmdG(sol, t), s);
R = runSim3DOFG(inputFcn, p, prob.Tplan, ...
        struct('u', sol.x(1,1), 'w', sol.x(2,1), 'q', sol.x(3,1), ...
               'theta', sol.x(4,1), 'h', sol.x(5,1), 'xe', sol.x(6,1), ...
               'delta', sol.z(1,1), 'nFront', sol.z(2,1), 'nRear', sol.z(3,1), ...
               'de', sol.z(4,1)));
spec = struct('Vend', prob.Vend, 'dH', prob.dH);
[pass, report] = checkTrajectoryG(R, p, spec);
end

%% ------------------------------------------------------------------------
function [V0, G] = trimGuess(tk, prob, p, nv, x0, z0, u0, xf, zf, uf, nTrans, tab)
%TRIMGUESS  Quasi-steady start (default since 2026-10-07): a chosen takeoff
%   + transition path (smoothstep speed, flight-path angle g0*4s(1-s) solved
%   so the climb comes out right) with the commands solved node by node by
%   LSQNONLIN so the forces give that path's accelerations.  A second pass
%   holds a rate-limited tilt when the first one slews too fast.
N     = numel(tk);
tk    = tk(:).';
grav  = p.aero.g;
Tto   = prob.Ttakeoff;   T = prob.T;   Vend = prob.Vend;
hasTO = Tto > 0;
if hasTO, hGate = prob.takeoff.hGate; vGate = 1.0; else, hGate = x0(5); vGate = 0; end
if hasTO && isfield(prob.takeoff, 'vGate') && ~isempty(prob.takeoff.vGate) && prob.takeoff.vGate > 0
    vGate = prob.takeoff.vGate;      % 관문 통과 속력 하한과 같게 (2026-11-07)
end
ra = hasTO && isfield(prob, 'pathShape') && strcmpi(prob.pathShape, 'rightAngle');
if ra, vGate = 0; end               % 직각 경로 : 관문 (모서리) 정지, 수직 구간 = CLIMBSTOP
sFade = 0.2;                        % gate climb gone by here (speed ~2 m/s)
sTilt = 0.8;                        % reference tilt at 90 deg, rear rotor off
S  = @(x) 3*min(max(x,0),1).^2 - 2*min(max(x,0),1).^3;
dS = @(x) 6*min(max(x,0),1).*(1 - min(max(x,0),1));
sf   = linspace(0, 1, 4001);
fade = vGate * T * sFade * 0.5;                 % metres the fading gate climb adds
gainOf = @(g0) T * trapz(sf, Vend*S(sf).*tan(g0*4*sf.*(1-sf)));
g0  = fzero(@(g) gainOf(g) - (xf(5) - hGate - fade), [-0.6, 0.6]);
hF  = hGate + T*cumtrapz(sf, vGate*(1 - S(sf/sFade)) + Vend*S(sf).*tan(g0*4*sf.*(1-sf)));
% path rows: [h; hdot; hddot; xe; xedot; xeddot; s]
P = zeros(7, N);
for k = 1:N
    t = tk(k);
    if hasTO && t <= Tto + 1e-9
        if ra
            [h, hd, hdd] = climbStop(t, Tto, hGate);
        else
            a = t / Tto;
            h   = hGate*(3*a^2 - 2*a^3) + vGate*Tto*(a^3 - a^2);
            hd  = (hGate*(6*a - 6*a^2) + vGate*Tto*(3*a^2 - 2*a)) / Tto;
            hdd = (hGate*(6 - 12*a) + vGate*Tto*(6*a - 2)) / Tto^2;
        end
        P(:,k) = [h; hd; hdd; 0; 0; 0; 0];
    elseif t <= Tto + T + 1e-9
        s    = (t - Tto) / T;
        xd   = Vend*S(s);   xdd = Vend*dS(s)/T;   xe = Vend*T*(s^3 - s^4/2);
        gam  = g0*4*s*(1-s);   gamd = g0*4*(1-2*s)/T;
        hd   = vGate*(1 - S(s/sFade)) + xd*tan(gam);
        hdd  = -vGate*dS(s/sFade)/(sFade*T) + xdd*tan(gam) + xd*sec(gam)^2*gamd;
        P(:,k) = [interp1(sf, hF, s); hd; hdd; xe; xd; xdd; s];
    else
        P(:,k) = [xf(5); 0; 0; 0.5*Vend*T + Vend*(t - Tto - T); Vend; 0; 1];
    end
end
opts  = optimoptions('lsqnonlin', 'Display', 'off', 'FunctionTolerance', 1e-14, ...
                     'StepTolerance', 1e-12, 'OptimalityTolerance', 1e-12, ...
                     'MaxIterations', 400, 'MaxFunctionEvaluations', 1e4);
lam   = 0.05;
[pUp, pDn] = pitchLimG(p);
thLim = 0.9*max(pUp, pDn);   deLim = prob.elevMax;   nHi = 0.95*prob.nMax;   % thLim: a scale only
cmd   = zeros(4, N);   th = zeros(1, N);   res = zeros(1, N);
dt    = diff(tk);
tiltFix = [];   vKeep = [];   nPass = 1;   pass = 0;
while pass < nPass
pass  = pass + 1;
vPrev = [u0(1); u0(2); 0; x0(4); u0(4)];
for k = 1:N
    if k == 1,       cmd(:,k) = u0;  th(k) = x0(4);  continue, end
    if k >= nTrans,  cmd(:,k) = uf;  th(k) = xf(4);  continue, end
    s  = P(7,k);   r = min(s/sTilt, 1);
    vRef = [u0(1) + (uf(1) - u0(1))*s;  u0(2)*(1 - S(r));  (pi/2)*S(r); ...
            x0(4) + (xf(4) - x0(4))*s;  u0(4) + (uf(4) - u0(4))*s];
    lbv = [p.rotor.nMin; 0; 0; -0.9*pDn; -deLim];
    ubv = [nHi; nHi; pi/2; 0.9*pUp; deLim];
    if hasTO && tk(k) <= Tto + 1e-9, ubv(3) = 1e-6; end    % upright below the gate
    if pass == 2                         % tilt held (a box of 1e-6 rad)
        lbv(3) = tiltFix(k);   ubv(3) = tiltFix(k) + 1e-6;
        vRef(3) = tiltFix(k);  vPrev = vKeep(:,k);
    end
    fun = @(v) balanceRes(v, P(:,k), vRef, lam, p, grav, thLim, deLim);
    v   = lsqnonlin(fun, min(max(vPrev, lbv), ubv), lbv, ubv, opts);
    rv  = fun(v);
    res(k)   = norm(rv(1:3));
    cmd(:,k) = [v(1); v(2); v(3); v(5)];
    th(k)    = v(4);
    vPrev    = v;
end
if pass == 1 && ~isempty(tab)          % 틸트 표 : 경로 속력 (누적 최대) 에서 표를 읽어 틸트 고정
    vTab = hypot(P(5,:), P(2,:));
    if strcmp(tab.speed, 'horizontal'), vTab = P(5,:); end           % P 5 줄 = 수평 속도
    tiltFix = TiltSchedule(cummax(vTab), tab.V, tab.c0, tab.kind);
    if hasTO, tiltFix(tk <= Tto + 1e-9) = 0; end
    vKeep   = [cmd(1:2,:); tiltFix; th; cmd(4,:)];
    nPass   = 2;
elseif pass == 1 && max(abs(diff(cmd(3,:)) ./ dt)) > prob.tiltRate
    rMax = 0.9*prob.tiltRate;
    y = cmd(3,:);
    for k = 2:nTrans-1,  y(k) = min(max(y(k), y(k-1) - rMax*dt(k-1)), y(k-1) + rMax*dt(k-1)); end
    for k = nTrans-1:-1:2, y(k) = min(max(y(k), y(k+1) - rMax*dt(k)), y(k+1) + rMax*dt(k));   end
    if hasTO, y(tk <= Tto + 1e-9) = 0; end
    tiltFix = y;
    vKeep   = [cmd(1:2,:); tiltFix; th; cmd(4,:)];
    nPass   = 2;
end
end
q = gradient(th, tk);
V0 = zeros(nv*N, 1);
for k = 1:N
    if k == 1
        x = x0;   z = z0;   u = u0;
    elseif k >= nTrans
        x = xf;   x(5) = P(1,k);   x(6) = P(4,k);   z = zf;   u = uf;
    else
        c = cos(th(k));   sn = sin(th(k));
        x = [P(5,k)*c + P(2,k)*sn;  P(5,k)*sn - P(2,k)*c;  q(k);  th(k);  P(1,k);  P(4,k)];
        u = cmd(:,k);                         % [nF; nR; tilt; de]
        z = [u(3); u(1); u(2); u(4)];         % [tilt; nF; nR; de] = commands
    end
    V0((k-1)*nv + (1:nv)) = [x; z; u];
end
[resMax, kRes] = max(res);
G = struct('g0Deg', rad2deg(g0), 'vGate', vGate, ...
           'balanceResMax', resMax, 'balanceResNode', kRes, 'tiltPass2', nPass == 2, ...
           'tiltRateMaxDeg', rad2deg(max(abs(diff(cmd(3,:)) ./ dt))), ...
           'elevRateMaxDeg', rad2deg(max(abs(diff(cmd(4,:)) ./ dt))), ...
           'thetaMaxDeg', rad2deg(max(abs(th))), ...
           'nMaxRPM', 60*max(max(cmd(1:2,:))), 'xeEnd', P(4,end), ...
           't', tk, 'path', P, 'cmd', cmd, 'theta', th, 'res', res);
end

function [h, hd, hdd] = climbStop(t, T, H)
%CLIMBSTOP  정지 -> 높이 H 정지, 시간 T [s] : 가감속 tr (속도 smoothstep) + 등속 vPk = H / (T - tr)
tr  = min(3, T/3);   vPk = H / (T - tr);
S   = @(x) 3*x.^2 - 2*x.^3;   dS = @(x) 6*x.*(1 - x);   I = @(x) x.^3 - x.^4/2;
if t < tr
    a = t/tr;         h = vPk*tr*I(a);       hd = vPk*S(a);   hdd =  vPk*dS(a)/tr;
elseif t <= T - tr
    h = vPk*(tr/2 + t - tr);                 hd = vPk;        hdd = 0;
else
    b = (T - t)/tr;   h = H - vPk*tr*I(b);   hd = vPk*S(b);   hdd = -vPk*dS(b)/tr;
end
end

function r = balanceRes(v, Pk, vRef, lam, p, grav, thSc, deSc)
%BALANCERES  Force balance of one guess node (body x, z, pitch moment), plus
%   a small pull lam towards the reference commands.
th = v(4);   c = cos(th);   sn = sin(th);
xd = Pk(5);  hd = Pk(2);
X  = [xd*c + hd*sn;  xd*sn - hd*c;  0;  th;  Pk(1);  Pk(4);  v(3);  v(1);  v(2);  v(5)];
f  = planDynamic(X, [v(1); v(2); v(3); v(5)], p);
r  = [ (f(1) - (Pk(6)*c + Pk(3)*sn)) / grav
       (f(2) - (Pk(6)*sn - Pk(3)*c)) / grav
        f(3)
       lam * (v - vRef) ./ [p.rotor.nMax; p.rotor.nMax; pi/2; thSc; deSc] ];
end

%% ------------------------------------------------------------------------
function [Vn, C, kappa, knots, info] = mapGuess(G14, tk, iGate, p, nSeg, mult, ra)
%MAPGUESS  위치 [h xe] 를 담은 14 칸 출발값 G14 → 15 칸 Vn + 제어점 C [xe h]
%   s = 경로 길이 비율, kappa = 관문 노드의 s. 제어점은 고정할 것 빼고 최소제곱,
%   노드 s 를 곡선의 가장 가까운 점으로 다시 잡으며 반복
%   매듭 : [0, kappa, kappa2, 1] 경계, 조각 nSeg = [1 1 1], 겹수 mult = [2 2]
%   kappa2 = 천이 구간 (kappa ~ 1) 의 가운데.  이륙 조각 전방 제어점 (차수 + 1) 개 = 0
tk = tk(:).';
xe = G14(6,:);   h = G14(5,:);   Y = [xe(:), h(:)];
arc = [0, cumsum(hypot(diff(xe), diff(h)))];
if arc(end) <= 0
    error('transition_problem:mapGuess', '출발값 경로 길이가 0.');
end
s     = arc / arc(end);
kappa = s(iGate);
if ~(kappa > 0 && kappa < 1)
    error('transition_problem:mapGuess', '관문 매듭 kappa = %g (0 ~ 1 안이어야 함).', kappa);
end
kappa2 = kappa + 0.5*(1 - kappa);
knots = bspline_knots([0 kappa kappa2 1], nSeg, p, mult);
nCp   = numel(knots) - p - 1;
nEq   = 4;
cx = nan(nCp, 1);   cx(1:p+1) = 0;   cx(nCp) = xe(end);
ch = nan(nCp, 1);   ch(1) = h(1);    ch(nCp-nEq+1:nCp) = h(end);
if nargin > 6 && ra                                   % 직각 : 관문 ~ 끝 고도 제어점 고정 (PLAN_PROBLEM 범위와 같음)
    ch(any(full(bspline_path(knots, p, linspace(kappa, 1, 201).')) > 0, 1)) = h(end);
end
fitC  = @(ss) [fitAxis(full(bspline_path(knots, p, ss)), Y(:,1), cx), ...
               fitAxis(full(bspline_path(knots, p, ss)), Y(:,2), ch)];
errOf = @(ss, CC) sum(sum((full(bspline_path(knots, p, ss)) * CC - Y).^2));
s  = s(:);
C  = fitC(s);
e0 = errOf(s, C);   e = e0;   nIt = 0;
sD1 = linspace(0, kappa, 2001).';   sD2 = linspace(kappa, 1, 20001).';
Bd1 = full(bspline_path(knots, p, sD1));   Bd2 = full(bspline_path(knots, p, sD2));
N   = numel(s);
for it = 1:200
    sN = footPoints(Bd1*C, Bd2*C, sD1, sD2, Y, iGate, s);
    CN = fitC(sN);
    eN = errOf(sN, CN);
    if eN >= e * (1 - 1e-6), break, end
    s = sN;   C = CN;   e = eN;   nIt = it;
end
s  = s.';
sd = max(gradient(s, tk), 0);   sd(1) = 0;
as = gradient(sd, tk);
Vn = [G14(1:4,:); s; sd; G14(7:end,:); as];
Pk = full(bspline_path(knots, p, s)) * C;
info = struct('kappa', kappa, 'length', arc(end), 'iter', nIt, ...
              'fitRms0', sqrt(e0/N), 'fitRms', sqrt(e/N), ...
              'fitErrMax', max(hypot(Pk(:,1) - xe(:), Pk(:,2) - h(:))));
end

function s = footPoints(P1, P2, sD1, sD2, Y, iGate, s)
%FOOTPOINTS  노드마다 자기 조각에서 가장 가까운 점의 s (출발 · 관문 · 끝 고정, 순서 유지)
N = size(Y, 1);
for i = [2:iGate-1, iGate+1:N-1]
    if i < iGate
        [~, j] = min(sum((P1 - Y(i,:)).^2, 2));   s(i) = sD1(j);
    else
        [~, j] = min(sum((P2 - Y(i,:)).^2, 2));   s(i) = sD2(j);
    end
end
s(1:iGate) = cummax(s(1:iGate));
s(iGate:N) = cummax(s(iGate:N));
end

function c = fitAxis(B, y, c)
%FITAXIS  NaN 인 제어점만 최소제곱, 제어점이 안 줄어들게 (단조) 묶음
%   문제의 전방 · 고도 단조 줄과 같은 조건 -> 출발값이 그 줄을 처음부터 만족
%   (묶지 않은 맞춤은 제어점이 지그재그 : 전방 360 -> 86 -> 305 m)
Aex = zeros(0, numel(c));   bex = zeros(0, 1);
fr = isnan(c);   cf = c;   cf(fr) = 0;
if ~any(fr), return, end
n  = numel(c);
D  = sparse([1:n-1, 1:n-1], [1:n-1, 2:n], [ones(1,n-1), -ones(1,n-1)], n-1, n);   % c_j - c_j+1 <= 0
E  = speye(n);   E = E(:, fr);
opt = optimoptions('lsqlin', 'Display', 'off');
[z, ~, ~, flag] = lsqlin(B(:, fr), y - B*cf, [D*E; Aex*E], [-D*cf; bex - Aex*cf], [], [], [], [], [], opt);
if flag <= 0
    z = B(:, fr) \ (y - B*cf);                     % 실패하면 옛 방식 (문제 쪽 줄이 고침)
end
c(fr) = z;
end
