function [ceq, c, W] = rowsCasadi(V, P, o)
%ROWSCASADI  비선형 제약 전부 (NONLINEARCONSTRAINTS) 의 CasADi 판. 천이 · 역천이 공용.
%   [ceq, c, W] = ROWSCASADI(V, P, o)
%     V    casadi.MX, P.L.nTot x 1, 물리 단위
%     P    문제 구조체 (TRANSITION_PROBLEM · BACK_TRANSITION_PROBLEM 의 출력)
%     o    PLANTCASADI 의 선택 설정 (.table .epsV .epsWash)
%     ceq  등식 : 운동방정식 (DEFECTSCASADI), 위치 적분
%     c    부등식 (<= 0), 순서 = NONLINEARCONSTRAINTS :
%            전진비, 받음각 (구간 전체), 끝 조건, 점별 줄 (노드), 점별 줄 (가운데), 이륙 상승률,
%            위치 통로, 틸트 코리도어 · 기울기
%     W    목적함수 (OBJECTIVECASADI) 가 다시 쓰는 중간값, .count 묶음별 줄 수
%   안 옮긴 설정이 켜져 있으면 오류로 멈춤 (CHECKSUPPORTED).
%
%   See also NONLINEARCONSTRAINTS, POINTCONSTRAINT, PATHROWSG, POSITIONTUBEG, TILTFREECONSTRAINT.

if nargin < 3, o = struct(); end
if ~isfield(o, 'epsV'), o.epsV = 1e-3; end
checkSupported(P);
L  = P.L;   p = P.p;   prob = P.prob;   cst = P.cst;
nx = L.nx;   nz = L.nz;   nv = L.nv;   nX = L.nX;   N = L.N;   nM = L.nMid;
P  = timeGridG(V, P);                                        % 자유 T : 구간 시간 = T 의 1 차식
h  = reshape(P.dtk(1:nM), 1, nM);   iA = 1:N-1;   iB = 2:N;
fwd = ~isfield(prob, 'landing');

%% 점 : 노드, 가운데 점 (구동기 상태 = 지연의 정확해, 명령 = 직선)
Vn = reshape(V(1:nv*N), nv, N);
Xm = reshape(V(nv*N + (1:nx*nM)), nx, nM);
[AH, BH, fh] = lagCasadi(h, P, 0.5);
iZ = nx + (1:nz);   iU = nX+1:nv;
Zm = AH.*Vn(iZ, iA) + (1 - AH - BH).*Vn(L.cmdOf, iA) + BH.*Vn(L.cmdOf, iB);
Um = repmat(1 - fh, numel(iU), 1).*Vn(iU, iA) + repmat(fh, numel(iU), 1).*Vn(iU, iB);
Vm = [Xm; Zm; Um];

%% 위치 : 지면 속도의 심프슨 적분 = 0, 가운데 점 위치 = 에르미트
gv  = groundVel();   gvN = gv.map(N);   gvM = gv.map(nM);
vN  = gvN(Vn([1 2 4], :));   vM = gvM(Xm([1 2 4], :));                       % [전방; 고도]
pos = [V(L.pos.xe).'; V(L.pos.h).'];
h2  = [h; h];
rP  = pos(:, iB) - pos(:, iA) - (h2/6).*(vN(:, iA) + 4*vM + vN(:, iB));
pM  = 0.5*(pos(:, iA) + pos(:, iB)) + (h2/8).*(vN(:, iA) - vN(:, iB));
ceq = [defectsCasadi(V, P, o); rP(:)];

%% 점별 줄 : 상태 변화율 F (10), 전진비 2, 나머지 nExtra
pt  = pointFun(P, o);   ptN = pt.map(N);   ptM = pt.map(nM);
[Fn, Jn, En] = ptN(Vn, pos(2, :));
[~,  ~,  Em] = ptM(Vm, pM(2, :));

%% 받음각 : 구간 (u, w) 3 차 곡선의 조절점 4 개
hull = hullFun(p, cst, o.epsV);   hullM = hull.map(nM);
cH = hullM(Vn(1:2, iA), Fn(1:2, iA), Vn(1:2, iB), Fn(1:2, iB), h);

%% 끝 조건
iT = prob.termNodes(:).';
tf = terminalFun(prob, fwd);   tfM = tf.map(numel(iT));
cT = tfM(Vn(1:nX, iT), Fn(:, iT));

%% 이륙 상승률 상한 · 관문 상승 속력 하한
cC = casadi.MX(0, 1);
if isfield(P, 'climb') && ~isempty(P.climb)
    cl = P.climb;
    cC = ([vN(2, cl.nodes(:)).'; vM(2, cl.mids(:)).'] - cl.vMax)/cl.scale;
    if isfield(cl, 'vGateMin') && ~isempty(cl.vGateMin)
        cC = [cC; (cl.vGateMin - vN(2, cl.gateNode))/cl.scale];
    end
end

%% 위치 통로 : 곡선 위 점과의 거리
tube = prob.curveTube;
cp   = [V(L.cp.xe); V(L.cp.h)];
ds   = distFun(cst);   dsN = ds.map(N);   dsM = ds.map(nM);
d2   = [dsN(Vn(L.s, :), pos, repmat(cp, 1, N)), dsM(Xm(L.s, :), pM, repmat(cp, 1, nM))].';
cB   = (d2 - tube^2)/(2*tube);

%% 틸트 코리도어 · 틸트 / 속력 기울기
[cF, W] = tiltRows(P, Vn, Vm, vN, vM, fwd);

c = [Jn(:); cH(:); cT(:); En(:); Em(:); cC; cB; cF];
W.count = struct('name', {{'전진비', '받음각', '끝 조건', '점별 노드', '점별 가운데', '이륙 상승률', '위치 통로', '틸트'}}, ...
                 'n', [numel(Jn), numel(cH), numel(cT), numel(En), numel(Em), numel(cC), numel(cB), numel(cF)]);
W.Vn = Vn;   W.Xm = Xm;   W.vN = vN;   W.vM = vM;   W.d2 = d2;
end

%% ------------------------------------------------------------------------
function F = pointFun(P, o)
%POINTFUN  POINTCONSTRAINT : v = 노드 블록 15 칸, hA = 그 점의 고도 (착륙 하강률 줄)
p = P.p;   cst = P.cst;   L = P.L;   si = cst.sInflow;
v = casadi.SX.sym('v', L.nv);   hA = casadi.SX.sym('h');
[plant, nm] = plantCasadi(p, o);
[xd, ax] = plant(v(1:6), v([8 9 7 10]));
a = struct();   for i = 1:numel(nm), a.(nm{i}) = ax(i); end
tau = p.lag.tau;
f = [xd(1:4); v(6); v(L.as); 0; (v(11) - v(8))/tau; (v(12) - v(9))/tau; 0];   % 틸트 · 엘리베이터 = 명령에 고정
hDot = xd(5);

sRear = v(9)^4/(v(9)^4 + cst.nGate^4);
rJ = [ (sqrt(a.vAxFront^2 + cst.vAxEps^2) - cst.JD*v(8))/si
       (sqrt(a.vAxRear^2  + cst.vAxEps^2) - cst.JD*v(9))/si - cst.relax*(1 - sRear) ];

g = casadi.SX(0, 1);
if cst.sinkOn                                   % 착륙 하강률 (SINKALLOWG)
    sp = cst.sink;   hg = hA - sp.hGround;   vCap = sp.v(1);
    for j = 1:numel(sp.h) - 1
        dv = sp.v(j+1) - sp.v(j);
        if dv ~= 0, vCap = vCap + dv*sm((hg - sp.h(j))/(sp.h(j+1) - sp.h(j))); end
    end
    gS = 1 - sm((a.V - sp.Vgate(1))/(sp.Vgate(2) - sp.Vgate(1)));
    g  = [g; gS*(-hDot - sp.factor*vCap)/si - cst.sinkRelax*(1 - gS)];
end
g = [ g
      vrsRow(a.Tf/cst.vrsCnt(1), a.vAxFront, a.vInFront, p, cst)
      vrsRow(a.Tr/cst.vrsCnt(2), a.vAxRear,  a.vInRear,  p, cst) ];

if isfield(cst, 'speedRate') && ~isempty(cst.speedRate)      % 가속 띠
    sr  = cst.speedRate;
    has = @(n) isfield(sr, n) && ~isempty(sr.(n));
    if isfield(sr, 'speed') && strcmpi(sr.speed, 'horizontal')
        ct = cos(v(4));   st = sin(v(4));
        Va = v(1)*ct + v(2)*st;
        Vd = f(1)*ct + f(2)*st + (-v(1)*st + v(2)*ct)*v(3);
    else
        Va = a.V;
        Vd = (v(1)*f(1) + v(2)*f(2))/sqrt(Va^2 + cst.vAxEps^2);
    end
    on = sm((Va - sr.Vlo)/(sr.Vhi - sr.Vlo));   b1 = on;
    if has('Voff'), b1 = on*(1 - sm((Va - sr.Vtop)/(sr.Voff - sr.Vtop))); end
    g = [g; b1*(Vd - sr.aMax)/sr.aScale - (1 - b1)];
    if has('aMin')
        b2 = b1;
        if has('VoffMin'), b2 = on*(1 - sm((Va - sr.VtopMin)/(sr.VoffMin - sr.VtopMin))); end
        g = [g; b2*(sr.aMin - Vd)/sr.aScale - (1 - b2)];
    end
    if has('aHi')
        b3 = sm((Va - sr.VonHi)/(sr.VfullHi - sr.VonHi));   aN = Vd;
        if isfield(sr, 'hiDescent') && sr.hiDescent, aN = Vd + p.aero.g*hDot/fmax(Va, 1); end
        g = [g; b3*(sr.aHi - aN)/sr.aScale - (1 - b3)];
    end
end
if isfield(cst, 'riseMax') && ~isempty(cst.riseMax), g = [g; (hDot - cst.riseMax)/si]; end
F = casadi.Function('point', {v, hA}, {f, rJ, g});
end

function r = vrsRow(T1, vAx, vIn, p, cst)
%VRSROW  로터 하나의 와류 고리 줄
vh = sqrt(fmax(T1, 1e-6*cst.vrsShare)/(2*p.aero.rho*cst.vrsArea));
eR = sqrt(vIn^2 + cst.vAxEps^2)/vh;
gT = sm((T1/cst.vrsShare - cst.vrsThrustLo*cst.vrsThrust)/((1 - cst.vrsThrustLo)*cst.vrsThrust));
gE = 1 - sm((eR - cst.vrsEdge - cst.vrsEdgeOff)/cst.vrsEdgeWidth);
gg = gT*gE;
r  = gg*(-vAx - cst.vrsDescent*vh)/cst.sInflow - cst.vrsRelax*(1 - gg);
end

function F = hullFun(p, cst, e)
%HULLFUN  PATHROWSG 의 'hull' : 조절점 4 개의 받음각 원뿔 (12 줄)
a0 = casadi.SX.sym('a0', 2);   f0 = casadi.SX.sym('f0', 2);
a1 = casadi.SX.sym('a1', 2);   f1 = casadi.SX.sym('f1', 2);   h = casadi.SX.sym('h');
B = [a0, a0 + h/3*f0, a1 - h/3*f1, a1];
u = B(1,:).';   w = B(2,:).';
Vk = sqrt(u.^2 + w.^2 + e^2);
[aP, aN] = alphaAllowCasadi(fmax(fmax(Vk(1), Vk(2)), fmax(Vk(3), Vk(4))), p);
gP = 0;   gN = 0;
if cst.coneAngleSlack
    gt = @(a) sm((a - cst.coneGate(1))/(cst.coneGate(2) - cst.coneGate(1)));
    gP = gt(aP);   gN = gt(aN);
end
aP = fmin(aP, pi/2);   aN = fmin(aN, pi/2);
r = [ ( w*cos(aP) - u*sin(aP))/cst.sInflow - cst.coneEps*gP
      (-w*cos(aN) - u*sin(aN))/cst.sInflow - cst.coneEps*gN
      -u/cst.sInflow - cst.coneEps ];
F = casadi.Function('hull', {a0, f0, a1, f1, h}, {r});
end

function F = terminalFun(prob, fwd)
%TERMINALFUN  끝 조건 한 노드 (16 줄). 천이 = 순항 속력 띠, 역천이 = 뒤 로터 정지 + 접지 하강률
x = casadi.SX.sym('x', 10);   f = casadi.SX.sym('f', 10);   t = prob.term;
st = sin(x(4));   ct = cos(x(4));
hD = x(1)*st - x(2)*ct;   xD = x(1)*ct + x(2)*st;
hdd = f(1)*st - f(2)*ct + x(3)*xD;
xdd = f(1)*ct + f(2)*st - x(3)*hD;
hT = 0;   if ~fwd && ~isempty(prob.touchdown), hT = -prob.touchdown; end
r = [ band(hdd, t.acc);   band(xdd, t.acc);   band(f(3), t.qdot);   band(hD - hT, t.hdot)
      band(f(8), t.rest_n);   band(f(10), t.rest_e);   band(x(3), t.q) ];
if fwd
    V2 = x(1)^2 + x(2)^2;
    r  = [r; (V2 - (prob.Vend + t.V)^2)/prob.Vend^2; ((prob.Vend - t.V)^2 - V2)/prob.Vend^2];
else
    r  = [r; band(f(9), t.rest_n)];
end
F = casadi.Function('terminal', {x, f}, {r});
end

function F = distFun(cst)
%DISTFUN  점과 지도 곡선 P(s) 의 거리 제곱. 곡선 = 매듭 구간마다 다항식 (BSPLINE_PATH 의 테일러 계수)
s = casadi.SX.sym('s');   x = casadi.SX.sym('x', 2);
kn = cst.knots(:).';   q = cst.splineP;   nCp = numel(kn) - q - 1;
cp = casadi.SX.sym('cp', 2*nCp);
br = unique(kn);   s0 = br(1:end-1);   in = br(2:end-1);
t  = s - pw_const(s, in, s0);
B  = casadi.SX.zeros(1, nCp);
for d = q:-1:0
    Cd = full(bspline_path(kn, q, s0, d))/factorial(d);          % 구간 x 제어점
    row = casadi.SX.zeros(1, nCp);
    for j = 1:nCp
        if any(Cd(:,j)), row(j) = pw_const(s, in, Cd(:,j)); end
    end
    B = B*t + row;
end
e = x - [B*cp(1:nCp); B*cp(nCp + (1:nCp))];
F = casadi.Function('dist', {s, x, cp}, {e(1)^2 + e(2)^2});
end

function [c, W] = tiltRows(P, Vn, Vm, vN, vM, fwd)
%TILTROWS  TILTFREECONSTRAINT : 코리도어 위 · 아래 경계 (노드, 가운데 점), 이웃 노드 쌍의 기울기
T = P.tiltTab;   L = P.L;   prob = P.prob;   iTilt = 13;
sg = 1 - 2*fwd;
k  = T.nodes(:);   isT = false(L.N, 1);   isT(k) = true;
km = find(isT(1:end-1) & isT(2:end));
U  = tableFun(T.Vs, T.Uf);   Lw = tableFun(T.Vs, T.Lf);
useL = max(T.Lf) > 1e-12;
tk = Vn(iTilt, k);    v = vN(1, k);    uk = U.map(numel(k));    lk = Lw.map(numel(k));
tm = Vm(iTilt, km);   w = vM(1, km);   um = U.map(numel(km));   lm = Lw.map(numel(km));
none = casadi.MX(0, 1);
cU = (tk - uk(v)).';   cUm = (tm - um(w)).';   cL = none;   cLm = none;
if useL, cL = (lk(v) - tk).';   cLm = (lm(w) - tm).'; end
pr = [km, km + 1];
if ~isfield(prob, 'tiltFreeEdge') || isempty(prob.tiltFreeEdge) || prob.tiltFreeEdge
    a = k(k > 1 & ~isT(max(k - 1, 1)));   e = k(k < L.N & ~isT(min(k + 1, L.N)));
    pr = [pr; a - 1, a; e, e + 1];
end
dT = Vn(iTilt, pr(:,1)) - Vn(iTilt, pr(:,2));   dV = vN(1, pr(:,1)) - vN(1, pr(:,2));
cS = (sg*(dT - prob.tiltTabSlopeMax*dV)).' - prob.tiltTabMidTol;
c  = [cU; cL; cUm; cLm; cS];
W  = struct('slopeDT', dT, 'slopeDV', dV, 'slopeSg', sg);
end

function F = tableFun(x, y)
%TABLEFUN  꺾은선 표. 범위 밖 = 끝 값
x = x(:);   y = y(:);   v = casadi.SX.sym('v');
m = [0; diff(y)./diff(x); 0];   b = [y(1); y(1:end-1); y(end)] - m.*[0; x];
F = casadi.Function('table', {v}, {pw_const(v, x, b) + pw_const(v, x, m)*v});
end

function F = groundVel()
%GROUNDVEL  [u; w; theta] -> 지면 속도 [전방; 고도]
x = casadi.SX.sym('x', 3);   c = cos(x(3));   s = sin(x(3));
F = casadi.Function('ground', {x}, {[x(1)*c + x(2)*s; x(1)*s - x(2)*c]});
end

function y = sm(x)
%SM  0 -> 1 로 매끄럽게 켜지는 문턱
t = fmin(fmax(x, 0), 1);   y = t^2*(3 - 2*t);
end

function r = band(v, tol), r = [v/tol - 1; -v/tol - 1]; end

%% ------------------------------------------------------------------------
function checkSupported(P)
p = P.p;   L = P.L;   b = P.prob;   cst = P.cst;
on = @(s, f) isfield(s, f) && ~isempty(s.(f)) && any(s.(f)(:) ~= 0);
bad = {};
if L.nL > 0,                              bad{end+1} = '한계 여유 변수'; end
if L.tubeW > 0,                           bad{end+1} = '통로 폭 변수'; end
if L.nPos == 0,                           bad{end+1} = '위치 통로 없는 문제'; end
if cst.washOn,                            bad{end+1} = '후류 받음각 줄'; end
if on(cst, 'aRateOn'),                    bad{end+1} = '받음각 변화율 줄'; end
if ~strcmpi(P.tiltTab.mode, 'free'),      bad{end+1} = '틸트 표 방식'; end
if isfield(P, 'curv') && ~isempty(P.curv), bad{end+1} = '곡률 반경 하한'; end
if on(b, 'speedMono') || on(b, 'speedJerkMax'), bad{end+1} = '속력 단조 · 저크 줄'; end
if ~(isfield(p.lag, 'tauTilt') && isequal(p.lag.tauTilt, 0) && elevLockedG(p) && strcmp(p.opt.tiltLimiter, 'bypass'))
    bad{end+1} = '틸트 · 엘리베이터 지연';
end
if ~p.opt.thrustUsesLaggedRotor,          bad{end+1} = '지연 없는 로터'; end
if ~isempty(bad)
    error('rowsCasadi:setting', 'CasADi 로 아직 안 옮긴 설정 : %s', strjoin(bad, ', '));
end
end
