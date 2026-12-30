function [J, names, parts] = objectiveCasadi(V, P, W)
%OBJECTIVECASADI  목적함수 (PLANOBJECTIVEG, prob.objRef 방식) 의 CasADi 판. 천이 · 역천이 공용.
%   [J, names, parts] = OBJECTIVECASADI(V, P, W)
%     V      casadi.MX, P.L.nTot x 1, 물리 단위
%     W      ROWSCASADI 의 세 번째 출력 (지면 속도, 통로 거리, 틸트 기울기 쌍)
%     J      목적값 (prob.objScale 곱한 값, PLANOBJECTIVEG 와 같음)
%     names  parts 의 이름 (PLANOBJECTIVEG 의 parts 와 같은 이름), parts = 항마다 원값 (casadi.MX)
%   안 옮긴 설정이 켜져 있으면 오류로 멈춤 (CHECKSUPPORTED).
%
%   See also PLANOBJECTIVEG, ROWSCASADI, LIMITBANDG.
checkSupported(P);
P = timeGridG(V, P);
L = P.L;   p = P.p;   prob = P.prob;   r = prob.objRef;
N = L.N;   nM = L.nMid;   iA = 1:N-1;   iB = 2:N;
h = reshape(P.dtk(1:nM), 1, nM);
Vn = W.Vn;   Xm = W.Xm;
cs = [p.rotor.nMax; p.rotor.nMax; pi/2; prob.elevMax];
wt = @(name, d) weight(prob, name, d);

%% 명령 변화율 S, 명령 꺾임 K
C  = Vn(11:14, :) ./ repmat(cs, 1, N);
dC = C(:, iB) - C(:, iA);
S  = ssq(dC ./ repmat(sqrt(h), 4, 1));
sl = dC ./ repmat(h, 4, 1);
K  = ssq((sl(:, 2:end) - sl(:, 1:end-1)) .* repmat(sqrt(2./(h(1:end-1) + h(2:end))), 4, 1));

%% 피치 각속도 · 각가속도 제곱 적분
q  = Vn(3, :);   qm = Xm(3, :);
Qq = dot(col(h/6), q(iA).^2 + 4*qm.^2 + q(iB).^2);
Qd = dot(col(2./h), (qm - q(iA)).^2 + (q(iB) - qm).^2);

J = wt('wSmooth', 1/3) * (S/r.S0 + K/r.K0 + ...
    0.5*wt('wPitchSmooth', 1)*(Qq/r.Qq0 + wt('wPitchAcc', 1)*Qd/r.Qqd0));

%% 에너지, 천이 시간
E = casadi.MX(0);   Tt = casadi.MX(prob.T);
if L.T > 0, Tt = V(L.T); end
if wt('wE', 0) > 0
    f  = powerFun(p, P.en.eps);   fN = f.map(N);
    E  = dot(col(([h, 0] + [0, h])/2), fN(Vn([1 2 3 7 8 9], :))) ...
         + P.en.Pcruise*(P.en.Xref - V(P.en.iXend))/P.en.Vcruise;
    J  = J + prob.wE/r.E0*E;
end
if wt('wT', 0) > 0, J = J + prob.wT/r.T0*Tt; end

%% 한계 근접 벌점
B = casadi.MX(0);
if wt('wBand', 0) > 0, B = bandCost(V, P, Vn, Xm, h);   J = J + prob.wBand*B; end

%% 경로 곡률
Cv = casadi.MX(0);
if wt('wGeo', 0) > 0
    f  = curvFun(prob.Vfade);   fM = f.map(2*nM);
    a  = [Vn([1 2 4], iA), Xm([1 2 4], :)];   b = [Xm([1 2 4], :), Vn([1 2 4], iB)];
    Cv = sum(fM(a, b, [h, h]/2));
    J  = J + prob.wGeo/ref(r, 'G0')*Cv;
end

%% 위치와 곡선의 거리, 상하 가속도, 틸트 저크, 틸트 / 속력 기울기 근접
D = casadi.MX(0);   Z = D;   TJ = D;   SB = D;
if wt('wDev', 0) > 0
    wN = [h, 0]/6 + [0, h]/6;
    D  = dot(col([wN, 4*h/6].'), W.d2) / (sum(h)*prob.curveTube^2);
    J  = J + prob.wDev*D;
end
if wt('wVz', 0) > 0
    hd = W.vN(2, :);   hm = W.vM(2, :);
    Z  = dot(col(2./h), (hm - hd(iA)).^2 + (hd(iB) - hm).^2);
    J  = J + prob.wVz/ref(r, 'Z0')*Z;
end
if wt('wTiltJerk', 0) > 0
    d1 = (Vn(13, 2:N) - Vn(13, 1:N-1))./h;               % 3 차 나눗셈 차분 (TILTJERKCOSTG 와 같음)
    h2 = h(1:nM-1) + h(2:nM);   h3 = h2(1:nM-2) + h(3:nM);
    d2 = (d1(2:nM) - d1(1:nM-1))./h2;
    j3 = 6*(d2(2:nM-1) - d2(1:nM-2))./h3;
    TJ = dot(col(h3/3), j3.^2);
    J  = J + prob.wTiltJerk/ref(r, 'TJ0')*TJ;
end
if wt('wSlopeBand', 0) > 0
    ex = W.slopeSg*(W.slopeDT - wt('bandStart', 0.9)*prob.tiltTabSlopeMax*W.slopeDV);
    SB = ssq(fmax(ex, 0))/deg2rad(1)^2;
    J  = J + prob.wSlopeBand*SB;
end
J = wt('objScale', 1)*J;

names = {'S', 'K', 'Qq', 'Qqd', 'B', 'C', 'Dev', 'Z', 'TJ', 'SB', 'E', 'T'};
parts = [S; K; Qq; Qd; B; Cv; D; Z; TJ; SB; E; Tt];
end

%% ------------------------------------------------------------------------
function B = bandCost(V, P, Vn, Xm, h)
%BANDCOST  LIMITBANDG : 사용률이 bandStart 를 넘는 만큼 제곱, 시간 적분
p = P.p;   prob = P.prob;   L = P.L;   N = L.N;   nM = L.nMid;
r0 = prob.bandStart;   rR = weight(prob, 'bandStartRotor', r0);
wT = col(([h, 0] + [0, h])/2);                    % 노드만 : 사다리꼴
wP = col([([h, 0] + [0, h])/6, 4*h/6]);           % 노드 + 가운데 점 : 심프슨
hz = @(use, rs) (fmax(use - rs, 0)/(1 - rs)).^2;
isOn = @(f) ~(isfield(prob, f) && ~prob.(f));

[pUp, pDn] = pitchLimG(p);
th = [Vn(4, :), Xm(4, :)];
B  = dot(wP, hz(th/pUp, r0) + hz(-th/pDn, r0));

nRef = p.rotor.nMax;
if isfield(prob, 'bandRotorRef') && strcmpi(prob.bandRotorRef, 'plan'), nRef = prob.nMax; end
for i = [8 9 11 12], B = B + dot(wT, hz(Vn(i, :)/nRef, rR)); end
if isOn('bandElev')
    for i = [10 14], B = B + dot(wT, hz(Vn(i, :)/prob.elevMax, r0) + hz(-Vn(i, :)/prob.elevMax, r0)); end
end

f = alphaBandFun(p, r0);   fM = f.map(N + nM);
B = B + dot(wP, fM([Vn(1:2, :), Xm(1:2, :)]));

if isfield(P, 'bandRate') && ~isempty(P.bandRate) && ~isempty(P.bandRate.b) && isOn('bandRotorRate')
    R = P.bandRate;
    use = casadi.DM(sparse(R.A)./R.b(:))*V;
    B = B + dot(casadi.DM(R.w(:)), hz(use, r0));
end
if isfield(P.cst, 'JD') && isOn('bandJ')
    f = frontJFun(p, P.cst);   fN = f.map(N);
    B = B + dot(wT, hz(fN(Vn([1 2 3 7 8], :)), r0));
end
end

function F = alphaBandFun(p, r0)
%ALPHABANDFUN  받음각 벌점. 문턱 속력 아래는 0 이라 1 m/s 밑은 상수로 바꿔 atan2(0,0) 미분을 피함
x  = casadi.SX.sym('x', 2);
V2 = x(1)^2 + x(2)^2;   slow = V2 < 1;
Vs = sqrt(if_else(slow, 1, V2));
al = atan2(x(2), if_else(slow, 1, x(1)));
[aP, aN, on] = alphaAllowCasadi(Vs, p);
hP = fmax(al/aP - r0, 0)/(1 - r0);   hN = fmax(-al/aN - r0, 0)/(1 - r0);
F  = casadi.Function('alphaBand', {x}, {on*(hP^2 + hN^2)});
end

function F = frontJFun(p, cst)
%FRONTJFUN  [ub; wb; q; 틸트; 앞 회전수] -> 앞 로터 전진비 사용률
x = casadi.SX.sym('x', 5);
if isfield(p.geom, 'hubF'), lx = p.geom.hubF(1);   lz = p.geom.hubF(2);
else,                       lx = p.geom.lx;        lz = p.geom.lz;
end
vA = (x(1) + x(3)*lz)*sin(x(4)) - (x(2) - x(3)*lx)*cos(x(4));
on = x(5) > cst.nGate;
F  = casadi.Function('frontJ', {x}, {on*sqrt(vA^2 + cst.vAxEps^2)/(cst.JD*if_else(on, x(5), 1))});
end

function F = curvFun(Vfade)
%CURVFUN  CURVATURE_COST 의 한 조각 : 점 a, b = [u; w; theta], 시간 dt
a = casadi.SX.sym('a', 3);   b = casadi.SX.sym('b', 3);   dt = casadi.SX.sym('dt');
[ga, Va, fa] = pathDir(a, Vfade);   [gb, Vb, fb] = pathDir(b, Vfade);
d = gb - ga;   d = d - 2*pi*floor((d + pi)/(2*pi));
F = casadi.Function('curv', {a, b, dt}, {fa*fb*d^2/(0.5*(Va + Vb)*dt + 1e-9)});
end

function [g, V, f] = pathDir(x, Vfade)
V2 = x(1)^2 + x(2)^2;   rest = V2 < 1e-18;             % 정지 : 방향 없음, 무게 f = 0
V  = sqrt(if_else(rest, 1e-18, V2));
g  = x(3) - atan2(x(2), if_else(rest, 1, x(1)));
f  = V2/(V2 + Vfade^2);
end

function F = powerFun(p, ep)
%POWERFUN  [u; w; q; 틸트; 앞; 뒤 회전수] -> 축 동력 [W] (ROTORPOWERG, 음의 동력은 매끄럽게 0)
%   토크 = kQ(1) n^2 + kQ(2) n v + kQ(3) v|v|,  계수는 ROTORTHRUSTG 에서 읽음
n = 100;   v = 10;
[~, a] = rotorThrustG(n, 0, p);   [~, b] = rotorThrustG(0, v, p);   [~, ab] = rotorThrustG(n, v, p);
kQ = [a/n^2, (ab - a - b)/(n*v), b/v^2];
Q  = @(n, v) kQ(1)*n^2 + kQ(2)*n*v + kQ(3)*v*abs(v);
x  = casadi.SX.sym('x', 6);   hF = p.geom.hubF;   hR = p.geom.hubR;
vF = (x(1) + x(3)*hF(2))*sin(x(4)) - (x(2) - x(3)*hF(1))*cos(x(4));
vR = -(x(2) - x(3)*hR(1));
PF = p.rotor.nFront*2*pi*x(5)*Q(x(5), vF);
PR = p.rotor.nRear *2*pi*x(6)*Q(x(6), vR);
F  = casadi.Function('power', {x}, {0.5*(PF + sqrt(PF^2 + ep^2)) + 0.5*(PR + sqrt(PR^2 + ep^2))});
end

function w = col(w)
%COL  숫자 무게만 casadi.DM 으로
if isnumeric(w), w = casadi.DM(w); end
end

function s = ssq(x), s = dot(x, x); end

function w = weight(prob, name, d)
w = d;
if isfield(prob, name) && ~isempty(prob.(name)), w = prob.(name); end
end

function v = ref(r, name)
v = 1;
if isfield(r, name) && ~isempty(r.(name)), v = r.(name); end
end

%% ------------------------------------------------------------------------
function checkSupported(P)
b = P.prob;   bad = {};
on = @(f) isfield(b, f) && ~isempty(b.(f)) && any(b.(f)(:) ~= 0);
if ~(isfield(b, 'objRef') && isstruct(b.objRef) && ~isempty(b.objRef)), bad{end+1} = '옛 목적함수 (objRef 없음)'; end
if on('wSpdAcc') || on('wSpdJerk') || on('wDecel'),      bad{end+1} = '대기속력 모양 벌점'; end
if on('bandCorridor'),                                   bad{end+1} = '코리도어 벌점'; end
if on('wQ') || on('wQd'),                                bad{end+1} = 'wQ · wQd'; end
if ~isempty(P.L.marginCols),                             bad{end+1} = '한계 여유 최대화'; end
if P.L.tubeW > 0,                                        bad{end+1} = '통로 폭 변수'; end
if ~isempty(bad)
    error('objectiveCasadi:setting', 'CasADi 로 아직 안 옮긴 설정 : %s', strjoin(bad, ', '));
end
end
