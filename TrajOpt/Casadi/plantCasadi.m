function [F, names] = plantCasadi(p, o)
%PLANTCASADI  VTOLPLANT3DOFG 를 CasADi 식으로 옮긴 것 (자동 미분용).
%   [F, names] = PLANTCASADI(p, o)
%     p      기체 구조체 (해 파일의 info.p)
%     F      casadi.Function  [xdot, aux] = F(x, u)
%              x = [ub wb q theta h xe],  u = [nFront nRear tilt elevator]  (VTOLPLANT3DOFG 와 같음)
%     names  aux 의 줄 이름
%     o      선택 설정
%       .table    'pchip' (기본)  원본과 같은 표 곡선. 2 차 미분은 표 점에서 끊김
%                 'spline'        같은 점을 지나는 3 차 스플라인. 2 차 미분까지 이어짐, 점 사이 값이 조금 다름
%       .epsV     [m/s] 속력 0 에서 미분이 되게 하는 작은 값 (기본 1e-3)
%       .epsWash  [-]   후류 관 가장자리를 둥글리는 작은 값 (기본 1e-6)
%   옮긴 범위 : 2 차식 로터 + 전범위 공력표 + 앞 로터 후류. 다른 설정이면 오류로 멈춤.
%   로터 회전수를 0 ~ 최대로 자르는 줄은 없음 : 그 범위는 최적화 변수의 상하한이 지킴.
%
%   See also VTOLPLANT3DOFG, ROTORWASHG, AEROLONG, ROTORTHRUSTG.

if nargin < 2, o = struct(); end
d = struct('table', 'pchip', 'epsV', 1e-3, 'epsWash', 1e-6);
f = fieldnames(d);
for k = 1:numel(f), if ~isfield(o, f{k}), o.(f{k}) = d.(f{k}); end, end
checkSupported(p);
import casadi.*

x = SX.sym('x', 6);   u = SX.sym('u', 4);
ub = x(1);   wb = x(2);   q = x(3);   th = x(4);
nF = u(1);   nR = u(2);   dl = u(3);  de = u(4);
sd = sin(dl);   cd = cos(dl);
S  = p.geom.S;   m = p.geom.mass;   rho = p.aero.rho;
xF = p.geom.hubF(1);   zF = p.geom.hubF(2);
xR = p.geom.hubR(1);   zR = p.geom.hubR(2);
tab = aeroTable(p.aero.lonTab, o.table);

%% 날개 전체 (자유류)
[FxW, FzW, MyA, V, alpha] = wingAero(ub, wb, q, de, S, p, tab, o.epsV);
MyA = MyA + p.aero.rRef(2)*FxW - p.aero.rRef(1)*FzW;
Fxa = FxW - p.aero.dragCoeffMov*V*ub;
Fza = FzW - p.aero.dragCoeffMov*V*wb;

%% 로터
uF = ub + q*zF;   wF = wb - q*xF;              % 앞 허브 속도
uR = ub + q*zR;   wR = wb - q*xR;              % 뒤 허브 속도
vAxF = uF*sd - wF*cd;   vInF = uF*cd + wF*sd;  % 축 방향, 원판 면 방향
vAxR = -wR;             vInR = uR;
kT  = thrustCoef(p);
thr = @(n, v) kT(1)*n^2 + kT(2)*n*v + kT(3)*v*abs(v);
hf  = @(n, v) p.rotor.kInPlane*n*v + 0.5*rho*p.rotor.fInPlane*v*abs(v);
T1  = thr(nF, vAxF);                           % 앞 로터 1 개 추력
Tf  = p.rotor.nFront*T1;             Tr = p.rotor.nRear*thr(nR, vAxR);
Hf  = p.rotor.nFront*hf(nF, vInF);   Hr = p.rotor.nRear*hf(nR, vInR);
Fxr =  Tf*sd - Hf*cd - Hr;
Fzr = -Tf*cd - Tr - Hf*sd;
Myr =  xF*Tf*cd + xR*Tr + zF*Tf*sd - (zF*Hf*cd + zR*Hr) + xF*Hf*sd;

%% 앞 로터 후류가 날개에 주는 힘 (후류 맞는 부분 - 같은 넓이의 자유류)
[uS, wS, Ss, rAC] = wash(ub, wb, uF, wF, sd, cd, vAxF, T1, p, o.epsWash);
[FxS, FzS, ~, VS, alphaS] = wingAero(uS, wS, q, de, Ss, p, tab, o.epsV);
dFx = FxS - Ss/S*FxW;
dFz = FzS - Ss/S*FzW;
dMy = rAC(2)*dFx - rAC(1)*dFz;

%% 운동방정식
g = p.aero.g;
xdot = [ (Fxa + dFx + Fxr)/m - g*sin(th) - q*wb
         (Fza + dFz + Fzr)/m + g*cos(th) + q*ub
         (MyA + dMy + Myr)/p.geom.Iyy
         q
         ub*sin(th) - wb*cos(th)
         ub*cos(th) + wb*sin(th) ];
names = {'V','alpha','Tf','Tr','vAxFront','vAxRear','vInFront','vInRear','Ss','VS','alphaS','Fx_wash','Fz_wash'};
aux   = [V; alpha; Tf; Tr; vAxF; vAxR; vInF; vInR; Ss; VS; alphaS; dFx; dFz];
F = Function('plant', {x, u}, {xdot, aux}, {'x', 'u'}, {'xdot', 'aux'});
end

%% ------------------------------------------------------------------------
function [Fx, Fz, My, V, alpha] = wingAero(u, w, q, de, Sref, p, tab, e)
%WINGAERO  날개 힘. L sin(a) - D cos(a) 를 V sin(a) = w, V cos(a) = u 로 정리한 꼴.
V2    = u^2 + w^2;
V     = sqrt(V2 + e^2);
alpha = atan2(w, u + e^3/(V2 + e^2));          % 더한 값 = 속력 0 에서 e, 속력이 커지면 0
qhat  = q*p.geom.c / (2*fmax(V, p.aero.Vfloor));
CL = tabEval(tab.CL, tab.brk, alpha) + p.aero.CLDe*de + p.aero.CLq*qhat;
CD = tabEval(tab.CD, tab.brk, alpha);
if p.aero.CdDe ~= 0, CD = CD + p.aero.CdDe*abs(de); end
Cm = tabEval(tab.Cm, tab.brk, alpha) + p.aero.CmDe*de + p.aero.Cmq*qhat;
k  = 0.5*p.aero.rho*Sref;
Fx =  k*V*(CL*w - CD*u);
Fz = -k*V*(CL*u + CD*w);
My =  k*V^2*p.geom.c*Cm;
end

function [uS, wS, Ss, rAC] = wash(ub, wb, uH, wH, sd, cd, vAx, T1, p, e)
%WASH  ROTORWASHG 의 1 ~ 6 단계.
TINY = 1e-12;                                  % 제곱근 안이 0 이 되지 않게 [(m/s)^2]
R   = p.rotor.D/2;   hub = p.geom.hubF(1:2);
c   = p.wash.chord;  LE  = p.wash.wingLE(:);
rAC = [LE(1) - c/4; LE(2)];
vi  = -vAx/2 + sqrt(vAx^2/4 + fmax(T1, 0)/(2*p.aero.rho*pi*R^2) + TINY);   % 유도 속도
ax  = -uH - vi*sd;   az = -wH + vi*cd;         % 후류 방향
nrm = sqrt(ax^2 + az^2 + TINY);
ax  = ax/nrm;        az = az/nrm;
s   = (rAC(1) - hub(1))*ax + (rAC(2) - hub(2))*az;
kw0 = 1 + s/sqrt(s^2 + R^2);
Rt  = R*sqrt((vAx + vi + 1e-9) / fmax(vAx + kw0*vi + 1e-9, 1e-9));         % 후류 관 반지름
Rt  = fmin(Rt, 2*R);
% 후류 맞는 넓이 = 시위 방향 적분 / az.  az -> 0 이면 0/0 이라 그 근처는 3 점 구적
tAt = @(xw) (xw - hub(1))*az - (LE(2) - hub(2))*ax;
big = abs(az) > 1e-3;
azS = if_else(big, az, 1);
A1  = (cutF(tAt(LE(1)), Rt, e) - cutF(tAt(LE(1) - c), Rt, e)) / azS;
gp  = sqrt(3/5)/2*[-1 0 1];   gw = [5 8 5]/18;
A2  = 0;
for i = 1:3
    A2 = A2 + gw(i)*c*2*Rt*sqrt(posPart(1 - (tAt(LE(1) - c/2 + gp(i)*c)/Rt)^2, e));
end
area = if_else(big, A1, A2);
Ss  = fmin(p.rotor.nFront*area*p.wash.SsScale, p.geom.S);
dV  = p.wash.kwScale*kw0*vi;
uS  = ub + dV*sd;
wS  = wb - dV*cd;
end

function F = cutF(t, Rt, e)
%CUTF  폭 2 sqrt(Rt^2 - t^2) 의 적분. 관 밖 (|t| > Rt) 은 일정.
r = t/Rt;
c = sqrt(posPart(1 - r^2, e));
F = Rt^2*(r*c + atan2(r, c));
end

function y = posPart(v, e)
%POSPART  max(v, 0) 을 둥글린 것 = (v + sqrt(v^2 + e^2))/2, 항상 > 0.
%   v 가 큰 음수일 때 뺄셈으로 0 이 되지 않게 정리한 꼴
y = fmax(v, 0) + e^2/(2*(sqrt(v^2 + e^2) + abs(v)));
end

%% ------------------------------------------------------------------------
function kT = thrustCoef(p)
%THRUSTCOEF  로터 1 개 추력 = kT(1) n^2 + kT(2) n v + kT(3) v|v|.  계수는 ROTORTHRUSTG 에서 읽음
n = 100;   v = 10;
a = rotorThrustG(n, 0, p);   b = rotorThrustG(0, v, p);   ab = rotorThrustG(n, v, p);
kT = [a/n^2, (ab - a - b)/(n*v), b/v^2];
end

function tab = aeroTable(T, kind)
%AEROTABLE  공력표를 구간별 3 차식 계수로
tab = struct('brk', T.brk(:), 'CL', T.cCL, 'CD', T.cCD, 'Cm', T.cCm);
switch kind
    case 'pchip'
    case 'spline'
        for f = {'CL', 'CD', 'Cm'}
            pp = mkpp(T.brk, tab.(f{1}));
            tab.(f{1}) = spline(T.brk, ppval(pp, T.brk)).coefs;
        end
    otherwise
        error('plantCasadi:table', 'table = ''pchip'' | ''spline''.');
end
end

function y = tabEval(C, brk, a)
%TABEVAL  구간별 3 차식. 계수를 받음각의 계단 함수로 골라 원본과 같은 식을 계산
in = brk(2:end-1);
t  = a - pw_const(a, in, brk(1:end-1));
y  = pw_const(a, in, C(:,1));
for j = 2:4, y = y*t + pw_const(a, in, C(:,j)); end
end

function checkSupported(p)
ok = strcmp(p.rotor.model, 'quadratic') && p.rotor.allowStop && isfield(p.aero, 'lonTab') ...
     && p.opt.washOn && p.opt.elevatorOn && isfield(p.aero, 'rRef') && isfield(p.geom, 'hubF') ...
     && isfield(p.wash, 'chord') && isfield(p.wash, 'wingLE');
if ~ok
    error('plantCasadi:setting', '2 차식 로터 + 전범위 공력표 + 후류 설정만 옮겨져 있음.');
end
end
