function P = back_transition_problem(p, prob)
%BACK_TRANSITION_PROBLEM  역천이 (순항 -> 호버 · 착륙) 문제.  P = BACK_TRANSITION_PROBLEM(p, prob)
%   흐름 · 설정 = PLAN_PROBLEM (천이 · 역천이 공통).  이 파일 = 역천이 전용 부품 :
%     BACKPHASEGUESS  첫 출발값 (감속 · 착륙 단계 경로, 명령은 노드마다 풂)
%     MAPGUESSBACK    출발값 -> 지도 곡선 (천이 + 착륙 수직) 맞춤
%     TERMINALROWS    끝 조건 줄 (호버 도달 · 정착, 접지)
%     REPLAYCHECK     재생 판정 (CHECKBACKTRAJECTORYG)
if nargin < 2, prob = []; end
ra = isstruct(prob) && isfield(prob, 'pathShape') && strcmpi(prob.pathShape, 'rightAngle');   % 직각 경로 (PLAN_PROBLEM)
parts = struct('name', 'back_transition_problem', 'dir', 'back', ...
               'guess', @backPhaseGuess, 'mapGuess', @(varargin) mapGuessBack(varargin{:}, ra), ...
               'terminalRows', @terminalRows, 'replay', @replayCheck);
P = plan_problem(p, prob, parts);
end

%% ------------------------------------------------------------------------
function [c, GC] = terminalRows(E, P, wantJac)
%TERMINALROWS  Hover reached and settled, as bands (<= 0) at every terminal
%   node: ground vertical and forward acceleration, pitch acceleration, sink
%   rate (minus the touchdown target when there is one), front rotor and
%   elevator at rest, pitch rate, rear rotor at rest.  16 rows per node.
%   F(5:6) 는 s_d · a_s (지도 곡선, 2026-11-07) -> 하강률 · 전방 속도는 기체 속도로 계산
%   (TRANSITION_PROBLEM 끝 조건과 같은 방식)
prob = P.prob;   L = P.L;   nv = L.nv;   nTot = L.nTot;
X = E.X;   F = E.F;
iT  = prob.termNodes(:).';
nCTper = 16;
c  = zeros(nCTper*numel(iT), 1);
hdT = 0;   if ~isempty(prob.touchdown), hdT = -prob.touchdown; end
for m = 1:numel(iT)
    kt  = iT(m);
    fT  = F(:, kt);
    sth = sin(X(4,kt));   cth = cos(X(4,kt));
    qN  = X(3,kt);
    hDot  = X(1,kt)*sth - X(2,kt)*cth;           % climb rate
    xeDot = X(1,kt)*cth + X(2,kt)*sth;           % ground forward speed
    hdd  = fT(1)*sth - fT(2)*cth + qN*xeDot;     % ground vertical acceleration
    xedd = fT(1)*cth + fT(2)*sth - qN*hDot;      % ground forward acceleration
    c(nCTper*(m-1) + (1:nCTper)) = ...
         [ band(hdd,     prob.term.acc)
           band(xedd,    prob.term.acc)
           band(fT(3),   prob.term.qdot)
           band(hDot - hdT, prob.term.hdot)
           band(fT(8),   prob.term.rest_n)       % front rotor at rest
           band(fT(10),  prob.term.rest_e)
           band(qN,      prob.term.q)
           band(fT(9),   prob.term.rest_n) ];    % rear rotor at rest
end
GC = [];
if ~wantJac, return, end
Jn = E.Jn;
eU = zeros(1, nv);  eU(1)  = 1;         % x = [ub wb q theta s s_d]
eW = zeros(1, nv);  eW(2)  = 1;
eQ = zeros(1, nv);  eQ(3)  = 1;
eT = zeros(1, nv);  eT(4)  = 1;
tol  = [prob.term.acc, prob.term.acc, prob.term.qdot, prob.term.hdot, ...
        prob.term.rest_n, prob.term.rest_e, prob.term.q, prob.term.rest_n];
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
    gList = { gHdd, gXedd, Jn{kt}(3,:), gH, Jn{kt}(8,:), Jn{kt}(10,:), eQ, ...
              Jn{kt}(9,:) };
    BT = zeros(nCTper, nv);
    for j = 1:numel(gList)
        gRow = gList{j} / tol(j);
        BT(2*j-1, :) =  gRow;
        BT(2*j,   :) = -gRow;
    end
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
%   loop at its fine step, judged by CHECKBACKTRAJECTORYG (open loop).
inputFcn = @(t, x, z, pp, s) deal(planCmdG(sol, t), s);
R = runSim3DOFG(inputFcn, p, prob.Tplan, ...
        struct('u', sol.x(1,1), 'w', sol.x(2,1), 'q', sol.x(3,1), ...
               'theta', sol.x(4,1), 'h', sol.x(5,1), 'xe', sol.x(6,1), ...
               'delta', sol.z(1,1), 'nFront', sol.z(2,1), 'nRear', sol.z(3,1), ...
               'de', sol.z(4,1)), 'back');
spec = struct('dH', prob.dH);                 % the rest is hover by definition
[pass, report] = checkBackTrajectoryG(R, p, spec);
end

%% ------------------------------------------------------------------------
%  BACKPHASEGUESS and its helpers below are copied verbatim from the
%  2026-10-07 optBackTransitionG (lines 1249-1612), with DYN -> PLANDYNAMIC and
%  IDX written out.
function [V0, G] = backPhaseGuess(tk, prob, p, nv, x0, z0, u0, xf, zf, uf, nTrans, tab)
%   지금 기본 = 고정익 순서 (사용자 결정) : 틸트 90 deg 로 VtiltUp (15.5 m/s, 코리도어에서 틸트 90 이
%   허용되는 끝) 까지 날개로 감속 -> VholdEnd (14 m/s) 까지 천천히 감속하며 틸트를 표대로 세움 -> 로터로
%   감속 · 하강.  틸트 = 출발 표 tab.c0 (수평 속력, 틸트 속도 한계 안에서 따라감) -> 속력 하나에 틸트 하나.
%   뒤 로터 = 0.5 s 뒤부터 최저 회전수 이상 (문제의 뒤 로터 규칙과 같음)
%   대각 하강 (기본) : 감속 구간도 받음각 허용만큼 내려감 (guessShape.brakeSink 목표 하강률,
%   brakeSinkRamp 올림 시간), 로터 하강은 남는 높이만.  brakeSink = 0 이면 아래 옛 모양 (감속은 수평)
%BACKPHASEGUESS  Starting trajectory for the back transition, built from what
%   the aircraft can do (default since 2026-10-07 evening, prob.guess = 'trim';
%   the first form is BACKTRIMGUESS, prob.guess = 'trimSpeed').
%
%   WHY A NEW ONE.  BACKTRIMGUESS decelerated along Vc(1 - S(t/T)) from the
%   first second while gliding down, and pulled its tilt towards a speed table
%   (90 deg above 14 m/s).  The tilt corridor along that path
%   (Test/analysis_20261007/dbg_backCorridor) found NO tilt that balances at
%   3 - 8 s (braking 0.5 - 1.0 m/s^2 while gliding down and pulling out), and
%   from 8.5 s on a feasible band of only 0 - 10 deg where the guess flew
%   40 - 60 deg (wash on; 0 - 45 deg with it off).  The braking map
%   (Test/analysis_20261007/dbg_backDecelCap, wash on) says why:
%       level        1.5 - 2.3 m/s^2, with the tilt down at 0 - 20 deg
%       5 deg down   0.7 - 1.4
%       10 deg down  about 0 below 16 m/s
%   - each degree of descent takes about g sin(1 deg) = 0.17 m/s^2 off the
%   brake.  This aircraft brakes LEVEL with its rotors up and its nose up (the
%   tilt inside the conversion-corridor band that balances); it cannot brake
%   while descending.
%
%   DEFAULT SHAPE CHANGED 2026-10-07 night (user approved).  The evening shape
%   (level braking at 1.2 m/s^2, a hold at 16 m/s while the tilt came to 40
%   deg, the descent only under 3 m/s: needT 44 s, 299 m) was sized under the
%   old limits (angle of attack 8.5 deg above 6 m/s, pitch +-10, no stall
%   table).  The braking map with the new ones (dbg_backDecelCap, 10-07 night)
%   brakes 1.5 - 2 m/s^2 at 14 - 20 m/s at ANY tilt 20 - 90 deg (no hold
%   needed) and 2.5 - 3 m/s^2 under 12 m/s even 10 deg down (the descent can
%   start there).  Now: the tilt comes up from t = 0 while braking to Vlo
%   10 m/s at 1.5 m/s^2, then the stop and the descent overlap.  needT 25 s.
%   The evening shape is guessShape struct('VtiltUp',16,'tiltOnsetDeg',35,
%   'aBrake',1.2,'Vlo',3,'aStop',0,'sinkCap',false,'sinkRotor',2.0).
%
%   PATH (chosen), phases that fill T, then the landing
%     glide    0 .. tG      optional (glideShare of the descent, default 0):
%                           speed held at Vc, descent on the wing
%     brake    .. + tB      LEVEL, Vc -> Vlo, trapezoid deceleration of peak
%                           aBrake (smoothstep ramps, a fraction bBrake each end).
%                           Fixed-wing order (VtiltUp finite, the evening
%                           default): Vc -> VtiltUp with the rotors at 90 deg, a
%                           HOLD at that speed while the tilt comes up to
%                           holdTiltDeg, then on to Vlo
%     rotor    .. T         the descent on the rotors: flat-topped sink of peak
%                           sinkRotor (VRS judge 0.3 v_h ~ 2.7 m/s) ending at
%                           vGate.  The speed Vlo -> 0 at its START, a smoothstep
%                           of peak aStop (10-07 night; aStop 0 = spread over the
%                           whole phase as before, 80 m at Vlo 10), then nearly
%                           straight down.  sinkCap (default true): above about
%                           4 m/s the sink is held to what the angle-of-attack
%                           allowance leaves with the nose up for the stop
%     landing  T .. T + TL  (prob.landing) the forward takeoff cubic run
%                           backwards: gate -> ground, vGate -> 0, upright
%   Their sum G.needT (without the landing) is the shortest back transition
%   this shape allows inside those limits.  T longer: every phase is
%   stretched by T/needT.  T SHORTER: squeezed the same way, and the guess asks
%   for more than the limits - G.needT > T says so.
%   TILT (chosen, held): VtiltUp = NaN (default): 90 deg through the glide,
%   then down at 0.9 x the plan rate so that it passes tiltOnsetDeg as the
%   braking starts (90 = from the start of the braking), never below
%   tiltBrakeDeg above Vtilt and 0 at Vlo.  Fixed-wing order (VtiltUp finite):
%   90 deg until the hold, then up at 0.9 x the plan rate to 0, not under
%   holdTiltDeg above VwashLo.  Low tilt above about 13 m/s in a DESCENT puts
%   the wash on the wing from above; level, the map balances 0 - 20 deg there.
%   COMMANDS (solved) with the tilt held: front and rear rotor, pitch,
%   elevator by LSQNONLIN against DYN, as in BACKTRIMGUESS (pitch held to the
%   angle-of-attack limit around the path angle, advance-ratio hinges, the
%   washed part's angle-of-attack hinge, weak pull to a reference).  Knobs:
%   prob.guessShape (aBrake, bBrake, Vlo, aStop, sinkCap, sinkGlide, sinkRotor,
%   tRotorMin, tiltBrakeDeg, Vtilt, tiltOnsetDeg, VtiltUp, holdTiltDeg,
%   glideShare, vGate, VwashLo, brakeSink, brakeSinkRamp).
N    = numel(tk);
tk   = tk(:).';
grav = p.aero.g;   T = prob.T;   Vc = prob.Vcruise;
shp  = struct('aBrake', 1.5, 'bBrake', 0.25, 'Vlo', 10, 'aStop', 2.0, 'sinkCap', true, ...
              'sinkGlide', 2.1, 'sinkRotor', 2.5, 'tRotorMin', 3, 'tiltBrakeDeg', 10, ...
              'Vtilt', 14, 'tiltOnsetDeg', 90, 'VtiltUp', 15.5, 'VholdEnd', 14, ...
              'glideShare', 0, 'vGate', 1, 'brakeSink', 2.0, 'brakeSinkRamp', 2);
if isfield(prob, 'guessShape') && isstruct(prob.guessShape)
    f = fieldnames(prob.guessShape);
    for j = 1:numel(f), shp.(f{j}) = prob.guessShape.(f{j}); end
end
ra = isfield(prob, 'pathShape') && strcmpi(prob.pathShape, 'rightAngle');   % 직각 : 수평 감속 -> 모서리 정지 -> DESCENDSTOP
if ra, shp.brakeSink = 0; end
S  = @(x) 3*min(max(x,0),1).^2 - 2*min(max(x,0),1).^3;
[~, ~, ~, ~, sj] = rotorThrustG(p.rotor.nMax, 0, p);   % fit limit, as PATHCONST
JD    = sj.Jmax * p.rotor.D;
nGate = p.rotor.nOffGate;

% ---- phase lengths
% WITH THE LANDING (2026-10-07 evening) the back transition ends AT THE GATE,
% still sinking at vGate (1 m/s, the forward guess's gate climb mirrored), and
% the vertical landing below it is its own segment.  Without one it ends in the
% hover band at xf(5) as before.
hasL = prob.Tlanding > 0;
if hasL
    hEnd  = prob.landing.hGate - prob.hCruise;   % the gate, relative
    vGate = shp.vGate * ~ra;
else
    hEnd  = xf(5) + 0.5*prob.term.h;     % middle of the terminal band
    vGate = 0;
end
Dh   = max(x0(5) - hEnd, 0);             % descent in the back transition [m]
cG   = shp.sinkGlide / 1.5;              % metres per second of glide (bump mean)
rTilt = 0.9*prob.tiltRate;
fw    = isfinite(shp.VtiltUp);           % fixed-wing order, see the tilt below
% Braking in two parts around a HOLD when in fixed-wing order: down to VtiltUp
% with the rotors at 90 deg, then the speed held while the tilt comes up to
% holdTiltDeg (at 0.9 x the plan rate), then on to Vlo.  Tilting from 90 deg
% while still braking took the speed under the stall with the rotors facing
% forward (balance 0.3 - 0.67, 2026-10-07).
%   머물기 = VtiltUp -> VholdEnd 천천히 감속 (같은 속력에서 틸트만 바꾸면 속력 - 틸트 표로 못 나타냄),
%   길이 = 표 틸트가 90 deg 에서 표(VholdEnd) 까지 내려가는 시간 (0.9 x 계획 틸트 속도)
dV1  = max(Vc - shp.VtiltUp, 0) * fw;
dVh  = max(shp.VtiltUp - shp.VholdEnd, 0) * fw;
dV2  = Vc - shp.Vlo - dV1 - dVh;
tB1  = dV1 / (shp.aBrake*(1 - shp.bBrake));
tH   = (pi/2 - TiltSchedule(shp.VholdEnd, tab.V, tab.c0, tab.kind)) / rTilt * fw;
tB2  = dV2 / (shp.aBrake*(1 - shp.bBrake));
if ra && fw && tH < 0.1                  % 직각 : 머물기가 거의 0 (표(VholdEnd) ~ 90 deg) 이면 머물기 감속 dVh 를 뒤 감속에 합침
    dV2 = dV2 + dVh;   dVh = 0;   tH = 0;  %   (아래 경로 격자에 점이 안 떨어지면 dVh 가 빠져 속력이 0 까지 안 내려감)
    tB2 = dV2 / (shp.aBrake*(1 - shp.bBrake));
end
tB   = tB1 + tH + tB2;
% DESCENT SPLIT (2026-10-07 evening).  glideShare of it on the wing at cruise
% speed BEFORE the braking, the rest on the rotors at low speed AFTER it.
% Default 0, all on the rotors: a 6 deg glide covers about 9.5 m of ground per
% metre of height, 280 m for 30 m, and the horizontal limit (prob.xMax, 300 m
% from the landing point) cannot take that on top of the braking distance.
% The rotor descent runs a flat-topped sink
% profile (ramps 30 % each end) whose peak is sinkRotor and which ends at vGate:
%       mean sink = 0.7 sinkPk + 0.15 vGate
hG   = shp.glideShare * Dh;
tG   = hG / cG;
hR   = Dh - hG;
tR   = max(shp.tRotorMin, hR / (0.7*shp.sinkRotor + 0.15*vGate));
needT = tG + tB + tR;
fT   = T / needT;                        % > 1 stretch, < 1 squeeze
if ra && fT > 1                          % 직각 : 수평 감속 거리 <= 0.9 x 수평 한계 까지만 늘임, 남는 시간 = 저속 · 모서리 정지
    v1  = Vc - dV1;   v2 = v1 - dVh;                                           % 감속 부분 경계 속력
    dBr = Vc*tG + (Vc + v1)/2*tB1 + (v1 + v2)/2*tH + (v2 + shp.Vlo)/2*tB2;     % fT = 1 감속 거리 [m] (대칭 감속 모양)
    dSt = shp.Vlo * min(1.5*shp.Vlo/max(shp.aStop, eps), T) / 2;               % 저속 정지 거리 (smoothstep)
    fT  = min(fT, max(1, (0.9*prob.xMax - dSt) / dBr));
    tR  = (T - fT*(tG + tB)) / fT;                                             % 늘인 뒤 남는 시간 -> 로터 구간
end
tG = fT*tG;   tB = fT*tB;   tR = fT*tR;   tB1 = fT*tB1;   tH = fT*tH;   tB2 = fT*tB2;
sinkPk = max(0, (hR/tR - 0.15*vGate) / 0.7);
aPk  = (dV1 + dV2) / ((tB1 + tB2)*(1 - shp.bBrake));      % same peak on both parts
% LOW-SPEED STOP (10-07 night): Vlo -> 0 in the first tS of the rotor phase,
% smoothstep of peak aStop (peak = 1.5 Vlo / tS), Vlo tS / 2 of ground.
tS = tR;
if shp.aStop > 0, tS = min(1.5*shp.Vlo/shp.aStop, tR); end

% ---- path on a fine grid, then at the nodes
tf  = linspace(0, T, 20001);
a   = zeros(size(tf));   hd = zeros(size(tf));
t1  = tG;   t2 = tG + tB1 + tH;          % starts of the two braking parts
for seg = [t1, tB1; t2, tB2].'
    if seg(2) <= 0, continue, end
    iB = tf > seg(1) & tf <= seg(1) + seg(2);   tau = tf(iB) - seg(1);   wb = shp.bBrake*seg(2);
    a(iB) = aPk * min(S(tau/wb), S((seg(2) - tau)/wb));
end
if fw && tH > 0                                  % 머물기 = 천천히 감속 (일정)
    a(tf > t1 + tB1 & tf <= t2) = dVh / tH;
end
iR  = tf > tG + tB;              sR = (tf(iR) - tG - tB) / tR;
sS  = min((tf(iR) - tG - tB) / tS, 1);
a(iR) = shp.Vlo * 6*sS.*(1 - sS) / tS;                    % V = Vlo (1 - S(sS)), 0 after tS
if tG > 0
    iG = tf <= tG;   sG = tf(iG) / tG;
    hd(iG) = -hG/tG * 6*sG.*(1 - sG);
end
w1 = S(sR/0.3) .* (1 - S((sR - 0.7)/0.3));               % flat top, ramps 30 %
w2 = S((sR - 0.7)/0.3);                                  % hand-over to vGate
Vf  = max(Vc - cumtrapz(tf, a), 0);
% 감속 중 하강 (대각 역천이, shp.brakeSink [m/s], 0 = 예전 수평 감속) : 감속 구간에서도
%   받음각 허용이 남기는 만큼 (CAPSINK, 기수 = atan(감속/g)) 내려감.  목표 하강률 brakeSink 를
%   감속 시작에서 brakeSinkRamp [s] 동안 부드럽게 올림.  남는 높이만 로터 하강 (hR) 이 맡고,
%   로터 구간 하강률은 감속 끝 하강률 sEnd 에서 이어 받음 (모서리 없음).
%   옛 출발값 = 수평 감속 뒤 거의 수직 하강 (대각 역천이 컨셉과 반대)
hBk = 0;   sEnd = 0;
if shp.brakeSink > 0 && tB > 0
    iBk = tf > tG & tf <= tG + tB;
    tgt = shp.brakeSink * S((tf(iBk) - tG) / max(shp.brakeSinkRamp, eps));
    sBk = capSink(tgt, Vf(iBk), atan(a(iBk)/grav), p);
    hBk = trapz(tf(iBk), sBk);
    hRmin = 0.5*vGate*tR;                                  % 로터 구간이 적어도 남겨야 할 높이 (관문 하강률 몫)
    if hBk > Dh - hG - hRmin                               % 너무 많이 내려가면 줄임
        sBk = sBk * max(Dh - hG - hRmin, 0) / hBk;   hBk = trapz(tf(iBk), sBk);
    end
    hd(iBk) = -sBk;   sEnd = sBk(end);   hR = Dh - hG - hBk;
end
wE = 1 - S(sR/0.3);                                      % 감속 끝 하강률에서 이어 받음
% SINK CAP (10-07 night, shp.sinkCap).  While the speed is still up (allowance
% under 90 deg, above about 4 m/s) the wing sees theta - gamma, and the stop
% needs the nose up (theta ~ atan(a/g)): the descent angle is held to
% 0.9 x allowance - theta (CAPSINK) and the sink peak raised (FZERO) to put
% the same height down.  Without it the stop came down at -30 deg at 4 m/s
% against 30 deg allowed: the pitch box left -4 .. -9 deg, balance 0.31.
if shp.sinkCap
    sinkOf = @(sPk) capSink(sPk*w1 + vGate*w2 + sEnd*wE, Vf(iR), atan(a(iR)/grav), p);
    if trapz(tf(iR), sinkOf(0)) >= hR                    % 이어 받는 몫만으로 다 내려감
        sinkPk = 0;
    else
        sinkPk = fzero(@(sPk) trapz(tf(iR), sinkOf(sPk)) - hR, [0, 20]);
    end
    hd(iR) = -sinkOf(sinkPk);
else
    hd(iR) = -(sinkPk*w1 + vGate*w2 + sEnd*wE);
end
xef = cumtrapz(tf, Vf);
hf  = x0(5) + cumtrapz(tf, hd);
hdd = gradient(hd, tf);
% Tilt held at 90 deg through most of the glide - a low tilt in a descent puts
% the wash on the wing from above (washed-part angle of attack beyond -10 deg,
% 2026-10-07) - and brought down at 0.9 x the plan rate so that it passes
% tiltOnsetDeg as the braking starts: the corridor along the first guess
% allowed 0 - 90 deg up to about 0.35 m/s^2 of braking, 0 - 35 deg above that.
% 틸트 = 출발 표 (수평 속력 Vf), 0.9 x 계획 틸트 속도 안에서 따라감 (늦게 따라가는 만큼만 표와 어긋남)
tiltF = TiltSchedule(Vf, tab.V, tab.c0, tab.kind);
for i = 2:numel(tf)
    tiltF(i) = max(tiltF(i), tiltF(i-1) - rTilt*(tf(i) - tf(i-1)));
end
P = zeros(7, N);   tiltSched = zeros(1, N);   % [h; hdot; hddot; xe; xdot; xddot; s]
TL = prob.Tlanding;   hGr = xf(5);   hGt = hf(end);   % ground, gate (relative)
cLand = [];
if ra && hasL
    [tL, hL, hdL, cLand] = descendStop(TL, hGt - hGr, prob.sinkProfile);
    hddL = gradient(hdL, tL);
end
for k = 1:N
    t = tk(k);
    if t <= T + 1e-9
        P(:,k) = [interp1(tf, hf, t); interp1(tf, hd, t); interp1(tf, hdd, t); ...
                  interp1(tf, xef, t); interp1(tf, Vf, t); -interp1(tf, a, t); t/T];
        tiltSched(k) = interp1(tf, tiltF, t);
    elseif hasL && t <= T + TL + 1e-9
        if ra
            tau = min(max(t - T, 0), TL);
            h   = hGr + interp1(tL, hL, tau);   hd1 = interp1(tL, hdL, tau);   hd2 = interp1(tL, hddL, tau);
        else
            % LANDING: the forward guess's takeoff cubic run backwards in time,
            % a = 1 at the gate (sinking at vGate) -> a = 0 on the ground (at rest)
            a1  = 1 - (t - T)/TL;   hG2 = hGt - hGr;
            h   = hGr + hG2*(3*a1^2 - 2*a1^3) + vGate*TL*(a1^3 - a1^2);
            hd1 = -(hG2*(6*a1 - 6*a1^2) + vGate*TL*(3*a1^2 - 2*a1)) / TL;
            hd2 =  (hG2*(6 - 12*a1) + vGate*TL*(6*a1 - 2)) / TL^2;
        end
        P(:,k) = [h; hd1; hd2; xef(end); 0; 0; 1];
    else
        P(:,k) = [xf(5)*hasL + hf(end)*(~hasL); 0; 0; xef(end); 0; 0; 1];
    end
end

% ---- commands by balance, tilt held
opts  = optimoptions('lsqnonlin', 'Display', 'off', 'FunctionTolerance', 1e-14, ...
                     'StepTolerance', 1e-12, 'OptimalityTolerance', 1e-12, ...
                     'MaxIterations', 400, 'MaxFunctionEvaluations', 1e4);
lam   = 0.05;
[pUp, pDn] = pitchLimG(p);   thUp = 0.9*pUp;   thDn = 0.9*pDn;   % nose up / down
thLim = 0.9*max(pUp, pDn);   deLim = prob.elevMax;   nHi = 0.95*prob.nMax;   % thLim: a scale only
% Tilt HELD at the schedule.  Tried on 2026-10-07 and dropped: a first pass
% with the tilt free (pulled to the schedule) and a second with it
% rate-limited and held.  The free tilt stayed high through the glide - the
% washed-part hinge prefers it there - and the rate limit then could not bring
% it down before the braking: balance 0.37 - 0.51 in the braking phase.
cmd   = zeros(4, N);   th = zeros(1, N);   res = zeros(1, N);   aoaOpen = false(1, N);
dt    = diff(tk);
vPrev = [u0(1); u0(2); u0(3); x0(4); u0(4)];
for k = 1:N
    if k == 1,       cmd(:,k) = u0;  th(k) = x0(4);  continue, end
    if k >= nTrans,  cmd(:,k) = uf;  th(k) = xf(4);  continue, end
    s   = P(7,k);
    Vk  = hypot(P(5,k), P(2,k));
    r   = 1 - S((Vk - shp.Vlo) / (shp.Vtilt - shp.Vlo));   % 0 fast .. 1 slow
    gam = atan2(P(2,k), P(5,k));
    [aAP, aAN] = AlphaConstraint(Vk, p, '', 'back');     % positive / negative side
    if min(aAP, aAN) >= pi/2
        % OPEN (slow): the cone rows clamp the angle at 90 deg and only ask
        % u >= 0, the cap below.  A window gam +- 0.9 x 90 deg around a
        % vertical descent (gam -90 deg) left only -9 deg of pitch.
        thLo = -thDn;   thHi = thUp;
    else
        aAP = 0.9*min(aAP, pi/2);   aAN = 0.9*min(aAN, pi/2);
        thLo = max(-thDn, gam - aAN);   thHi = min(thUp, gam + aAP);
    end
    % NOT FLYING BACKWARDS in a descent (the cone's -u <= 0 row): body u =
    % xdot cos(theta) + hdot sin(theta) >= 0 needs tan(theta) <= xdot/|hdot|.
    % Coming straight down in the landing that is a nose at or under level; the
    % first landing guess sat 0.5 - 1.3 deg nose up, u -0.01 .. -0.05 m/s.
    if P(2,k) < 0
        thHi = min(thHi, atan2(P(5,k), -P(2,k)));
    end
    if thLo >= thHi                      % no pitch satisfies both: leave it to
        thLo = -thDn;   thHi = thUp;     % the residual, and say so in G
        aoaOpen(k) = true;
    elseif thHi - thLo < deg2rad(0.5)    % a box this thin starves LSQNONLIN's
        thLo = thHi - deg2rad(0.5);      % finite differences
    end
    vRef = [u0(1) + (uf(1) - u0(1))*s;  uf(2)*S(r);  tiltSched(k); ...
            x0(4) + (xf(4) - x0(4))*s;  u0(4) + (uf(4) - u0(4))*s];
    nRlo = p.rotor.nMin * (tk(k) >= 0.5);                       % 뒤 로터 : 0.5 s 뒤부터 최저 회전수 이상
    lbv = [p.rotor.nMin; nRlo; tiltSched(k); thLo; -deLim];    % tilt held
    ubv = [nHi; nHi; tiltSched(k) + 1e-6; thHi; deLim];         % (a box of 1e-6 rad)
    fun = @(v) balanceRes(v, P(:,k), vRef, lam, p, grav, thLim, deLim, JD, nGate, Vc);
    v   = lsqnonlin(fun, min(max(vPrev, lbv), ubv), lbv, ubv, opts);
    v2  = lsqnonlin(fun, min(max(vRef,  lbv), ubv), lbv, ubv, opts);
    if norm(fun(v2)) < norm(fun(v)), v = v2; end
    rv  = fun(v);
    res(k)   = norm(rv(1:6));                % balance + advance-ratio + washed hinges
    cmd(:,k) = [v(1); v(2); v(3); v(5)];
    th(k)    = v(4);
    vPrev    = v;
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
        u = cmd(:,k);
        z = [u(3); u(1); u(2); u(4)];
    end
    V0((k-1)*nv + (1:nv)) = [x; z; u];
end

V   = hypot(P(5,:), P(2,:));
low = V < 9;                              % about the hover induced velocity
[resMax, kRes] = max(res);
G = struct('shape', shp, 'needT', needT, 'phases', [tG tB tR], 'tStop', tS, 'sinkPeak', sinkPk, ...
           'descent', [hG hBk hR], ...                    % [활공, 감속 중, 로터] 하강 [m]
           'aBrakePeak', aPk, 'balanceResMax', resMax, 'balanceResNode', kRes, ...
           'aoaOpenNodes', find(aoaOpen), ...
           'tiltRateMaxDeg', rad2deg(max(abs(diff(cmd(3,:)) ./ dt))), ...
           'elevRateMaxDeg', rad2deg(max(abs(diff(cmd(4,:)) ./ dt))), ...
           'thetaMaxDeg', rad2deg(max(abs(th))), ...
           'nMaxRPM', 60*max(max(cmd(1:2,:))), 'xeEnd', P(4,end), ...
           'sinkLowSpeedMax', max([0, -P(2, low)]), 'landSinkRatio', cLand, ...
           't', tk, 'path', P, 'cmd', cmd, 'theta', th, 'res', res);
end

function [tt, hA, hd, c] = descendStop(TL, H, sp)
%DESCENDSTOP  높이 H [m] 정지 -> 지면 정지, 시간 TL [s] (직각 역천이 착륙 출발값).
%   하강률 = c x 계획 허용 하강률 (sp.factor x SINKALLOWG, 높이별) x 앞뒤 램프 (smoothstep tr).
%   c = TL 에 지면에 닿게 맞춘 비율 (c > 1 이면 TL 이 허용 하강률로 내려가기에 짧음)
%   hA = 지면 위 높이, hd = 상승률 (내려가면 음수)
tt  = linspace(0, TL, 20001);   dt = tt(2) - tt(1);   tr = min(2, TL/4);
S   = @(x) 3*min(max(x,0),1).^2 - 2*min(max(x,0),1).^3;
rp  = S(tt/tr) .* S((TL - tt)/tr);
fac = 1;   if isfield(sp, 'factor') && ~isempty(sp.factor), fac = sp.factor; end
c   = fzero(@(cc) endHeight(cc), [0.01, 5]);
[~, hA, hd] = endHeight(c);
    function [hE, hh, vv] = endHeight(cc)
        hh = zeros(size(tt));   vv = hh;   hh(1) = H;
        for i = 1:numel(tt) - 1
            vv(i)   = -cc*rp(i)*fac*sinkAllowG(hh(i), 0, sp);
            hh(i+1) = hh(i) + vv(i)*dt;
        end
        hE = hh(end);
    end
end

function s = capSink(s, V, thB, p)
%CAPSINK  Sink s [m/s, + down] held to what the angle-of-attack allowance leaves
%   at ground speed V with the nose up at thB [rad] (BACKPHASEGUESS sink cap,
%   2026-10-07 night): descent angle <= 0.9 x allowance - thB, the guess's own
%   pitch box (thHi = gam + 0.9 aAllow).  No cap where the allowance is open
%   (>= 90 deg, slow), as that box.  The allowance is taken at the PATH speed
%   hypot(V, s), which the sink itself raises: s - cap(s) grows with s, so the
%   largest consistent sink is found by bisection on [0, s].  (Two fixed-point
%   passes flipped between the closed and open allowance at 3.5 m/s and left
%   the raw sink: 2.53 m/s at 30 deg allowed, 10-07 night.)
bad = s > capAt(s, V, thB, p);
lo  = zeros(size(s));   hi = s;
for it = 1:40
    mid = 0.5*(lo + hi);
    ok  = mid <= capAt(mid, V, thB, p);
    lo(ok) = mid(ok);   hi(~ok) = mid(~ok);
end
s(bad) = lo(bad);
end

function c = capAt(s, V, thB, p)
%CAPAT  CAPSINK's cap at sink s: V tan(0.9 x allowance(path speed) - thB).
aP = AlphaConstraint(hypot(V, s), p, '', 'back');
c  = V .* tan(max(0, 0.9*aP - thB));
c(aP >= pi/2) = Inf;
end

function r = balanceRes(v, Pk, vRef, lam, p, grav, thSc, deSc, JD, nGate, Vref)
%BALANCERES  BACKTRIMGUESS's residual at one node - the forward file's form
%   (body accelerations from DYN minus the path's with q = 0, pitch
%   acceleration, weak pull to the reference) plus the two advance-ratio rows
%   of NODEEVAL as hinges, |vAx| <= Jmax D n with 2 % to spare; the rear row is
%   released below nGate as in the plan.  With the rotor wash on (2026-10-07)
%   a sixth hinge holds the washed part of the wing to 0.9 of its own angle-of-
%   attack allowance [rad], the plan's washed-part rows (NODEEVAL) with room.
th = v(4);   c = cos(th);   sn = sin(th);
xd = Pk(5);  hd = Pk(2);
X  = [xd*c + hd*sn;  xd*sn - hd*c;  0;  th;  Pk(1);  Pk(4);  v(3);  v(1);  v(2);  v(5)];
[f, a] = planDynamic(X, [v(1); v(2); v(3); v(5)], p);
jF = max(0, abs(a.vAxFront) - 0.98*JD*v(1)) / Vref;
jR = max(0, abs(a.vAxRear)  - 0.98*JD*v(2)) / Vref * (v(2) > nGate);
hS = 0;
if isfield(p.opt, 'washOn') && p.opt.washOn && a.Ss > 0
    [aSP, aSN] = AlphaConstraint(a.VeqS, p, 'wash', 'back');
    hS = max(0, a.alphaS - 0.9*min(aSP, pi/2)) + max(0, -a.alphaS - 0.9*min(aSN, pi/2));
end
r  = [ (f(1) - (Pk(6)*c + Pk(3)*sn)) / grav
       (f(2) - (Pk(6)*sn - Pk(3)*c)) / grav
        f(3)
        jF
        jR
        hS
       lam * (v - vRef) ./ [p.rotor.nMax; p.rotor.nMax; pi/2; thSc; deSc] ];
end

%% ------------------------------------------------------------------------
function [Vn, C, kappa, knots, info] = mapGuessBack(G14, tk, iGate, p, nSeg, mult, ra)
%MAPGUESSBACK  역천이 : 위치 [h xe] 를 담은 14 칸 출발값 G14 -> 15 칸 Vn + 제어점 C [xe h]
%   (TRANSITION_PROBLEM 의 MAPGUESS 거울)
%   s = 경로 길이 비율, kappa = 관문 노드의 s, kappa2 = kappa / 2.  매듭 [0, kappa2, kappa, 1]
%   고정 : 전방 시작 = 출발값, 고도 시작 4 개 = 순항 (G3), 고도 끝 = 출발값 끝 (지면)
%   묶음 : 착륙 조각 전방 (차수 + 1) 개 = 한 값 (수직).  맞춤은 전방 단조 증가 · 고도 단조 감소
%   노드 s 를 곡선의 가장 가까운 점으로 다시 잡으며 반복
tk = tk(:).';
xe = G14(6,:);   h = G14(5,:);   Y = [xe(:), h(:)];
arc = [0, cumsum(hypot(diff(xe), diff(h)))];
if arc(end) <= 0
    error('back_transition_problem:mapGuess', '출발값 경로 길이가 0.');
end
s     = arc / arc(end);
kappa = s(iGate);
if ~(kappa > 0 && kappa < 1)
    error('back_transition_problem:mapGuess', '관문 매듭 kappa = %g (0 ~ 1 안이어야 함).', kappa);
end
kappa2 = 0.5*kappa;
knots = bspline_knots([0 kappa2 kappa 1], nSeg, p, mult);
nCp   = numel(knots) - p - 1;
nV    = p + 1;
cx = nan(nCp, 1);   cx(1) = xe(1);
ch = nan(nCp, 1);   ch(1:4) = h(1);   ch(nCp) = h(end);
if nargin > 6 && ra                                   % 직각 : 처음 ~ 관문 고도 제어점 고정 (PLAN_PROBLEM 범위와 같음)
    ch(any(full(bspline_path(knots, p, linspace(0, kappa, 201).')) > 0, 1)) = h(1);
end
tieX = nCp-nV+1 : nCp;
fitC  = @(ss) [fitAxisDir(full(bspline_path(knots, p, ss)), Y(:,1), cx, tieX, +1), ...
               fitAxisDir(full(bspline_path(knots, p, ss)), Y(:,2), ch, [],   -1)];
errOf = @(ss, CC) sum(sum((full(bspline_path(knots, p, ss)) * CC - Y).^2));
s  = s(:);
C  = fitC(s);
e0 = errOf(s, C);   e = e0;   nIt = 0;
sD1 = linspace(0, kappa, 20001).';   sD2 = linspace(kappa, 1, 2001).';
Bd1 = full(bspline_path(knots, p, sD1));   Bd2 = full(bspline_path(knots, p, sD2));
N   = numel(s);
% 주의 : 이 반복이 전방 제어점 [0 0 0 ...] · 관문 고도 제어점 [-31.9 x 3] 을 겹치게 만들어
%   곡선 속도가 출발 · 관문에서 0 -> s 가 출발 0.6 s 만에 0.17 로 뜀, 관문 뒤 1.5 s 멈춤 (s_d 줄 어긋남 약 3).
%   반복을 끄면 곡선이 출발 궤적에서 8 ~ 28 m 벗어남 (제어점 10 개 곡선이 감속 · 하강 · 수직 착륙을 못 따라감).
%   그래서 역천이 1 단계는 넓은 통로 (7 m) 로 시작 (Test/analysis_20261121/dbg_guessDiag1121)
for it = 1:200
    sN = footPointsBack(Bd1*C, Bd2*C, sD1, sD2, Y, iGate, s);
    CN = fitC(sN);
    eN = errOf(sN, CN);
    if eN >= e * (1 - 1e-6), break, end
    s = sN;   C = CN;   e = eN;   nIt = it;
end
s  = s.';
sd = max(gradient(s, tk), 0);                  % 출발은 순항 중이라 s_d > 0 (천이와 다름)
as = gradient(sd, tk);
Vn = [G14(1:4,:); s; sd; G14(7:end,:); as];
Pk = full(bspline_path(knots, p, s)) * C;
info = struct('kappa', kappa, 'length', arc(end), 'iter', nIt, ...
              'fitRms0', sqrt(e0/N), 'fitRms', sqrt(e/N), ...
              'fitErrMax', max(hypot(Pk(:,1) - xe(:), Pk(:,2) - h(:))));
end

function s = footPointsBack(P1, P2, sD1, sD2, Y, iGate, s)
%FOOTPOINTSBACK  노드마다 자기 조각 (관문 앞 / 뒤) 에서 가장 가까운 점의 s (출발 · 관문 · 끝 고정, 순서 유지)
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

function c = fitAxisDir(B, y, c, tie, dir)
%FITAXISDIR  NaN 인 제어점만 최소제곱.  tie = 한 값으로 묶을 제어점 (모두 NaN 이어야 함),
%   dir = +1 단조 증가 / -1 단조 감소 (문제의 곡선 모양 줄과 같은 조건)
Aex = zeros(0, numel(c));   bex = zeros(0, 1);
n  = numel(c);
fr = isnan(c);   cf = c;   cf(fr) = 0;
cols = {};
for j = find(fr(:)).'
    if ~ismember(j, tie), cols{end+1} = j; end %#ok<AGROW>
end
if ~isempty(tie), cols{end+1} = tie; end
if isempty(cols), return, end
E = sparse(n, numel(cols));
for q = 1:numel(cols), E(cols{q}, q) = 1; end %#ok<SPRIX>
D = dir * sparse([1:n-1, 1:n-1], [1:n-1, 2:n], [ones(1,n-1), -ones(1,n-1)], n-1, n);   % dir (c_j - c_j+1) <= 0
opt = optimoptions('lsqlin', 'Display', 'off');
[z, ~, ~, flag] = lsqlin(B*E, y - B*cf, [D*E; Aex*E], [-D*cf; bex - Aex*cf], [], [], [], [], [], opt);
if flag <= 0
    z = (B*E) \ (y - B*cf);                    % 실패하면 묶음 없이 (문제 쪽 줄이 고침)
end
c = cf + E*z;
end
