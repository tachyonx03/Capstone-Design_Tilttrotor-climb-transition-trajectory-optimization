function cst = pointConstG(p, Vscale, sinkProfile, coneAngleSlack, phase)
%POINTCONSTG  Constants of the rows one point must satisfy (TrajOpt, 0):
%   advance ratio, washed angle-of-attack cone, landing sink rate, VRS.
%   cst = POINTCONSTG(p, Vscale, sinkProfile, coneAngleSlack)
%     Vscale          speed every row is divided by [m/s]: the cruise speed
%                     (prob.Vend forward, prob.Vcruise back, as before)
%     sinkProfile     prob.sinkProfile ([] = no sink rows; the back transition
%                     has them)
%     coneAngleSlack  true: the backward-speed slack on the two ANGLE rows of
%                     the hull cone is gated on at low speed (forward,
%                     2026-10-08); false: no slack on them (back: it starts
%                     in cruise, and the slack cost 0.13 deg at its flare).
%                     Read by PATHROWSG.
%     phase           'fwd' | 'back' (2026-11-06): passed to ALPHACONSTRAINT by the
%                     alpha rows.  Both now get the same whole-wing rule (limited
%                     from 4.0 m/s, no stall).  Required, no default.
%   The 2026-10-07 optimisers' PATHCONST + VRSCONST, unchanged; the sink rows
%   come from the back file (between the wash and the VRS rows).  Margins
%   mA (alpha) and mV (VRS) start at 0 and are set from the unknowns.
%
%   WHY THE NUMBERS (abridged from PATHCONST; full notes in the old files)
%     JD        advance-ratio ceiling J_max * D: |v_axial| <= JD * n
%     relax     the released rear-rotor row is pushed 1 row unit negative
%               below p.rotor.nOffGate, so a stopped rotor is not bound by it
%     coneEps   0.01 m/s backward-speed allowance, in row units
%     coneGate  [95 100] deg: the slack only exists where the allowance has
%               opened past 95 deg, i.e. at low speed
%     washVback +0.5 m/s on the washed speed used for the washed allowance
%               (no washed rows since 2026-11-06, cst.washOn = false below)
%   The numbers below live in OPTIMIZATION_PARAM (s.path) since 2026-11-02.
op = optimization_param().path;
[~, ~, ~, ~, sj] = rotorThrustG(p.rotor.nMax, 0, p);
cst.Jmax    = sj.Jmax;
cst.JD      = cst.Jmax * p.rotor.D;
cst.sInflow = Vscale;
cst.nGate   = p.rotor.nOffGate;   % one source of truth, see VTOLPARAMSG
cst.relax   = op.relax;           % how far the released row is pushed negative, in row units
vEps        = op.vEps;                 % m/s, backward-speed allowance
cst.coneEps = vEps / cst.sInflow;      % same scaling as the rows themselves
cst.coneGate = op.coneGate;
cst.washVback = op.washVback;
cst.vAxEps  = vEps;
if nargin < 5 || ~any(strcmpi(phase, {'fwd', 'back'}))
    error('pointConstG:phase', 'phase (''fwd'' | ''back'') 를 지정해야 함 (2026-11-06, AlphaConstraint)');
end
cst.phase = lower(phase);              % ALPHACONSTRAINT rule for the alpha rows
% 후류 부분 받음각 행 (washed cone) : 천이 · 역천이 모두 없음 (2026-11-06, 사용자 결정).
%   후류 부분은 늘 음의 받음각 = 날개를 누르는 쪽이고, 각도가 커져도 누르는 힘이
%   갑자기 빠지지 않음 -> 실속 금지 대상 아님.  누르는 힘은 플랜트 운동방정식 안에서
%   로터가 받치고 회전수 상한 행이 막음.  플랜트의 후류 (p.opt.washOn) 는 그대로 켜짐.
%   이 스위치 = 후류 행만 끔.  백업 · 이유 = Backup/20261106_천이후류받음각제거/내용.txt,
%   Backup/20261106_역천이실속없음/내용.txt
cst.washOn = false;
cst.nWash  = 2*double(cst.washOn);
cst = vrsConst(cst, p);
cst.sinkOn = ~isempty(sinkProfile);
cst.nSink  = double(cst.sinkOn);
if cst.sinkOn, cst.sink = sinkProfile; end
cst.sinkRelax = op.sinkRelax;          % row units with the gate off, as vrsRelax
cst.nExtra = cst.nWash + cst.nSink + cst.nVrs;   % rows after the two advance-ratio rows
cst.coneAngleSlack = coneAngleSlack;
cst.mA = 0;   cst.mV = 0;
end

%% ------------------------------------------------------------------------
function cst = vrsConst(cst, p)
%VRSCONST  Vortex-ring rows: plan descent limit 0.28 v_h (stricter than the
%   judge's 0.30), gated on by thrust share and by the edgewise ratio.
ds = designSpecG();   js = ds.judge;
cst.nVrs       = 2;                                    % front pair, rear pair
cst.vrsDescent = ds.plan.vrsDescent;                  % 0.28, stricter than the judge (0.30)
cst.vrsEdge    = js.vrsEdge;
cst.vrsThrust  = js.vrsThrust;
if isfield(p.rotor, 'nFront'), cst.vrsCnt = [p.rotor.nFront; p.rotor.nRear];
else, cst.vrsCnt = [2; 2]; end
cst.vrsShare   = p.geom.mass * p.aero.g / sum(cst.vrsCnt);
cst.vrsArea    = pi * p.rotor.D^2 / 4;
op = optimization_param().path;                       % 2026-11-03: switch numbers live there
cst.vrsRelax   = op.vrsRelax;                          % row units, = 1 m/s at 20 m/s
cst.vrsThrustLo  = op.vrsThrustLo;                     % thrust gate starts at this x vrsThrust
cst.vrsEdgeOff   = op.vrsEdgeOff;                      % edge gate fully on up to vrsEdge + this
cst.vrsEdgeWidth = op.vrsEdgeWidth;                    % then off over this width
end
