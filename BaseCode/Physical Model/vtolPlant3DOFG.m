function [xdot, aux] = vtolPlant3DOFG(x, u, p)
%VTOLPLANT3DOFG  Longitudinal 3DOF rigid-body dynamics of the tiltrotor.
%
%   [xdot, aux] = VTOLPLANT3DOFG(x, u, p) evaluates the state derivative of the
%   body-axis longitudinal equations of motion.
%
%   State   x = [ub; wb; q; theta; h; xe]
%       ub     forward body velocity      [m/s]   (+ forward)
%       wb     downward body velocity     [m/s]   (+ down)
%       q      pitch rate                 [rad/s] (+ nose up)
%       theta  pitch attitude             [rad]   (+ nose up)
%       h      altitude                   [m]     (+ up)
%       xe     downrange position         [m]
%
%   Input   u = [nFront; nRear; delta; de]
%       nFront rotor speed of EACH front rotor   [rev/s]
%       nRear  rotor speed of EACH rear rotor    [rev/s]
%       delta  actual tilt angle                 [rad]  0 = up, pi/2 = forward
%       de     elevator deflection                [rad]  (stock keeps this at 0)
%
%   Actuator lags, saturation and rate limits are NOT applied here; they live in
%   vtolLimitsG.m so that this function is a pure f(x,u).
%
%   Sign conventions follow the Aerospace Blockset "3DOF (Body Axes)" block:
%       ub_dot = Fx/m - g*sin(theta) - q*wb
%       wb_dot = Fz/m + g*cos(theta) + q*ub
%
%   p.opt.washOn = true adds the front rotors' wash over the wing (ROTORWASHG).
%   Off - the default, and every result file saved before 2026-09-27 - the
%   plant is the stock one.
%
%   See also VTOLPARAMSCAP, ROTORTHRUSTG, ROTORWASHG.

ub = x(1);  wb = x(2);  q = x(3);  theta = x(4);

nFront = u(1);  nRear = u(2);  delta = u(3);  de = u(4);
if isfield(p, 'opt') && isfield(p.opt, 'elevatorOn') && ~p.opt.elevatorOn
    de = 0;                  % no elevator on this airframe, see vtolParamsCap
end

g    = p.aero.g;
S    = p.geom.S;
m    = p.geom.mass;
Iyy  = p.geom.Iyy;

% Rotor arms and counts, front and rear separately.  Same rule as ROTORGEOMG,
% written out because this is the optimiser's inner loop: calling that function
% cost 12.5 us of a 66 us evaluation.  Change one, change the other
% (V2_signCheckG S6/S7 compare them).
if isfield(p.geom, 'hubF')
    lxF = p.geom.hubF(1);   lzF = p.geom.hubF(2);
    lxR = -p.geom.hubR(1);  lzR = p.geom.hubR(2);
else                        % result files saved before 2026-09-27: one arm
    lxF = p.geom.lx;  lzF = p.geom.lz;  lxR = lxF;  lzR = lzF;
end
if isfield(p.rotor, 'nFront')
    cntF = p.rotor.nFront;  cntR = p.rotor.nRear;
else
    cntF = 2;  cntR = 2;
end

%% ---- Wing, whole planform, in the freestream -------------------------
% WINGAERO (bottom of this file) is the stock aero model.  It is called once
% here and, with the wash switched on, once more for the washed part.
[FxW, FzW, My_aero, CL, CD, Cm, alpha, V, qbar, L, D] = wingAero(ub, wb, q, de, S, p);
% Coefficient moment reference -> CG (p.aero.rRef = [x; z] from the CG, z down),
% same rule as My_rot below.  Aircraft without the field: reference = CG.
if isfield(p.aero, 'rRef')
    My_aero = My_aero + p.aero.rRef(2)*FxW - p.aero.rRef(1)*FzW;
end

% Body drag from the separate "Aerodynamic Drag" block: -k*|V|*V in body axes,
% acting at the CG, hence no pitching moment. Comparable in size to the wing
% drag during transition, so leaving it out makes the aircraft far too fast.
Fx_body = -p.aero.dragCoeffMov * V * ub;
Fz_body = -p.aero.dragCoeffMov * V * wb;
Fx_aero = FxW + Fx_body;
Fz_aero = FzW + Fz_body;

%% ---- Rotors ----------------------------------------------------------
% Local flow at each rotor hub: Vb + cross([0;q;0], [x;y;z]) adds +q*z to the
% body x-component and -q*x to the z-component.  Front hub at (+lxF, lzF), rear
% hub at (-lxR, lzR).  With the stock lz = 0 the u terms are exactly ub.
uFront = ub + q*lzF;
uRear  = ub + q*lzR;
wFront = wb - q*lxF;
wRear  = wb + q*lxR;

% Thrust axis in body axes: front = [sin(delta); -cos(delta)], rear = [0; -1].
% In-plane (disc plane) unit vector, perpendicular to that axis:
%   front = [cos(delta); sin(delta)],  rear = [1; 0].
vAxFront = uFront*sin(delta) - wFront*cos(delta);
vAxRear  = -wRear;
vInFront = uFront*cos(delta) + wFront*sin(delta);
vInRear  = uRear;

[TfEach, ~, ~, Jf] = rotorThrustG(nFront, vAxFront, p);
[TrEach, ~, ~, Jr] = rotorThrustG(nRear,  vAxRear,  p);

% Force across the disc.  Without this the rear rotors never learn that the
% aircraft is moving forward: vAxRear depends on wRear alone.
HfEach = rotorInPlaneForceG(vInFront, nFront, p);
HrEach = rotorInPlaneForceG(vInRear,  nRear,  p);

Tf = cntF * TfEach;    % front pair (stock: 2 rotors)
Tr = cntR * TrEach;    % rear pair  (stock: 2 rotors)
Hf = cntF * HfEach;    % in-plane force, front pair, along [cos(delta); sin(delta)]
Hr = cntR * HrEach;    % in-plane force, rear pair,  along [1; 0]

Fx_rot =  Tf*sin(delta) - Hf*cos(delta) - Hr;
Fz_rot = -Tf*cos(delta) - Tr - Hf*sin(delta);

% Pitching moment about the CG:  My = z*Fx - x*Fz, with z measured DOWN from the
% CG (rotor below the CG -> lz > 0), front hub at x = +lxF, rear hub at x = -lxR.
% The stock values are lxF = lxR = 0.375 and lzF = lzR = 0, so every lz term
% vanishes and the stock moment is reproduced exactly.  The terms keep the order
% of the one-arm version so the stock case stays bit-identical.
My_rot = lxF*Tf*cos(delta) - lxR*Tr ...
       + lzF*Tf*sin(delta) ...
       - (lzF*Hf*cos(delta) + lzR*Hr) ...
       + lxF*Hf*sin(delta);

%% ---- Front-rotor wash over the wing (p.opt.washOn) --------------------
% The washed part of the wing, area Ss (ROTORWASHG), sees [uS; wS] instead of
% [ub; wb].  It is added as the DIFFERENCE between the two on that area, acting
% at the wing's aerodynamic centre rAC: no wash, no difference, stock model.
% The stock Cm (wing AND tail together) stays on the freestream, because the
% tail is not in the wash.  rAC is the quarter chord of the wing section the
% wash crosses (ROTORWASHG; p.wash.wingLE / p.wash.chord when the aircraft
% gives them, else the root leading edge and the reference chord).
washOn = isfield(p.opt, 'washOn') && p.opt.washOn;
if washOn
    [uS, wS, Ss, rAC] = rotorWashG(ub, wb, uFront, wFront, delta, TfEach, p);
    [FxS, FzS, ~, ~, ~, ~, alphaS, VS] = wingAero(uS, wS, q, de, Ss, p);
    share   = Ss / S;
    dFx     = FxS - share*FxW;
    dFz     = FzS - share*FzW;
    dMy     = rAC(2)*dFx - rAC(1)*dFz;      % z*Fx - x*Fz, same rule as My_rot
    Fx_aero = Fx_aero + dFx;
    Fz_aero = Fz_aero + dFz;
    My_aero = My_aero + dMy;
    % Speed that would give the whole wing the same force as the washed part
    % gets, q_S*Ss = q_eq*S.  ALPHACONSTRAINT judges an angle by how much force
    % the wing can make with it, so the washed part is judged at this speed.
    VeqS    = VS * sqrt(share);
end

%% ---- Totals and equations of motion ---------------------------------
Fx = Fx_aero + Fx_rot;
Fz = Fz_aero + Fz_rot;
My = My_aero + My_rot;

xdot = zeros(6,1);
xdot(1) = Fx/m - g*sin(theta) - q*wb;       % ub_dot
xdot(2) = Fz/m + g*cos(theta) + q*ub;       % wb_dot
xdot(3) = My/Iyy;                           % q_dot
xdot(4) = q;                                % theta_dot
xdot(5) = ub*sin(theta) - wb*cos(theta);    % h_dot  (= -Ze_dot)
xdot(6) = ub*cos(theta) + wb*sin(theta);    % xe_dot

if nargout > 1
    if ~washOn          % no washed part: zero area, zero speed, zero force
        uS = 0;  wS = 0;  Ss = 0;  alphaS = 0;  VS = 0;  VeqS = 0;
        dFx = 0;  dFz = 0;  dMy = 0;
    end
    aux = struct('V',V, 'alpha',alpha, 'qbar',qbar, ...
                 'CL',CL, 'CD',CD, 'Cm',Cm, 'L',L, 'D',D, ...
                 'Tf',Tf, 'Tr',Tr, 'Jf',Jf, 'Jr',Jr, ...
                 'Hf',Hf, 'Hr',Hr, ...
                 'vAxFront',vAxFront, 'vAxRear',vAxRear, ...
                 'vInFront',vInFront, 'vInRear',vInRear, ...
                 'Fx',Fx, 'Fz',Fz, 'My',My, ...
                 'Fx_aero',Fx_aero, 'Fz_aero',Fz_aero, 'My_aero',My_aero, ...
                 'Fx_body',Fx_body, 'Fz_body',Fz_body, ...
                 'Fx_rot',Fx_rot, 'Fz_rot',Fz_rot, 'My_rot',My_rot, ...
                 'Ss',Ss, 'uS',uS, 'wS',wS, 'alphaS',alphaS, 'VS',VS, 'VeqS',VeqS, ...
                 'Fx_wash',dFx, 'Fz_wash',dFz, 'My_wash',dMy);
end
end

%% ------------------------------------------------------------------------
function [Fx, Fz, My, CL, CD, Cm, alpha, V, qbar, L, D] = wingAero(u, w, q, de, Sref, p)
%WINGAERO  Stock wing aero on an area Sref seeing body velocity [u; w].
%   Forces in body axes, moment about the CG.  Linear in Sref, which is what
%   lets the plant take the washed part as a difference.
c = p.geom.c;

%% ---- Airflow ---------------------------------------------------------
V     = sqrt(u^2 + w^2);
alpha = atan2(w, u);            % atan2 keeps this well defined at V = 0
qbar  = 0.5 * p.aero.rho * V^2;

% Non-dimensional pitch rate. The stock model floors the airspeed at 0.1 m/s
% inside "pitch rate factor", so the same floor is used here.
qhat = q * c / (2 * max(V, p.aero.Vfloor));

% STRAIGHT-LINE MODELS (stock; any aircraft without p.aero.lonTab):
% the angle of attack that feeds CL and Cm is clipped where the straight lines
% stop (stock: +-14 deg).  Beyond that the lift and moment stop growing: a crude
% stall proxy with no post-stall lift loss. The clipped value is used for the
% coefficients only, not for resolving the forces into body axes.  The negative
% side has its own value when the aircraft gives one (p.aero.alphaClipNeg,
% Gravity V1 since 2026-10-07); otherwise the clip is symmetric as before.
aClipNeg = p.aero.alphaClip;
if isfield(p.aero, 'alphaClipNeg'), aClipNeg = p.aero.alphaClipNeg; end
alphaC = min(max(alpha, -aClipNeg), p.aero.alphaClip);

%% ---- Aerodynamic coefficients ---------------------------------------
if isfield(p.aero, 'lonTab')
    % WHOLE-RANGE TABLE (Gravity V1 since 2026-10-07 night): the team plant's
    % CL, CD, Cm at elevator 0 for every angle of attack, stall and post-stall
    % included (AEROLONG: Fluent 0 - 30 deg, Viterna-Corrigan beyond, C1
    % pieces).  Nothing is clipped.  Elevator and pitch-rate terms added as the
    % team plant adds them; CD from the table alone (team: no elevator drag).
    T  = p.aero.lonTab;
    ib = T.map(min(max(floor((alpha - T.a0)/T.h) + 1, 1), numel(T.map)));
    tt = alpha - T.brk(ib);
    CL = ((T.cCL(ib,1)*tt + T.cCL(ib,2))*tt + T.cCL(ib,3))*tt + T.cCL(ib,4) ...
         + p.aero.CLDe*de + p.aero.CLq*qhat;
    CD = ((T.cCD(ib,1)*tt + T.cCD(ib,2))*tt + T.cCD(ib,3))*tt + T.cCD(ib,4) ...
         + p.aero.CdDe*abs(de);
    Cm = ((T.cCm(ib,1)*tt + T.cCm(ib,2))*tt + T.cCm(ib,3))*tt + T.cCm(ib,4) ...
         + p.aero.CmDe*de + p.aero.Cmq*qhat;
    L = qbar * Sref * CL;
    D = qbar * Sref * CD;
    Fx =  L*sin(alpha) - D*cos(alpha);
    Fz = -L*cos(alpha) - D*sin(alpha);
    My = qbar * Sref * c * Cm;
    return
end

CLlin = p.aero.CL0 + p.aero.CLa*alphaC + p.aero.CLDe*de + p.aero.CLq*qhat;

if p.opt.stallModel
    % Sigmoid blend between the linear curve and flat-plate behaviour.
    % Reproduction runs keep this off: the stock aero has no stall at all.
    a0 = p.opt.stallA0;
    M  = p.opt.stallM;
    sg = (1 + exp(-M*(alpha - a0)) + exp(M*(alpha + a0))) ...
         / ((1 + exp(-M*(alpha - a0))) * (1 + exp(M*(alpha + a0))));
    CLflat = 2 * sign(alpha) * sin(alpha)^2 * cos(alpha);
    CLlin  = p.aero.CL0 + p.aero.CLa*alpha + p.aero.CLDe*de + p.aero.CLq*qhat;
    CL = (1 - sg)*CLlin + sg*CLflat;
else
    CL = CLlin;
end

CD = p.aero.CDmin + p.aero.A1*(CL - p.aero.CL_CDmin) ...
                  + p.aero.K *(CL - p.aero.CL_CDmin)^2 ...
                  + p.aero.CdDe*abs(de);
Cm = p.aero.Cm0 + p.aero.Cma*alphaC + p.aero.CmDe*de + p.aero.Cmq*qhat;

L = qbar * Sref * CL;
D = qbar * Sref * CD;

% Lift acts perpendicular to the relative wind, drag opposes it. Resolved into
% body axes with alpha measured from the body x-axis:
Fx =  L*sin(alpha) - D*cos(alpha);
Fz = -L*cos(alpha) - D*sin(alpha);
My = qbar * Sref * c * Cm;
end
