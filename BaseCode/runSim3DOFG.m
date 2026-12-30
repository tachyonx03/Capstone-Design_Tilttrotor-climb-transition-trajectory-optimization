function R = runSim3DOFG(inputFcn, p, tEnd, ic, alphaPhase)
%RUNSIM3DOFG  Mode-free run loop: hover -> transition -> cruise in one shot.
%
%   R = RUNSIM3DOFG(inputFcn, p, tEnd, ic) integrates plant and actuators
%   from t = 0 to t = tEnd and returns one log covering the whole flight.
%
%   WHY THIS EXISTS (2026-09-10)
%
%   The stock run loop carried three pieces of mode logic:
%       p.sched.Vt           = 14 m/s      "transition complete" test
%       p.sched.tiltCritical = 60 deg      when the rear rotors start winding down
%       p.sched.windDownRate = 20 rev/s^2  how fast they wind down
%   None of them exist here.  Tilt angle, rear rotor speed and elevator are
%   ordinary continuous inputs, so a climbing transition comes out as ONE
%   trajectory instead of stitched segments - which is the whole point of the
%   diagonal transition study.  Splitting the flight into stages would already
%   be baseline A (climb first, then transition).
%
%   "Transition complete" is a label applied afterwards when reading the plot
%   (see R.summary.tTilt90), never a decision taken during the run.
%
%   INPUTS
%       inputFcn  handle, called at the controller rate:
%                     [uCmd, sNext] = inputFcn(t, x, z, p, s)
%                 uCmd = [nFCmd; nRCmd; deltaCmd; deCmd]
%                        rotor speeds [rev/s], tilt [rad], elevator [rad]
%                 s    is whatever state the caller needs (controller
%                      integrators, schedule state); it starts as [].
%                 An open-loop schedule ignores x and z and returns s
%                 unchanged, so replaying an optimised input history and
%                 running a closed-loop baseline use the same loop.
%       p         parameter struct from vtolParamsCap
%       tEnd      run length [s].  The problem is posed on a fixed horizon:
%                 the terminal condition is checked at tEnd, not used to stop
%                 the run early.
%       ic        initial condition struct, or [] for a standing hover at
%                 h = 0 (see hoverICCap below).  p.ic is NOT the default: it
%                 is a snapshot taken mid-transition (u = 2.33 m/s), which is
%                 not the hover start this project needs.
%       alphaPhase  (optional, 2026-11-06) 'fwd' (default) | 'back': which
%                 ALPHACONSTRAINT rule the logged alpha margin uses.  Only the
%                 margin row in the log depends on it; the judges compute their
%                 own (checkTrajectoryG 'fwd', checkBackTrajectoryG 'back').
%
%   TIMING
%       Inputs are held for p.ctrl.Ts (500 Hz sample and hold), the airframe
%       is integrated with RK4 at p.opt.dt, matching the stock model's mixed
%       discrete/continuous structure.
%
%   LOG
%       R.t, R.x (6xN), R.z (4xN), R.uCmd (4xN), R.uAct (4xN)
%       R.V, R.alpha, R.gamma, R.hdot, R.Tf, R.Tr, R.Jf, R.Jr
%       R.alphaS, R.VeqS  washed part of the wing (zero with p.opt.washOn off)
%       R.margin  (5xN) pitch / alpha / elevator / front rotor / rear rotor,
%                 each 1 - |value|/limit, so negative means the limit is gone.
%                 The alpha row is the worse of the free and the washed part
%                 for alphaPhase 'back'; 'fwd' scores the free part only
%                 (washed part = report only since 2026-11-06).
%       R.satCmd  (1xN logical) the command asked for something the actuator
%                 cannot do (over max, below the floor, negative)
%       R.satJ    (1xN logical) a rotor left the validated CT range
%       R.summary struct of the numbers worth quoting
%
%   See also VTOLPLANT3DOFG, VTOLLIMITSG, ROTORTHRUSTG, VTOLPARAMSCAP.

if nargin < 4 || isempty(ic), ic = hoverICCap(p, 0); end
if nargin < 3 || isempty(tEnd), tEnd = 15; end
if nargin < 5 || isempty(alphaPhase), alphaPhase = 'fwd'; end

dt   = p.opt.dt;
if ~isscalar(dt) || ~isfinite(dt) || dt <= 0 || ...
        ~isscalar(p.ctrl.Ts) || ~isfinite(p.ctrl.Ts) || p.ctrl.Ts <= 0 || ...
        p.ctrl.Ts < dt || abs(p.ctrl.Ts/dt-round(p.ctrl.Ts/dt)) > 1e-8
    error('runSim3DOFG:clock', ...
        'ctrl.Ts must be an integer multiple of opt.dt; rounding changes the command period.');
end
nSub = max(1, round(p.ctrl.Ts / dt));
tv   = 0:dt:tEnd;
N    = numel(tv);

%% ---- Initial states ---------------------------------------------------
x = [ic.u; ic.w; ic.q; ic.theta; ic.h; ic.xe];
if isfield(ic, 'de'), de0 = ic.de; else, de0 = 0; end
% Five actuator states: the elevator servo is carried like every other
% actuator so that a trajectory cannot deflect it faster than a servo moves.
deltaRL0 = ic.delta;
if isfield(ic, 'deltaRL'), deltaRL0 = ic.deltaRL; end
z = [deltaRL0; ic.delta; ic.nFront; ic.nRear; de0];
s = [];

%% ---- Logs -------------------------------------------------------------
R.t      = tv;
R.timing = struct('integrationStep', dt, 'commandPeriod', p.ctrl.Ts, ...
                  'stepsPerCommand', nSub, 'commandMode', 'held');
R.x      = zeros(6, N);
R.z      = zeros(numel(z), N);
R.uCmd   = zeros(4, N);
R.uAct   = zeros(4, N);
R.V      = zeros(1, N);
R.alpha  = zeros(1, N);
R.alphaS = zeros(1, N);   % washed part of the wing (all zero with p.opt.washOn off)
R.VeqS   = zeros(1, N);   %   and the speed its angle is judged at, see vtolPlant3DOFG
R.gamma  = zeros(1, N);
R.hdot   = zeros(1, N);
R.Tf     = zeros(1, N);
R.Tr     = zeros(1, N);
R.Jf     = zeros(1, N);
R.Jr     = zeros(1, N);
R.margin = zeros(5, N);
R.satCmd = false(1, N);   % any actuator asked for something it cannot do
R.satJ   = false(1, N);
R.satRotor = false(1, N); % rotor speed over max, under the floor, or negative
R.satTilt  = false(1, N); % tilt angle clipped or its rate limiter active
R.satElev  = false(1, N); % elevator deflection clipped or its rate limited
% Flow through each rotor pair, for the VRS item (VRSCHECKG, 2026-10-07):
% along the shaft (+ = climbing along the thrust) and across the disc.
R.vAxF = zeros(1, N);   R.vAxR = zeros(1, N);
R.vInF = zeros(1, N);   R.vInR = zeros(1, N);

uCmd = zeros(4,1);
washOn = isfield(p.opt, 'washOn') && p.opt.washOn;
[pUp, pDn] = pitchLimG(p);             % pitch limits, nose up / nose down
p.opt.tiltLimiter = 'discrete';   % this loop steps it per tick, see below
tiltRateHit = false;
% Locked tilt servo (p.lag.tauTilt = 0, see LAGTAUG): the servo state is the
% rate-limited command, copied over at every tick below.
tiltLocked = isfield(p.lag, 'tauTilt') && ~isempty(p.lag.tauTilt) && p.lag.tauTilt == 0;
% Locked elevator (p.act.elevTau = 0, ELEVLOCKEDG): stepped per tick the same
% way - whole gap if the servo rate allows, otherwise rate x Ts - and held.
elevLocked  = elevLockedG(p);
elevRateHit = false;

for k = 1:N
    tk = tv(k);

    % ---- Controller / schedule, held at p.ctrl.Ts ----------------------
    if mod(k-1, nSub) == 0
        [uCmd, s] = inputFcn(tk, x, z, p, s);
        % The tilt rate limiter is a discrete block: one tick, whole gap if the
        % rate allows.  Stepping it here and holding it between ticks is what
        % the stock model does; integrating it as an ODE instead makes the
        % state trail the command and inflates the demanded rate by 1.58 (see
        % vtolLimitsG).
        [z(1), tiltRateHit] = tiltRateLimitStep(z(1), uCmd(3), p);
        if tiltLocked, z(2) = z(1); end
        if elevLocked, [z(5), elevRateHit] = elevRateLimitStep(z(5), uCmd(4), p); end
    end

    % ---- What the airframe actually receives ---------------------------
    [zdot, uAct, info] = vtolLimitsG(z, uCmd, p);
    [xdot, aux]        = vtolPlant3DOFG(x, uAct, p);

    % ---- Log ------------------------------------------------------------
    R.x(:,k)    = x;
    R.z(:,k)    = z;
    R.uCmd(:,k) = uCmd;
    R.uAct(:,k) = uAct;
    R.V(k)      = aux.V;
    R.alpha(k)  = aux.alpha;
    R.alphaS(k) = aux.alphaS;
    R.VeqS(k)   = aux.VeqS;
    R.hdot(k)   = xdot(5);
    R.gamma(k)  = atan2(xdot(5), max(xdot(6), 1e-9));
    R.Tf(k)     = aux.Tf;
    R.Tr(k)     = aux.Tr;
    R.Jf(k)     = aux.Jf;
    R.Jr(k)     = aux.Jr;
    R.vAxF(k)   = aux.vAxFront;   R.vAxR(k) = aux.vAxRear;
    R.vInF(k)   = aux.vInFront;   R.vInR(k) = aux.vInRear;

    [~,~,~,~,satF] = rotorThrustG(uAct(1), aux.vAxFront, p);
    [~,~,~,~,satR] = rotorThrustG(uAct(2), aux.vAxRear,  p);
    R.satCmd(k) = info.nSatHit || info.nNegative || ...
                  info.tiltSatHit || tiltRateHit || ...
                  info.elevSat || info.elevRateLimited || elevRateHit;
    % A rotor that is being switched off is not "using the CT fit outside its
    % range" - it is making no thrust worth the name.  Below p.rotor.nOffGate
    % the flag is not raised; the optimiser releases the matching path row at
    % the same speed, so plan and verdict agree on what off means.
    nGate = 0;
    if isfield(p.rotor, 'nOffGate'), nGate = p.rotor.nOffGate; end
    R.satJ(k)   = (satF.beyondJ && uAct(1) > nGate) || ...
                  (satR.beyondJ && uAct(2) > nGate);
    R.satRotor(k) = info.nSatHit || info.nNegative;
    R.satTilt(k)  = info.tiltSatHit || tiltRateHit;
    R.satElev(k)  = info.elevSat || info.elevRateLimited || elevRateHit;

    % Angle of attack is measured against the limit that actually applies at
    % this airspeed (ALPHACONSTRAINT, rule alphaPhase), which opens to 90 deg
    % near hover.  That is why there is no NaN here any more: atan2 of two
    % small numbers still swings to +-90 deg while the wing does nothing, but
    % the allowed angle has grown with it, so the margin stays near zero
    % instead of reading -6.  Each side of zero against its own limit
    % (ALPHAUSAGEG, 2026-10-07).
    mAlpha = 1 - alphaUsageG(aux.alpha, aux.V, p, '', alphaPhase);
    % The washed part of the wing has its own angle, judged at its own
    % equivalent speed; the row keeps whichever is closer to its limit.
    % BACK TRANSITION ONLY (2026-11-07): the forward transition stopped judging
    % the washed part on 2026-11-06 (report only, CHECKTRAJECTORYG), but this
    % row still carried it into '최소 제어 여유' (R6 tracked replay: -0.41 at
    % 30.3 s from -14.4 deg of washed angle; 0.114 without it).
    if washOn && strcmpi(alphaPhase, 'back')
        mAlpha = min(mAlpha, 1 - alphaUsageG(aux.alphaS, aux.VeqS, p, 'wash', alphaPhase));
    end

    % ROW 3 IS THE ELEVATOR, SO IT IS SCORED AGAINST THE ELEVATOR'S LIMIT.
    %   It used to divide by P.CTRL.MAXPITCH, which is the PITCH limit - two
    %   unrelated quantities tied together by nothing but the fact that both
    %   happened to be 10 deg.  VTOLLIMITSG had the same coupling and it was
    %   removed there on 2026-09-14 when P.ACT.ELEVMAX was given its own value;
    %   this copy was missed.  Nothing showed while the two stayed equal, but
    %   tightening the pitch limit alone (the ride-comfort sweep, 2026-09-24)
    %   made the elevator margin go negative for no physical reason and failed
    %   '최소 제어 여유' on a trajectory that was fine.
    %   With the stock numbers both are 10 deg, so EVERY EARLIER RESULT IS
    %   UNCHANGED - verified 2026-09-24 by re-scoring the 09-22 solution.
    deMax = p.ctrl.maxPitch;                      % pre-2026-09-14 fallback
    if isfield(p, 'act') && isfield(p.act, 'elevMax') && ~isempty(p.act.elevMax)
        deMax = p.act.elevMax;
    end

    % Pitch against the limit on ITS side (PITCHLIMG, nose up / nose down,
    % asymmetric since 2026-10-07; equal = |theta| / maxPitch as before).
    if x(4) >= 0, mPitch = x(4) / pUp; else, mPitch = -x(4) / pDn; end
    R.margin(:,k) = [ 1 - mPitch
                      mAlpha
                      1 - abs(uAct(4))  / max(deMax, eps)
                      1 - min(uAct(1), p.rotor.nMax) / p.rotor.nMax
                      1 - min(uAct(2), p.rotor.nMax) / p.rotor.nMax ];

    if k == N, break; end

    % ---- RK4 on plant and actuators together ----------------------------
    fx = @(xx, zz) vtolPlant3DOFG(xx, actuatorOutput(zz, uCmd, p), p);
    fz = @(zz)     vtolLimitsG(zz, uCmd, p);

    kx1 = fx(x,             z);                 kz1 = fz(z);
    kx2 = fx(x + 0.5*dt*kx1, z + 0.5*dt*kz1);   kz2 = fz(z + 0.5*dt*kz1);
    kx3 = fx(x + 0.5*dt*kx2, z + 0.5*dt*kz2);   kz3 = fz(z + 0.5*dt*kz2);
    kx4 = fx(x + dt*kx3,     z + dt*kz3);       kz4 = fz(z + dt*kz3);

    x = x + (dt/6)*(kx1 + 2*kx2 + 2*kx3 + kx4);
    z = z + (dt/6)*(kz1 + 2*kz2 + 2*kz3 + kz4);
end

R.summary = summarise(R, p);
end

%% ------------------------------------------------------------------------
function uAct = actuatorOutput(z, uCmd, p)
[~, uAct] = vtolLimitsG(z, uCmd, p);
end

%% ------------------------------------------------------------------------
function S = summarise(R, p)
%SUMMARISE  The numbers worth quoting, plus the labels read off afterwards.
dt = R.t(2) - R.t(1);

S.hStart   = R.x(5,1);
S.hEnd     = R.x(5,end);
S.dH       = S.hEnd - S.hStart;
S.hMin     = min(R.x(5,:));
S.hLoss    = S.hStart - S.hMin;
S.VEnd     = R.V(end);
S.VMax     = max(R.V);
S.xeEnd    = R.x(6,end);

S.pitchMax = max(abs(rad2deg(R.x(4,:))));
S.alphaMax = max(abs(rad2deg(R.alpha)));
S.qMax     = max(abs(rad2deg(R.x(3,:))));

worst         = min(R.margin, [], 1, 'omitnan');
S.marginMin   = min(worst, [], 'omitnan');
[~, iw]       = min(worst, [], 'omitnan');
S.marginMinAt = R.t(iw);
S.satCmdTime   = sum(R.satCmd)*dt;
S.satJTime     = sum(R.satJ)*dt;
S.satRotorTime = sum(R.satRotor)*dt;
S.satTiltTime  = sum(R.satTilt)*dt;
S.satElevTime  = sum(R.satElev)*dt;

% Vertical acceleration and jerk, for the ride-quality metrics added later.
az     = gradient(R.hdot, dt);
S.azMax   = max(abs(az));
S.jerkMax = max(abs(gradient(az, dt)));

% Labels read off the finished trajectory - NOT decisions made during the run.
i90 = find(rad2deg(R.z(2,:)) >= 89.5, 1);
if isempty(i90), S.tTilt90 = NaN; else, S.tTilt90 = R.t(i90); end
iRearOff = find(R.uAct(2,:) <= p.rotor.nMin + 1e-9, 1);
if isempty(iRearOff), S.tRearIdle = NaN; else, S.tRearIdle = R.t(iRearOff); end
end

%% ------------------------------------------------------------------------
function ic = hoverICCap(p, h0)
%HOVERICCAP  Standing hover: zero speed, level, tilt up, rotors balancing W
%   and the pitching moment (HOVERTRIMG).  Solved from the rotor model rather
%   than copied from the stock snapshot, so the run really starts from rest.

[nHoverF, nHoverR] = hoverTrimG(p);

ic = struct('u', 0, 'w', 0, 'q', 0, 'theta', 0, 'h', h0, 'xe', 0, ...
            'delta', 0, 'nFront', nHoverF, 'nRear', nHoverR, 'de', 0);
end
