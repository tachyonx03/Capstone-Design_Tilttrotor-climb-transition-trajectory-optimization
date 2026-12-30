function [zdot, uAct, info] = vtolLimitsG(z, uCmd, p)
%VTOLLIMITSG  Actuator saturation, rate limiting and first-order lags.
%
%   [zdot, uAct, info] = VTOLLIMITSG(z, uCmd, p) turns raw scheduler commands
%   into what the airframe actually sees, and returns the derivative of the
%   actuator states so that the caller can integrate them alongside the plant.
%
%   Actuator state
%       z = [deltaRL; deltaAct; nFMeas; nRMeas]           four-state form
%       z = [deltaRL; deltaAct; nFMeas; nRMeas; deAct]    five-state form
%           deltaRL   tilt command after saturation and rate limiting  [rad]
%           deltaAct  tilt angle after the servo lag                   [rad]
%           nFMeas    front rotor speed after the lag                  [rev/s]
%           nRMeas    rear  rotor speed after the lag                  [rev/s]
%           deAct     elevator deflection after its servo              [rad]
%
%   The elevator servo only exists in the five-state form.  With four states
%   the elevator command reaches the airframe instantly, which is what the
%   stock model does and what the V1-V4 checks assume.  Trajectory work uses
%   the five-state form so the optimiser cannot deflect the surface faster
%   than a servo can move: without it, a free elevator is an actuator with
%   infinite bandwidth and the solver will use it as one.
%
%   Elevator limits (defaults applied when the fields are absent)
%       p.act.elevMax   deflection limit   [rad]    default p.ctrl.maxPitch
%       p.act.elevRate  slew limit         [rad/s]  default 200 deg/s
%       p.act.elevTau   first-order lag    [s]      default p.lag.tau (0.1)
%                                                   0 = locked to the command
%                                                   (ELEVLOCKEDG, 2026-10-07)
%   The rate and lag values are placeholders until the servo on the real
%   aircraft is known; the stock Simulink model has no control-surface servo
%   at all, so there is nothing to copy from it.
%
%   Command
%       uCmd = [nFCmd; nRCmd; deltaCmd]         elevator taken as 0, or
%       uCmd = [nFCmd; nRCmd; deltaCmd; deCmd]  elevator commanded explicitly
%
%   Output to the plant
%       uAct = [nFront; nRear; deltaAct; de]    <- FOUR entries, the exact
%                                                  input vector vtolPlant3DOFG
%                                                  expects.  It used to return
%                                                  three, so every run loop had
%                                                  to append the elevator by
%                                                  hand and they disagreed about
%                                                  which rotor speed to use.
%
%   Signal order copied from the stock model:
%       deltaCmd -> Saturation [0, pi/2]        Tilt Scheduler/Saturation
%                -> Rate Limiter 15 deg/s       Tilt Scheduler/Rate Limiter2
%                -> 1/(0.1 s + 1)               Propulsion/Tilt Servo Dynamics
%                -> builds RotorDirection, so this lag IS in the force path
%       nCmd     -> [minPWM, 1] clamp           inside rotorThrustG -> THRUST
%                -> 1/(0.1 s + 1)               Propulsion/Transfer Fcn..Fcn3
%                                               -> RotorParameters.w only
%
%   WHICH ROTOR SPEED REACHES THE THRUST MODEL  (p.opt.thrustUsesLaggedRotor)
%
%   false (default, stock reproduction)
%       The four propeller transfer functions sit on the w OUTPUT of the
%       PropellerDynamics model reference, not on its N input, so thrust
%       responds to the throttle command immediately and the lag only delays
%       the REPORTED rotor speed.  Verified on the stock log: reported w
%       matches lag(saturate(command)) to within 0.35 rev/s while the raw
%       saturated command differs by up to 104 rev/s.
%
%   true (physical build - use this for capstone design work)
%       The lagged states z(3:4) reach the thrust model, i.e. the motor takes
%       0.1 s to reach a new speed.  Costs about 3 m of extra altitude over a
%       forward transition because the rotors spin up 0.1 s late while the
%       aircraft is losing vertical thrust.
%
%   Until 2026-09-10 both conventions were live at once: this function exported
%   the unlagged command while V4_hoverCheckG wired z(3:4) into the plant.
%   One switch now decides it for every run loop.
%
%   Full stop of the lift rotors is allowed when p.rotor.allowStop is true; the
%   clamp then runs down to 0 instead of nMin.  See rotorThrustG.
%
%   info fields
%       deltaSat / rateWanted / rateUsed / rateLimited / tiltSatHit
%       nFSat / nRSat / nSatHit          as before
%       nOverMax / nUnderMin / nNegative rotor command saturation, recorded so
%                                        that a run loop can report how long a
%                                        trajectory leaned on a command the
%                                        hardware cannot execute
%
%   See also VTOLPARAMSCAP, VTOLPLANT3DOFG, ROTORTHRUSTG.

deltaRL  = z(1);
deltaAct = z(2);
nFMeas   = z(3);
nRMeas   = z(4);

nFCmd    = uCmd(1);
nRCmd    = uCmd(2);
deltaCmd = uCmd(3);
if numel(uCmd) >= 4
    de = uCmd(4);
else
    de = 0;
end

%% ---- Tilt command: saturate, then rate limit --------------------------
deltaSat = min(max(deltaCmd, 0), p.sched.tiltFinal);

% Simulink's rate limiter closes the whole gap inside one controller tick when
% the required rate is within the limit, so under the limit it tracks the
% command exactly.  Writing that as the ODE below instead only closes 1 - 1/e
% = 63 % of the gap per tick, so the state always trails a slewing command and
% the rate it asks for comes out 1/(1 - 1/e) = 1.58 times the real slew rate -
% the limiter then clips at 9.5 deg/s of true command slew instead of 15, i.e.
% the model quietly derates the servo by 37 %.  Measured: a plan slewing at
% 9.745 deg/s produced a demand of 15.425 deg/s and was clipped.
%
% Runners therefore step this state once per tick with TILTRATELIMITSTEP and
% set p.opt.tiltLimiter = 'discrete', which reproduces the block exactly.
%
% A third mode, 'bypass', drops the limiter from the model altogether: the
% servo lag is driven by the saturated command and there is no limiter state
% to approximate.  That is the one for collocation, which cannot resolve a
% 0.005 s state anyway and imposes the slew limit on the command directly
% (OPTTRANSITIONG/RATELIMITS).  Under 'continuous' that same limit had to be
% written against the lagging state, which cost the servo 37 % of its rate: a
% plan slewing at only 9.84 deg/s already sat exactly on the constraint.
tiltMode = 'continuous';
if isfield(p, 'opt') && isfield(p.opt, 'tiltLimiter') && ~isempty(p.opt.tiltLimiter)
    tiltMode = p.opt.tiltLimiter;
end

rateWanted = (deltaSat - deltaRL) / p.ctrl.Ts;
rateUsed   = min(max(rateWanted, -p.sched.tiltRate), p.sched.tiltRate);
servoIn    = deltaRL;
switch tiltMode
    case 'discrete'
        rateUsed = 0;        % held between ticks, stepped by the runner
    case 'bypass'
        rateUsed   = 0;      % there is no limiter state in this form
        rateWanted = 0;      % and therefore nothing being rate limited
        servoIn    = deltaSat;
    case 'continuous'
        % rateUsed as computed above
    otherwise
        error('vtolLimitsG:tiltLimiter', ...
              'p.opt.tiltLimiter must be continuous, discrete or bypass.');
end

%% ---- Rotor command limits --------------------------------------------
if isfield(p.rotor, 'allowStop') && p.rotor.allowStop
    nFloor = 0;
else
    nFloor = p.rotor.nMin;
end

nFSatCmd = min(max(nFCmd, nFloor), p.rotor.nMax);
nRSatCmd = min(max(nRCmd, nFloor), p.rotor.nMax);

%% ---- First-order lags -------------------------------------------------
tau = p.lag.tau;
% LOCKED TILT (p.lag.tauTilt = 0, Gravity V1 since 2026-10-07): the servo state
% IS the rate-limited command, no lag.  Its derivative is then the limiter's
% own: RUNSIM3DOFG copies z(1) into z(2) at every tick ('discrete', rate 0
% between ticks), 'continuous' moves both together, and under 'bypass' the
% plan's lag rows already hold state = command, so the value is not used.
% Without the field the tilt lags with p.lag.tau as before (stock aircraft).
tiltLocked = isfield(p.lag, 'tauTilt') && ~isempty(p.lag.tauTilt) && p.lag.tauTilt == 0;
if tiltLocked
    tiltDot = rateUsed;
else
    tauTilt = tau;
    if isfield(p.lag, 'tauTilt') && ~isempty(p.lag.tauTilt), tauTilt = p.lag.tauTilt; end
    tiltDot = (servoIn - deltaAct) / tauTilt;
end
% The rotor lags act on the saturated command, matching where the stock puts
% them: after the clamp inside PropellerDynamics, on the reported speed.
zdot = [ rateUsed
         tiltDot
         (nFSatCmd - nFMeas  ) / tau
         (nRSatCmd - nRMeas  ) / tau ];

%% ---- Elevator servo (five-state form only) ---------------------------
% LOCKED ELEVATOR (p.act.elevTau = 0, Gravity V1 since 2026-10-07): the state
% IS the rate-limited command, no lag - the tilt's rule (see above).  The state
% itself is the limiter: 'continuous' closes the gap within one tick under the
% rate limit, 'discrete' holds it between ticks (RUNSIM3DOFG steps it), and
% under 'bypass' the plan's lag rows already hold state = command.
hasElevServo = numel(z) >= 5;
if hasElevServo
    [deMax, deRate, deTau] = elevatorLimits(p);
    deAct    = z(5);
    deSat    = min(max(de, -deMax), deMax);
    if elevLockedG(p)
        deWanted = (deSat - deAct) / p.ctrl.Ts;
        deUsed   = min(max(deWanted, -deRate), deRate);
        if ~strcmp(tiltMode, 'continuous')
            deUsed   = 0;
            deWanted = 0;    % 'discrete': RUNSIM3DOFG reports its own clip
        end
    else
        deWanted = (deSat - deAct) / deTau;
        deUsed   = min(max(deWanted, -deRate), deRate);
    end
    zdot(5)  = deUsed;
    dePlant  = deAct;
else
    deSat   = de;
    dePlant = de;
end

%% ---- What the plant sees ---------------------------------------------
if isfield(p.opt, 'thrustUsesLaggedRotor') && p.opt.thrustUsesLaggedRotor
    nFPlant = nFMeas;      % motor dynamics in the force path
    nRPlant = nRMeas;
else
    nFPlant = nFCmd;       % stock: thrust follows the command immediately
    nRPlant = nRCmd;       % (clamping still happens inside rotorThrustG)
end

uAct = [nFPlant; nRPlant; deltaAct; dePlant];

if nargout > 2
    [deMax, deRate] = elevatorLimits(p);
    info = struct( ...
        'deltaSat',    deltaSat, ...
        'rateWanted',  rateWanted, ...
        'rateUsed',    rateUsed, ...
        'rateLimited', abs(rateWanted) > p.sched.tiltRate, ...
        'tiltSatHit',  deltaCmd < 0 || deltaCmd > p.sched.tiltFinal, ...
        'nFSat',       nFSatCmd, ...
        'nRSat',       nRSatCmd, ...
        'nOverMax',    nFCmd > p.rotor.nMax || nRCmd > p.rotor.nMax, ...
        'nUnderMin',   nFCmd < nFloor || nRCmd < nFloor, ...
        'nNegative',   nFCmd < 0 || nRCmd < 0, ...
        'nFloor',      nFloor, ...
        'elevServo',   hasElevServo, ...
        'elevSat',     abs(de) > deMax, ...
        'elevSatCmd',  deSat);
    if hasElevServo
        info.elevRateLimited = abs(deWanted) > deRate;
    else
        info.elevRateLimited = false;
    end
    info.nSatHit = info.nOverMax || info.nUnderMin;
end
end

%% ------------------------------------------------------------------------
function [deMax, deRate, deTau] = elevatorLimits(p)
%ELEVATORLIMITS  Placeholder servo limits until the real servo is specified.
if isfield(p, 'act') && isfield(p.act, 'elevMax')
    deMax = p.act.elevMax;
else
    deMax = p.ctrl.maxPitch;            % same 10 deg used in the trim sweeps
end
if isfield(p, 'act') && isfield(p.act, 'elevRate')
    deRate = p.act.elevRate;
else
    deRate = deg2rad(200);
end
if isfield(p, 'act') && isfield(p.act, 'elevTau')
    deTau = p.act.elevTau;
else
    deTau = p.lag.tau;
end
end

