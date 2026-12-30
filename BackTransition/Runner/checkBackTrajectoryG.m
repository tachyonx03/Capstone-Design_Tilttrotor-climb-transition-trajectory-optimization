function [pass, report] = checkBackTrajectoryG(R, p, spec)
%CHECKBACKTRAJECTORYG  Pass/fail judgement for a back transition run.
%
%   [pass, report] = CHECKBACKTRAJECTORYG(R, p, spec) grades the log R
%   produced by runSim3DOFG and returns a logical pass plus a per-item
%   report.  The run is expected to END IN A STANDING HOVER.
%
%   COPIED FROM CHECKTRAJECTORYG ON 2026-09-25 (the version before the 09-24
%   azMax item), and now separate.  What differs:
%       terminal target   speed 0, tilt 0, altitude change dH (default -30 m,
%                         the mirror of the forward +30 m climb)
%       '종단 뒷로터'      removed.  Forward cruise needs the rear rotors OFF; a
%                         hover cannot be held without them, and the terminal
%                         acceleration items below already fail if they are
%                         not carrying their share
%       path items        unchanged - the limits are the aircraft's, not the
%                         direction's
%   '경로 수직가속도' and '경로 저크' were carried over from the forward judge on
%   2026-09-27, together with the optimiser's comfort rows.  Both read their
%   limit off p.ctrl and are simply absent when none was imposed, so every run
%   made before that date re-grades exactly as it did.
%
%   WHY THIS IS A SEPARATE FUNCTION
%   Finishing the run means nothing: the baseline ramp case ran all 15 s and
%   ended 32 m below where it started.  The run loop records, this function
%   judges, and it returns the verdict instead of only printing it so that an
%   optimiser or a batch sweep can act on it.
%
%   spec (optional; defaultSpec below fills anything missing)
%       .Vend, .dH, .tiltEnd            target END speed (0) / altitude change
%                                       (DESIGNSPECG back.dH) / tilt (0)
%       .tolV, .tolHdot, .tolH          terminal tolerances
%       .tolTheta, .tolQ                terminal attitude tolerances
%       .tolAccel, .tolQdot             terminal steadiness ("can it continue?")
%       .pitchMax, .pitchDown, .elevMax path limits (pitch nose up / nose down)
%       .marginMin                      required margin left on every limit
%       .satAllow, .satJAllow           allowed saturation / out-of-range time
%
%   The terminal test deliberately checks the DERIVATIVES as well.  Passing
%   through zero speed is not a hover if the aircraft is still accelerating
%   (it would drift off backwards) or pitching at that instant.
%
%   report.items is a struct array: name, value, limit, pass, note.
%
%   See also RUNSIM3DOFG, VTOLPLANT3DOFG, OPTBACKTRANSITIONG.

if nargin < 3 || isempty(spec), spec = struct(); end
spec = defaultSpec(spec, p);

dt   = R.t(2) - R.t(1);
kEnd = numel(R.t);
items = struct('name', {}, 'value', {}, 'limit', {}, 'pass', {}, 'note', {});

%% ---- Terminal state ---------------------------------------------------
xEnd = R.x(:, kEnd);
uEnd = R.uAct(:, kEnd);
[xdEnd, auxEnd] = vtolPlant3DOFG(xEnd, uEnd, p);

% TOUCHDOWN (2026-10-12, p.ctrl.touchdownSink from OPTBACKTRANSITIONG): the
% run ends ON the ground still sinking.  The speed item then reads the
% HORIZONTAL ground speed (the airspeed holds the sink) and the climb-rate item
% is centred on -touchdownSink.  Without it, both are as before (hover).
if spec.touchdownSink > 0
    items(end+1) = item('종단 속도',  abs(xdEnd(6)),          spec.Vend, spec.tolV,      'm/s');
    items(end).note = [items(end).note ' (수평, 접지)'];
    items(end+1) = item('종단 상승속도', xdEnd(5),            -spec.touchdownSink, spec.tolHdot, 'm/s');
else
    items(end+1) = item('종단 속도',      auxEnd.V,           spec.Vend, spec.tolV,      'm/s');
    items(end+1) = item('종단 상승속도',  xdEnd(5),           0,         spec.tolHdot,   'm/s');
end
items(end+1) = item('종단 고도변화',  xEnd(5) - R.x(5,1),     spec.dH,   spec.tolH,      'm');
items(end+1) = item('종단 피치각속도', rad2deg(xEnd(3)),      0,         spec.tolQ,      'deg/s');
items(end+1) = item('종단 틸트',      rad2deg(R.z(2,kEnd)),   spec.tiltEnd, spec.tolTilt,'deg');

% Steadiness: could the aircraft keep flying like this?
%   ub and wb lie along axes that rotate with the aircraft, so ub_dot = 0 and
%   wb_dot = 0 only say the aircraft has stopped accelerating relative to its
%   own rotating axes.  What "still flying level" means is that the velocity
%   seen from the GROUND has stopped changing.  With xdEnd(5) = h_dot and
%   xdEnd(6) = xe_dot,
%       h_ddot  = ub_dot sin(th) - wb_dot cos(th) + q xe_dot
%       xe_ddot = ub_dot cos(th) + wb_dot sin(th) - q h_dot
%   The old body-frame pair passed the 2026-09-15 solution at +0.1005 and
%   +0.1008 against 0.2, while the ground-frame vertical acceleration was
%   -0.3237 m/s^2 - the aircraft was still pitching at -0.995 deg/s at 13 m/s,
%   and the q terms above are precisely what the body-frame pair cannot see.
sth = sin(xEnd(4));   cth = cos(xEnd(4));
hddEnd  = xdEnd(1)*sth - xdEnd(2)*cth + xEnd(3)*xdEnd(6);
xeddEnd = xdEnd(1)*cth + xdEnd(2)*sth - xEnd(3)*xdEnd(5);
items(end+1) = item('종단 전방가속도', xeddEnd, 0, spec.tolAccel, 'm/s^2');
items(end+1) = item('종단 상하가속도', hddEnd,  0, spec.tolAccel, 'm/s^2');
items(end+1) = item('종단 피치가속도', rad2deg(xdEnd(3)), 0, spec.tolQdot, 'deg/s^2');

%% ---- Path limits ------------------------------------------------------
% Pitch: nose up against spec.pitchMax, nose down against spec.pitchDown
% (PITCHLIMG, asymmetric since 2026-10-07).
pitchDeg = rad2deg(R.x(4,:));
items(end+1) = limitItem('경로 최대 피치', max(pitchDeg), spec.pitchMax, 'deg', R.t, pitchDeg);
items(end+1) = limitItem('경로 최대 기수숙임', max(-pitchDeg), spec.pitchDown, 'deg', R.t, -pitchDeg);

% Airspeed ceiling (2026-10-07), every sample - the forward judge's item.
items(end+1) = limitItem('경로 최고 대기속도', max(R.V), spec.Vmax, 'm/s', R.t, R.V);
% Horizontal distance from the LANDING point (2026-10-07 evening, the forward
% item mirrored): the end of the replay is where it set down.
xeToLand = abs(R.x(6,end) - R.x(6,:));
items(end+1) = limitItem('경로 수평거리', max(xeToLand), spec.xMax, 'm', R.t, xeToLand);

% Angle of attack against the speed-dependent limit, judged at EVERY sample.
% There is no "not judged below 6 m/s" band any more: that band is what let
% -16.58 deg at 4.0006 m/s through.  ALPHACONSTRAINT is the same function the
% optimiser constrains, so a trajectory cannot pass here and fail there.
% Rule: no stall in the back transition either - the same whole-wing
% rule as the forward transition (+10 / -4 deg from 4.0 m/s).
% Each side against its own limit (ALPHAUSAGEG, 2026-10-07).
usage      = alphaUsageG(R.alpha, R.V, p, '', 'back');     % 1.0 = exactly on the limit
[uMax, iA] = max(usage);
alphaDeg   = rad2deg(R.alpha(iA));
items(end+1) = struct('name', '경로 받음각/허용각', 'value', uMax, 'limit', 1.0, ...
    'pass', uMax <= 1.0, ...
    'note', sprintf('최대 t = %.2f s, 받음각 %.2f / 허용 %.2f deg (V = %.2f m/s)', ...
                    R.t(iA), alphaDeg, abs(alphaDeg)/uMax, R.V(iA)));

% The washed part of the wing (p.opt.washOn): NOT a pass/fail item since
% 2026-11-06 (user decision), the same two REPORT-ONLY items as the forward judge
% (CHECKTRAJECTORYG has the reasons).  The optimiser has no washed rows either.
if isfield(p.opt, 'washOn') && p.opt.washOn
    [aSmin, iS] = min(R.alphaS);
    items(end+1) = struct('name', '후류받음각 (보고만)', 'value', rad2deg(aSmin), 'limit', NaN, ...
        'pass', true, ...
        'note', sprintf('deg, 가장 음 t = %.2f s (등가속도 %.2f m/s), 합격 판정 안 함', ...
                        R.t(iS), R.VeqS(iS)));
    kS = 1:max(1, round(0.01/dt)):kEnd;
    W1 = washReserveG(R.x(:, kS), R.uAct(:, kS), p);          % 하드웨어 상한
    W9 = washReserveG(R.x(:, kS), R.uAct(:, kS), p, 0.9);     % 계획 상한 (최대의 90 %)
    [e1, i1] = min(W1.e);
    if isfinite(e1)
        note = sprintf(['%%, 하향력이 이만큼 더 세도 버팀 (하드웨어 상한). 최소 t = %.2f s, ' ...
                        '틸트 %.0f deg, 하향력 무게의 %.0f %%. 계획 상한 기준 %.0f %%'], ...
                       R.t(kS(i1)), rad2deg(R.uAct(3, kS(i1))), 100*W1.dn(i1), 100*min(W9.e));
    else
        note = '후류 하향력 없음';
    end
    items(end+1) = struct('name', '후류 눌림 버팀 (보고만)', 'value', 100*e1, 'limit', NaN, ...
        'pass', true, 'note', note);
end

nMaxRPM = max(max(R.uAct(1:2,:)))*60;
items(end+1) = limitItem('경로 최대 회전수', nMaxRPM, p.rotor.nMax*60, 'RPM', R.t, max(R.uAct(1:2,:))*60);

elevDeg = abs(rad2deg(R.uAct(4,:)));
items(end+1) = limitItem('경로 최대 엘리베이터', max(elevDeg), spec.elevMax, 'deg', R.t, elevDeg);

% VRS (2026-10-07): judged here, not planned (VRSCHECKG).  The back
% transition ends in a hover and sinks on the way: this is where it matters.
items(end+1) = vrsItem(R, p, spec);

% LANDING SINK (2026-10-12): sink against SINKALLOWG at every sample, only
% where its airspeed gate is on (rotor-borne flight).  The plan rows hold
% factor x this allowance at nodes and midpoints; the judge holds the
% allowance itself.  No profile on the aircraft -> no item.
if isfield(p.ctrl, 'sinkProfile') && ~isempty(p.ctrl.sinkProfile)
    sp    = p.ctrl.sinkProfile;
    hdot  = R.x(1,:).*sin(R.x(4,:)) - R.x(2,:).*cos(R.x(4,:));
    hAGL  = R.x(5,:) - sp.hGround;
    [vCap, gS] = sinkAllowG(hAGL, R.V, sp);
    useS  = gS .* max(-hdot, 0) ./ vCap;
    [uMaxD, iD] = max(useS);
    items(end+1) = struct('name', '경로 하강속도/허용', 'value', uMaxD, 'limit', 1.0, ...
        'pass', uMaxD <= 1.0, ...
        'note', sprintf('최대 t = %.2f s, 하강 %.2f / 허용 %.2f m/s (지면 위 %.2f m, V %.2f m/s)', ...
                        R.t(iD), -hdot(iD), vCap(iD), hAGL(iD), R.V(iD)));
end

%% ---- Rotor speed rate --------------------------------------------------
%   ADDED 2026-09-22.  The optimiser gained a bound on how fast the rotors may
%   spin up and down, and nothing here measured it - so a plan could satisfy
%   the constraint on paper and be graded PASS after breaking it in replay.
%
%   WHY THE TWO ARE NOT THE SAME SIGNAL
%   The optimiser bounds the rate AT THE NODES and joins commands with straight
%   lines.  The replay updates the command every p.ctrl.Ts and HOLDS it in
%   between, so right after each update the command sits further ahead of the
%   rotor than the straight line ever did, and the rate spikes there.  Bounding
%   the nodes does not bound the replay.  This item measures the replay.
%
%   WHAT IS MEASURED
%   For a first-order motor the rate IS (saturated command - state)/tau, the
%   same expression VTOLLIMITSG integrates, so this is the rate the aircraft
%   actually saw - not a finite difference of the log.  The command is
%   saturated the same way VTOLLIMITSG saturates it, otherwise a clipped
%   command would be reported as a rate the motor was never asked for.
%
%   NO LIMIT SET -> NO ITEM.  A run made before these fields existed, or one
%   deliberately left unconstrained, gets no row rather than a fake PASS.
[rAccLim, rDecLim] = rotorRateLimits(p);
if isfinite(rAccLim) || isfinite(rDecLim)
    if isfield(p.rotor, 'allowStop') && p.rotor.allowStop
        nFloor = 0;
    else
        nFloor = p.rotor.nMin;
    end
    nCmdSat = min(max(R.uCmd(1:2,:), nFloor), p.rotor.nMax);
    nRate   = (nCmdSat - R.z(3:4,:)) / p.lag.tau;      % 2 x N, rev/s^2
                                                       % z = [tiltRL tilt nF nR de]
    if isfinite(rAccLim)
        items(end+1) = rateItem('경로 로터 가속', nRate, rAccLim, R.t, +1);
    end
    if isfinite(rDecLim)
        items(end+1) = rateItem('경로 로터 감속', nRate, rDecLim, R.t, -1);
    end
end

%% ---- Ride comfort : vertical acceleration and jerk along the whole path -
%   Carried over from CHECKTRAJECTORYG on 2026-09-27.  The terminal item
%   (종단 상하가속도) looks at the last instant only, so a trajectory could heave
%   as hard as it liked in the middle and still pass.  The optimiser's rows
%   bound the PLAN; these measure the replay, and they are the arbiter.
%   No limit means NO ITEM, never a free PASS.
azLim = azLimit(p);
if isfinite(azLim)
    azAll = groundVertAccel(R, p);
    items(end+1) = limitItem('경로 수직가속도', max(abs(azAll)), azLim, ...
                             'm/s^2', R.t, abs(azAll));
end
%   The optimiser's jerk secant is a MEAN over half an interval; forward, a
%   full-interval secant under-read the flown jerk by about a quarter.  Quote
%   this number, with its window, not the plan's.
jLim = jerkLimit(p);
if isfinite(jLim)
    [jAll, jWin] = groundJerk(R, p);
    items(end+1) = limitItem('경로 저크', max(abs(jAll)), jLim, ...
                             'm/s^3', R.t, abs(jAll));
    items(end).note = sprintf('%s, %.0f ms window', items(end).note, jWin*1000);
end

%% ---- Margin and saturation -------------------------------------------
worstMargin  = min(R.margin, [], 1, 'omitnan');
[mMin, iMin] = min(worstMargin, [], 'omitnan');
if isempty(mMin) || isnan(mMin), mMin = 1; iMin = 1; end
items(end+1) = struct('name', '최소 제어 여유', 'value', mMin, 'limit', spec.marginMin, ...
    'pass', mMin >= spec.marginMin, ...
    'note', sprintf('t = %.2f s', R.t(iMin)));

satT = sum(R.satCmd)*dt;
items(end+1) = struct('name', '명령 포화 시간', 'value', satT, 'limit', spec.satAllow, ...
    'pass', satT <= spec.satAllow, 'note', satBreakdown(R, dt));

satJT = sum(R.satJ)*dt;
items(end+1) = struct('name', '로터 사용범위 이탈', 'value', satJT, 'limit', spec.satJAllow, ...
    'pass', satJT <= spec.satJAllow, 'note', 's');

%% ---- Verdict ----------------------------------------------------------
pass = all([items.pass]);
report = struct('pass', pass, 'items', items, 'spec', spec);

fprintf('\n=== checkBackTrajectoryG ===\n');
fprintf('%-26s %12s %12s %6s  %s\n', 'item', 'value', 'limit', 'ok', 'note');
for k = 1:numel(items)
    if items(k).pass, tag = 'PASS'; else, tag = 'FAIL'; end
    fprintf('%-26s %12.4g %12.4g %6s  %s\n', ...
        items(k).name, items(k).value, items(k).limit, tag, items(k).note);
end
if pass
    fprintf('=== 판정 : PASS ===\n\n');
else
    bad = {items(~[items.pass]).name};
    fprintf('=== 판정 : FAIL (%s) ===\n\n', strjoin(bad, ', '));
end
end

%% ------------------------------------------------------------------------
function a = azLimit(p)
%AZLIMIT  Ride-comfort vertical acceleration limit, Inf when none was imposed.
%   Read off the aircraft, not off the spec: a limit that lives only in the
%   optimiser's PROB comes back missing when a saved run is re-graded later.
a = Inf;
if isfield(p, 'ctrl') && isfield(p.ctrl, 'azMax') && ~isempty(p.ctrl.azMax)
    a = p.ctrl.azMax;
end
end

function j = jerkLimit(p)
%JERKLIMIT  Ride-comfort jerk limit, Inf when none was imposed.  Same contract
%   as AZLIMIT.
j = Inf;
if isfield(p, 'ctrl') && isfield(p.ctrl, 'jerkMax') && ~isempty(p.ctrl.jerkMax)
    j = p.ctrl.jerkMax;
end
end

function [j, win] = groundJerk(R, p, win)
%GROUNDJERK  Rate of change of the vertical acceleration, by a moving
%   least-squares slope over a window.
%
%   A SLOPE NEEDS A WINDOW, AND THE ANSWER DEPENDS ON IT.  Commands are held
%   for 5 ms while the log steps at 1 ms, so a two-point derivative can read
%   the staircase instead of the flight (03_폐기목록 F5).  Swept forward on the
%   A solution of 2026-09-25, the peak was flat from 7 ms to 100 ms and fell
%   past 0.2 s; 50 ms sits in the middle of the flat part.  Re-check that on
%   a back-transition solution before trusting the window here.
%
%   Report the window with the number.  A jerk quoted without one is not a
%   measurement.
if nargin < 3 || isempty(win), win = 0.05; end
az = groundVertAccel(R, p);
dt = R.t(2) - R.t(1);
m  = max(3, 2*round(0.5*win/dt) + 1);        % odd, so the fit is centred
win = m*dt;
hw = (m-1)/2;
n  = numel(az);
j = zeros(1, n);
for k = 1:n
    a = max(1, k-hw);   b = min(n, k+hw);     % clipped at the two ends
    seg = az(a:b).';
    ts  = ((a:b) - k).'*dt;
    j(k) = (ts.' * (seg - mean(seg))) / max(sum(ts.^2), eps);
end
end

function az = groundVertAccel(R, p)
%GROUNDVERTACCEL  Vertical acceleration against the ground at every sample,
%   from the equations of motion:
%       h_ddot = ub_dot sin(th) - wb_dot cos(th) + q xe_dot
%   NOT BY DIFFERENTIATING R.hdot: the held commands make that a staircase
%   and the derivative reads high (03_폐기목록 F5).
n  = numel(R.t);
az = zeros(1, n);
for k = 1:n
    xd    = vtolPlant3DOFG(R.x(:,k), R.uAct(:,k), p);
    az(k) = xd(1)*sin(R.x(4,k)) - xd(2)*cos(R.x(4,k)) + R.x(3,k)*xd(6);
end
end

function s = item(name, value, target, tol, unit)
%ITEM  Terminal check: |value - target| must stay inside tol.
s = struct('name', name, 'value', value, 'limit', tol, ...
           'pass', abs(value - target) <= tol, ...
           'note', sprintf('목표 %.4g %s', target, unit));
end

function s = limitItem(name, value, lim, unit, tvec, series)
%LIMITITEM  Path check: the whole run must stay under lim.
[~, i] = max(series);
s = struct('name', name, 'value', value, 'limit', lim, 'pass', value <= lim, ...
           'note', sprintf('%s, 최대 t = %.2f s', unit, tvec(i)));
end

function s = vrsItem(R, p, spec)
%VRSITEM  Worst sink-to-v_h ratio at low edgewise speed, see VRSCHECKG.
%   Same item as CHECKTRAJECTORYG's.
v = vrsCheckG(R, p, spec);
if v.value > 0
    note = sprintf('%s로터, t = %.2f s, 하강 %.2f / v_h %.2f m/s', v.who, v.t, v.sink, v.vh);
else
    note = '저속 하강 구간 없음';
end
s = struct('name', '경로 VRS 하강비', 'value', v.value, 'limit', spec.vrsDescent, ...
           'pass', v.value <= spec.vrsDescent, 'note', note);
end

function txt = satBreakdown(R, dt)
txt = sprintf('로터 %.2f / 틸트 %.2f / 엘베 %.2f s', ...
    sum(R.satRotor)*dt, sum(R.satTilt)*dt, sum(R.satElev)*dt);
end

%% ------------------------------------------------------------------------
function s = rateItem(name, nRate, lim, tvec, sgn)
%RATEITEM  Worst rotor spin-up (sgn +1) or spin-down (sgn -1) against its limit.
%   Reports the magnitude, names which rotor and when, so a FAIL points at
%   something instead of just being red.
v          = sgn * nRate;                    % now "how fast in this direction"
[perRotor, iT] = max(v, [], 2);              % worst instant for each rotor
[worst, iR]    = max(perRotor);
worst = max(worst, 0);                       % never asked for -> 0, not negative
if iR == 1, who = '앞'; else, who = '뒤'; end
s = struct('name', name, 'value', worst, 'limit', lim, 'pass', worst <= lim, ...
           'note', sprintf('rev/s^2, %s로터, 최대 t = %.2f s', who, tvec(iT(iR))));
end

%% ------------------------------------------------------------------------
function [rAcc, rDec] = rotorRateLimits(p)
%ROTORRATELIMITS  The rotor rate limits the run was made under, or Inf.
%   Read from the aircraft struct, which is where OPTTRANSITIONG now records
%   the limits it actually applied.  Inf means no limit was imposed.
rAcc = Inf;  rDec = Inf;
if isfield(p, 'act')
    if isfield(p.act, 'rotorRateAcc') && ~isempty(p.act.rotorRateAcc)
        rAcc = p.act.rotorRateAcc;
    end
    if isfield(p.act, 'rotorRateDec') && ~isempty(p.act.rotorRateDec)
        rDec = p.act.rotorRateDec;
    end
end
end

%% ------------------------------------------------------------------------
function m = elevLimit(p)
%ELEVLIMIT  The elevator's own deflection limit, from the aircraft.
if isfield(p, 'act') && isfield(p.act, 'elevMax')
    m = p.act.elevMax;
else
    m = p.ctrl.maxPitch;      % old fallback, kept so pre-2026-09-14 runs load
end
end

function spec = defaultSpec(spec, p)
%DEFAULTSPEC  Hover at the end.  Tolerances are the forward judge's, read from
%   the same place (DESIGNSPECG, since 2026-09-27); the mission is the back
%   one, aircraft limits come from p.
ds = designSpecG();
d = rmfield(ds.judge, 'nRearEnd');     % no rear-rotor-off item here, see header
d.Vend     = 0;                                   % m/s   호버 = 정지
d.dH       = ds.back.dH;                          % m     하강 역천이 (천이 상승의 짝)
d.tiltEnd  = 0;                                   % deg   축이 수직
[pUp, pDn] = pitchLimG(p);
d.pitchMax  = rad2deg(pUp);                       % deg   nose up   (PITCHLIMG)
d.pitchDown = rad2deg(pDn);                       % deg   nose down (2026-10-07)
d.elevMax  = rad2deg(elevLimit(p));               % the servo's own limit, not a copy
d.Vmax     = ds.Vmax;                             % m/s   airspeed ceiling (2026-10-07)
d.xMax     = ds.back.xMax;                        % m     distance from the landing point (역천이 전용 2026-11-09)
d.touchdownSink = 0;                              % m/s   0 = hover at the end (as before)
if isfield(p.ctrl, 'touchdownSink') && ~isempty(p.ctrl.touchdownSink)
    d.touchdownSink = p.ctrl.touchdownSink;       % touchdown run (2026-10-12)
end

f = fieldnames(d);
for k = 1:numel(f)
    if ~isfield(spec, f{k}) || isempty(spec.(f{k}))
        spec.(f{k}) = d.(f{k});
    end
end
end
