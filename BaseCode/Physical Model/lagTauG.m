function tau = lagTauG(p)
%LAGTAUG  First-order lag time constant of each actuator state [s], in the
%   order the plans store them: [tilt servo; front rotor; rear rotor; elevator].
%
%   tau = LAGTAUG(p)
%
%   ONE PLACE FOR ALL OF THEM (2026-10-07).  Before this the same vector was
%   written out five times (OPTTRANSITIONG, OPTBACKTRANSITIONG, MESHERRORG,
%   BUILDPATHG, BUILDBACKPATHG), so a change in one left the others planning
%   a different aircraft.
%
%   TILT.  p.lag.tauTilt overrides p.lag.tau for the tilt servo.  0 means the
%   servo is LOCKED to its command: no lag, the tilt IS the (rate-limited)
%   command.  That is how transition trajectory optimisation usually treats the
%   tilt - as the control itself or as a rate-limited state, with servo dynamics
%   left to the controller (Chauhan & Martins 2020; Drones 2023 7(9) 580; see
%   MDfiles/V1_파라미터_근거.md).  With it the tilt reaches 90 deg exactly at the
%   end of the transition instead of creeping towards it.
%   The collocation formulas use exp(-h/tau), which is 0 for tau -> 0, but
%   exp(-0/0) is NaN, so a locked tilt is handed out as 1e-12 s: numerically
%   identical to "state = command" and never 0/0.  VTOLLIMITSG and
%   RUNSIM3DOFG test p.lag.tauTilt == 0 themselves.
%
%   ELEVATOR.  p.act.elevTau, or p.lag.tau for results saved before 2026-09-14.
%   p.act.elevTau = 0 LOCKS the elevator the same way (Gravity V1 since
%   2026-10-07): handed out as 1e-12 s, and VTOLLIMITSG, RUNSIM3DOFG and the
%   two optimisers' rate rows test p.act.elevTau == 0 themselves (ELEVLOCKEDG).
%
%   Missing p.lag.tauTilt (the stock aircraft) = p.lag.tau: nothing changes.
%
%   See also VTOLLIMITSG, RUNSIM3DOFG, OPTTRANSITIONG.

TAU_LOCKED = 1e-12;

tTilt = p.lag.tau;
if isfield(p.lag, 'tauTilt') && ~isempty(p.lag.tauTilt)
    tTilt = p.lag.tauTilt;
    if tTilt == 0, tTilt = TAU_LOCKED; end
end

tElev = p.lag.tau;
if isfield(p, 'act') && isfield(p.act, 'elevTau') && ~isempty(p.act.elevTau)
    tElev = p.act.elevTau;
    if tElev == 0, tElev = TAU_LOCKED; end
end

tau = [tTilt; p.lag.tau; p.lag.tau; tElev];
end
