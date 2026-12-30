function s = settleTolG()
%SETTLETOLG  How close an actuator has to be to its command to count as settled.
%
%   s = SETTLETOLG() returns REMAINING TRAVEL tolerances:
%       s.tilt   1.0 deg
%       s.rotor  1.0 rev/s   (60 RPM)
%       s.elev   0.4 deg
%
%   WHY ONE FILE (2026-09-21)
%   Two places need these: the completion checker, which asks "has the
%   actuator caught up", and the seam blend, which has to be long enough that
%   the actuator is still within them at the end of the ramp.  Written twice
%   they drift, and then the blend is sized against a tolerance the checker
%   does not use.  Same reason ALPHACONSTRAINT is one file.
%
%   WHERE THE NUMBERS COME FROM
%   OPTTRANSITIONG's terminal tolerances (prob.term) already define "at
%   rest" for the plan, written as rates:
%       rest_n = 5 rev/s^2  x  tau 0.1 s = 0.5 rev/s = 30 RPM to go
%       rest_e = 2 deg/s^2  x  tau 0.1 s = 0.2 deg   to go
%       tilt   = 0.5 deg                             terminal tilt tolerance
%   Those are deliberately HALF of what CHECKTRAJECTORYG accepts, so that a
%   plan sitting on its own edge still survives the replay.  Anything grading
%   the REPLAY uses the judge level, which is double.
%
%   WRITTEN AS DISTANCE, NOT RATE.  For a first-order lag the two are the same
%   thing divided by tau, and stating a rate hides what is actually being
%   required: a 1 rev/s^2 rate threshold with tau = 0.1 s silently means
%   "within 6 RPM", five times tighter than rest_n and fifty times tighter
%   than the speed below which the model already calls a rotor switched off
%   (p.rotor.nOffGate = 300 RPM).  That mistake was live on 2026-09-21 and set
%   the reported completion time.
%
%   See also TRANSITIONDONEG, RUNFULLFLIGHTG, OPTTRANSITIONG.

s = struct('tilt', 1.0, 'rotor', 1.0, 'elev', 0.4);
end
