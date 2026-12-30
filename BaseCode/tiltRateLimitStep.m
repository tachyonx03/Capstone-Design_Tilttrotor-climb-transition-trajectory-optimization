function [deltaRL, hit] = tiltRateLimitStep(deltaRL, deltaCmd, p)
%TILTRATELIMITSTEP  One controller tick of Simulink's discrete rate limiter.
%
%   [deltaRL, hit] = TILTRATELIMITSTEP(deltaRL, deltaCmd, p) advances the tilt
%   rate-limiter state by one tick of p.ctrl.Ts.  Within the limit the state
%   lands exactly on the command; beyond it the state moves at p.sched.tiltRate
%   and HIT is true.  This is the form runners use; see the note in the tilt
%   section above for why the continuous version is not equivalent.
deltaSat   = min(max(deltaCmd, 0), p.sched.tiltFinal);
rateWanted = (deltaSat - deltaRL) / p.ctrl.Ts;
rateUsed   = min(max(rateWanted, -p.sched.tiltRate), p.sched.tiltRate);
hit        = abs(rateWanted) > p.sched.tiltRate;
deltaRL    = deltaRL + rateUsed * p.ctrl.Ts;
end
