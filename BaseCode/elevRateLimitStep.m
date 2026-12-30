function [deAct, hit] = elevRateLimitStep(deAct, deCmd, p)
%ELEVRATELIMITSTEP  One controller tick of the LOCKED elevator (p.act.elevTau = 0).
%
%   [deAct, hit] = ELEVRATELIMITSTEP(deAct, deCmd, p) is TILTRATELIMITSTEP for
%   the elevator: the command is clipped to the deflection limit, then within
%   the servo rate the elevator lands exactly on it; beyond it the elevator
%   moves at p.act.elevRate and HIT is true.  RUNSIM3DOFG calls it once per
%   p.ctrl.Ts and holds the result, as it does the tilt (added 2026-10-07).
%   Same limits and defaults as VTOLLIMITSG/ELEVATORLIMITS.
%
%   See also ELEVLOCKEDG, TILTRATELIMITSTEP.
deMax  = p.ctrl.maxPitch;
deRate = deg2rad(200);
if isfield(p, 'act') && isfield(p.act, 'elevMax'),  deMax  = p.act.elevMax;  end
if isfield(p, 'act') && isfield(p.act, 'elevRate'), deRate = p.act.elevRate; end
deSat      = min(max(deCmd, -deMax), deMax);
rateWanted = (deSat - deAct) / p.ctrl.Ts;
rateUsed   = min(max(rateWanted, -deRate), deRate);
hit        = abs(rateWanted) > deRate;
deAct      = deAct + rateUsed * p.ctrl.Ts;
end
