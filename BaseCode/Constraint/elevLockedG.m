function tf = elevLockedG(p)
%ELEVLOCKEDG  True when the elevator servo is LOCKED to its command.
%
%   tf = ELEVLOCKEDG(p)
%
%   p.act.elevTau = 0 (Gravity V1 since 2026-10-07) means no servo lag: the
%   elevator IS the rate-limited command, as the tilt is with p.lag.tauTilt = 0.
%   One test, read by VTOLLIMITSG, RUNSIM3DOFG and the rate rows of
%   OPTTRANSITIONG / OPTBACKTRANSITIONG, so they cannot disagree.
%   Missing field (stock aircraft, old saved runs) = not locked.
%
%   See also LAGTAUG.
tf = isfield(p, 'act') && isfield(p.act, 'elevTau') && ~isempty(p.act.elevTau) ...
     && p.act.elevTau == 0;
end
