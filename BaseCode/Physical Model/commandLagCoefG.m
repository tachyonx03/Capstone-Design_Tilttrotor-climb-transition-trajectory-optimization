function [a, b, cmdFraction] = commandLagCoefG(h, tau, Ts, mode, fraction)
%COMMANDLAGCOEFG Exact actuator response to the runner's command convention.
% z(s) = a*z0 + (1-a-b)*u0 + b*u1, s = fraction*h.
% Commands u0/u1 describe a linear schedule. In 'held' mode the runner
% samples that schedule every Ts and holds each value until the next tick.
% At a tick, locked actuators (tau=0) take the NEW command; lagged motors
% stay continuous. No rate limiting or saturation is represented here.
% 'continuous' retains the original ramp-driven convention for old plans
% and smooth free-final-time searches. h must be a multiple of Ts for held.
if nargin < 5, fraction = 1; end
if ~isscalar(h) || ~isfinite(h) || h <= 0 || ...
        ~isscalar(fraction) || ~isfinite(fraction) || fraction < 0 || fraction > 1
    error('commandLagCoefG:interval', 'Require h > 0 and fraction in [0,1].');
end
if any(~isfinite(tau(:))) || any(tau(:) < 0)
    error('commandLagCoefG:tau', 'Time constants must be finite and nonnegative.');
end
a = zeros(size(tau)); b = a;
s = fraction*h;
% LAGTAUG uses 1e-12 as the sentinel for a locked servo in older formulas.
% It must be treated as algebraic here, particularly at a NEW clock tick.
live = tau > 1e-12;
a(live) = exp(-s./tau(live));
switch lower(char(mode))
    case 'continuous'
        cmdFraction = fraction;
        b(live) = (s + tau(live).*expm1(-s./tau(live)))/h;
    case 'held'
        if ~isscalar(Ts) || ~isfinite(Ts) || Ts <= 0 || ...
                abs(h/Ts-round(h/Ts)) > 1e-8
            error('commandLagCoefG:tickGrid', 'Held intervals must be multiples of ctrl.Ts.');
        end
        % The tolerance selects the new command at an exact clock tick.
        m = min(floor(s/Ts + 1e-9), round(h/Ts));
        rem = max(0, s-m*Ts);
        cmdFraction = m*Ts/h;
        tl = tau(live);
        % Closed sum of the m full held steps, followed by a partial step.
        % expm1 avoids loss of precision when Ts/tau is small.
        bm = (Ts/h)*(m - (-expm1(-m*Ts./tl))./(-expm1(-Ts./tl)));
        ar = exp(-rem./tl);
        b(live) = ar.*bm - expm1(-rem./tl)*cmdFraction;
    otherwise
        error('commandLagCoefG:mode', 'commandMode must be continuous or held.');
end
% A locked servo follows the current command, including at s=0.
b(~live) = cmdFraction;
end
