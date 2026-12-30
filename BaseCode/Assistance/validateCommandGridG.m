function validateCommandGridG(t, p, prob)
%VALIDATECOMMANDGRIDG Check the shared clock before building held dynamics.
mode = lower(char(prob.commandMode));
if ~any(strcmp(mode, {'continuous','held'}))
    error('validateCommandGridG:mode', 'commandMode must be continuous or held.');
end
if strcmp(mode, 'continuous'), return; end
if isfield(prob, 'freeT') && prob.freeT
    error('validateCommandGridG:freeT', ...
        ['Held dynamics require fixed clock-aligned times. Use continuous ' ...
         'for a free-time search, then fix T and validate in held mode.']);
end
Ts = p.ctrl.Ts; dt = p.opt.dt;
if ~isscalar(Ts) || ~isfinite(Ts) || Ts <= 0 || ...
        ~isscalar(dt) || ~isfinite(dt) || dt <= 0 || ...
        Ts < dt || abs(Ts/dt-round(Ts/dt)) > 1e-8
    error('validateCommandGridG:runnerClock', 'ctrl.Ts must be an integer multiple of opt.dt.');
end
if any(~isfinite(t(:))) || any(diff(t(:)) <= 0) || ...
        any(abs(t(:)/Ts-round(t(:)/Ts)) > 1e-8)
    error('validateCommandGridG:mesh', ...
        'All nodes, including takeoff/landing/settle, must lie on the controller clock.');
end
end
