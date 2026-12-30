function E = planExecutionErrorG(sol, p, opts)
%PLANEXECUTIONERRORG Local error with the REAL sample-and-hold run loop.
% Each interval starts from the planned airframe AND actuator states. The
% resulting endpoint is compared with the next plan node, including the last
% interval. Nothing is smoothed or replaced by planned states.
% This is a discretisation/input diagnostic, NOT a continuous flight test.
%
% opts.tol = [u,w,q_deg_s,theta_deg,h,xe,tilt_deg,nF_RPM,nR_RPM,elev_deg].
% Defaults below are numerical refinement targets, NOT aircraft safety limits.
if nargin < 3, opts = struct(); end
% opts.alphaPhase 'fwd' (default) | 'back' (2026-11-06): ALPHACONSTRAINT rule of
% the alpha margin inside E.minMargin (RUNSIM3DOFG's fifth input).
alphaPhase = 'fwd';
if isfield(opts, 'alphaPhase'), alphaPhase = opts.alphaPhase; end
tol = [0.01; 0.01; 0.05; 0.01; 0.005; 0.005; 0.05; 1; 1; 0.05];
if isfield(opts, 'tol'), tol = opts.tol(:); end
if numel(tol) ~= 10 || any(~isfinite(tol)) || any(tol <= 0)
    error('planExecutionErrorG:tol', 'Need ten finite positive numerical tolerances.');
end
if size(sol.x,1) ~= 6 || size(sol.z,1) ~= 4 || size(sol.u,1) ~= 4
    error('planExecutionErrorG:layout', 'Expect x(6,N), z(4,N), u(4,N).');
end
% Resetting a local run also resets its clock. This is valid only when ALL
% original node times coincide with the global controller clock.
validateCommandGridG(sol.t, p, struct('commandMode','held'));
if isfield(sol, 'commandTs') && abs(sol.commandTs-p.ctrl.Ts) > 1e-12
    error('planExecutionErrorG:clockChanged', 'Use the clock saved with the trajectory.');
end
t = sol.t(:).'; n = numel(t)-1;
unit = [1; 1; 180/pi; 180/pi; 1; 1; 180/pi; 60; 60; 180/pi];
E.error = zeros(10,n); E.lagModelError = zeros(4,n);
E.saturated = false(1,n); E.minMargin = zeros(1,n);
% VRS per interval (2026-10-08): the five margins never held it, and that is
% how the back transition's 0.396 went unseen.  Same item as the judge.
E.vrsMax = zeros(1,n); js = designSpecG().judge;
% The pieces joined into ONE log (E.R) so the full judge can grade it.
% Each piece starts from a plan node, so the log jumps by the local error
% there: a diagnostic of the plan, not a flight.
R = []; keep = {};
mode = 'continuous';
if isfield(sol,'commandMode'), mode = sol.commandMode; end
tau = lagTauG(p); map = [3 1 2 4];
for k = 1:n
    ic = struct('u',sol.x(1,k), 'w',sol.x(2,k), 'q',sol.x(3,k), ...
        'theta',sol.x(4,k), 'h',sol.x(5,k), 'xe',sol.x(6,k), ...
        'delta',sol.z(1,k), 'deltaRL',sol.u(3,k), ...
        'nFront',sol.z(2,k), 'nRear',sol.z(3,k), 'de',sol.z(4,k));
    % Node times are float sums (0.39999999999999947); 0:dt:hk would stop one
    % step short. Nodes are already on the clock, so snap the length to it.
    u0 = sol.u(:,k); u1 = sol.u(:,k+1); hk = round((t(k+1)-t(k))/p.ctrl.Ts)*p.ctrl.Ts;
    schedule = @(tt,x,z,pp,s) deal(u0 + min(max(tt/hk,0),1)*(u1-u0), s);
    Rk = runSim3DOFG(schedule, p, hk, ic, alphaPhase);
    if abs(Rk.t(end)-hk) > 1e-10
        error('planExecutionErrorG:truncated', 'Run loop did not reach the interval endpoint.');
    end
    actualZ = Rk.z(2:5,end);
    E.error(:,k) = unit.*[Rk.x(:,end)-sol.x(:,k+1); actualZ-sol.z(:,k+1)];
    [a,b] = commandLagCoefG(hk,tau,p.ctrl.Ts,mode,1);
    expectedZ = a.*sol.z(:,k) + (1-a-b).*u0(map) + b.*u1(map);
    E.lagModelError(:,k) = unit(7:10).*(actualZ-expectedZ);
    E.saturated(k) = any(Rk.satCmd);
    E.minMargin(k) = min(Rk.margin(:));
    E.vrsMax(k) = vrsCheckG(Rk, p, js).value;
    m = numel(Rk.t);
    if isempty(R)
        f = fieldnames(Rk);
        keep = f(cellfun(@(q) (isnumeric(Rk.(q)) || islogical(Rk.(q))) && ...
                     size(Rk.(q),2) == m && m > 1, f));
        for q = keep.', R.(q{1}) = Rk.(q{1}); end
    else
        for q = keep.', R.(q{1}) = [R.(q{1}), Rk.(q{1})(:,2:end)]; end
    end
end
R.t = t(1) + (0:numel(R.t)-1)*p.opt.dt;   % one clock (pieces restart at 0)
E.R = R;
E.tol = tol; E.t0 = t(1:end-1); E.t1 = t(2:end); E.h = diff(t);
E.score = max(abs(E.error(1:6,:))./tol(1:6),[],1);
E.localWithinBudget = all(E.score <= 1);
E.actuatorWithinBudget = all(all(abs(E.error(7:10,:)) <= tol(7:10)));
E.maxAbs = max(abs(E.error),[],2);
[value,k] = max(E.score);
E.worst = struct('interval',k,'t0',E.t0(k),'t1',E.t1(k),'score',value);
E.commandMode = mode;
E.kind = 'independent node-reset intervals; not a flown trajectory';
E.table = table((1:n).',E.t0.',E.t1.',E.h.',E.score.', ...
    E.error(1,:).',E.error(2,:).',E.error(3,:).',E.error(4,:).', ...
    E.error(5,:).',E.error(6,:).',E.error(7,:).',E.error(8,:).', ...
    E.error(9,:).',E.error(10,:).',E.saturated.',E.minMargin.',E.vrsMax.', ...
    'VariableNames',{'interval','t0_s','t1_s','h_s','score','du_mps','dw_mps', ...
    'dq_deg_s','dtheta_deg','dh_m','dxe_m','dtilt_deg','dnF_rpm', ...
    'dnR_rpm','delev_deg','saturated','minMargin','vrsMax'});
end
