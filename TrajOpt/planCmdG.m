function u = planCmdG(sol, t)
%PLANCMDG  The plan's command schedule at times t (TrajOpt): every place
%   that needs a command between the nodes asks here.
%   u = PLANCMDG(sol, t)
%     sol  a plan (sol.t 1 x N, sol.u 4 x N = [nF nR tilt de])
%     t    times [s] on the plan's own clock (0 = its first node); outside
%          [sol.t(1), sol.t(end)] the end commands are held
%   u is 4 x numel(t): linear between the nodes.  In 'held' command mode the
%   runner samples this schedule every p.ctrl.Ts and holds each sample.
%
%   Was written out separately in each replay (replayCheck x2, runFullFlightG,
%   runBackFlightG, rescorePlanG); same expression, so the same numbers.
u = interp1(sol.t.', sol.u.', min(max(t, sol.t(1)), sol.t(end)), 'linear').';
end
