function [sol, info] = planBackTransitionG(p, prob)
%PLANBACKTRANSITIONG  Back transition plan (cruise -> hover / landing),
%   TrajOpt engine.
%   [sol, info] = PLANBACKTRANSITIONG(p, prob)   same inputs and outputs as
%   the old optBackTransitionG; the problem is BACK_TRANSITION_PROBLEM, solved
%   by FMINCON_SOLVER.  Layers: see PLANTRANSITIONG.
if nargin < 2, prob = struct(); end
[sol, info] = fmincon_solver(back_transition_problem(p, prob));
end
