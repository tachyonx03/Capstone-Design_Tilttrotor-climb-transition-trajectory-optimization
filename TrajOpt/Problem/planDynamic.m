function [f, aux] = planDynamic(X, u, p)
%PLANDYNAMIC  Rates of the planned state [x; z] for commands u (TrajOpt, 0).
%   [f, aux] = PLANDYNAMIC(X, u, p)       (2026-11-06 : planDynG 에서 이름 변경)
%     X  [ub wb q theta h xe | tilt nF nR de]   airframe + actuator states
%        X(5:6) never enter the forces : f(5:6) = [h_dot; xe_dot] from X(1:4).
%        POINTCONSTRAINT passes [s; s_d] there and replaces f(5:6) itself.
%     u  [nF nR tilt de]                         commands
%   f = [xdot; zdot], aux = VTOLPLANT3DOFG's auxiliary outputs.  The 2026-10-07
%   optimisers' DYN, unchanged: the limiter state is not planned (a zero is
%   put in front of z for VTOLLIMITSG and its rate dropped again).
x = X(1:6);
z = X(7:10);
[zdot, uAct]  = vtolLimitsG([0; z], u, p);
[xdot, aux]   = vtolPlant3DOFG(x, uAct, p);
f = [xdot; zdot(2:5)];
end
