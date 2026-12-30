function g = coneGateG(a, cst)
%CONEGATEG  0 -> 1 smoothstep that switches the backward-speed slack of an
%   angle-of-attack cone row on as the allowance a [rad] opens past
%   cst.coneGate(1) and fully by cst.coneGate(2) (TrajOpt, 0).  The
%   2026-10-07 optimisers' CONEGATE, unchanged.
t = min(max((a - cst.coneGate(1)) / (cst.coneGate(2) - cst.coneGate(1)), 0), 1);
g = t.^2 .* (3 - 2*t);
end
