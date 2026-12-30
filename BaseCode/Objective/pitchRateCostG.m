function [J, g] = pitchRateCostG(V, N, nv, dtk, wQ, qRef, nTot)
%PITCHRATECOSTG  Mean-square pitch rate of the plan, as an objective term
%   (2026-10-09).
%
%   [J, g] = PITCHRATECOSTG(V, N, nv, dtk, wQ, qRef, nTot)
%       J = wQ * (1/Tp) * integral over the plan of (q / qRef)^2
%       g = dJ/dV (physical unknowns, same length as V)
%
%   WHY.  The objective of both optimisers presses on how fast the COMMANDS
%   change, not on how the airframe moves.  Gravity V1 is pitch-unstable
%   through the transition, so a small command change swings the airframe a
%   lot, and the 10 % fixed-margin plans pumped the pitch at no cost (back
%   transition 15 pitch-rate reversals, 3 - 8 s about +-3 deg every 2 s,
%   22.8 deg/s at the gate).  This term is a PREFERENCE, not a limit: no
%   pitch-rate number is needed, qRef only makes the term dimensionless.
%
%   INTEGRAL.  Simpson over each interval on the node and midpoint pitch rate
%   (the midpoint states are unknowns in both optimisers):
%       int q^2 ~ h/6 (q_k^2 + 4 q_mk^2 + q_k+1^2)
%   Decision vector (both optimisers, VAR_INDEX): node k = [u w q theta h xe ...], nv per node;
%   midpoint states after all nodes, nx per interval; q is airframe state 3.
%   Tp = sum(dtk), so J = wQ is "q = qRef for the whole flight".
%
%   See also SIGINDEXG.
ix  = sigIndexG();
iQ  = ix.x.q;
nx  = numel(fieldnames(ix.x));
Tp  = sum(dtk);
c   = wQ / (Tp * qRef^2);
J   = 0;
g   = zeros(nTot, 1);
for k = 1:N-1
    h  = dtk(k);
    ia = (k-1)*nv + iQ;            % node k
    ib = k*nv + iQ;                % node k+1
    im = N*nv + (k-1)*nx + iQ;     % midpoint of interval k
    J  = J + c * h/6 * (V(ia)^2 + 4*V(im)^2 + V(ib)^2);
    g(ia) = g(ia) + c * h/6 * 2*V(ia);
    g(im) = g(im) + c * h/6 * 8*V(im);
    g(ib) = g(ib) + c * h/6 * 2*V(ib);
end
end
