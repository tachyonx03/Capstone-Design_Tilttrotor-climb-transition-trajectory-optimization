function [J, g] = pitchAccCostG(V, N, nv, dtk, wQd, qdRef, nTot)
%PITCHACCCOSTG  Mean-square pitch ACCELERATION of the plan, as an objective
%   term (2026-10-13).
%
%   [J, g] = PITCHACCCOSTG(V, N, nv, dtk, wQd, qdRef, nTot)
%       J = wQd * (1/Tp) * integral over the plan of (q_dot / qdRef)^2
%       g = dJ/dV (physical unknowns, same length as V)
%
%   WHY.  PITCHRATECOSTG presses on the SIZE of the pitch rate, so a slow
%   ripple costs almost nothing: the 10-12 back transition rippled +-0.5 deg
%   every 3 s (q about 1 deg/s, (q/qRef)^2 = 0.01) and had 13 pitch turns in
%   30 s.  A ripple is a pitch rate that keeps changing sign, so the term to
%   press on is how fast q changes.  A PREFERENCE, not a limit: qdRef only
%   makes the term dimensionless; the run scripts set wQd from the start
%   solution so that each objective term starts at 1.
%
%   INTEGRAL.  q is known at the nodes and at the interval midpoints (both are
%   unknowns in both optimisers), so each interval is two half-intervals with
%   q straight in between:
%       int q_dot^2 ~ (q_m - q_k)^2 / (h/2) + (q_k+1 - q_m)^2 / (h/2)
%   Decision vector as PITCHRATECOSTG: node k = [u w q theta h xe ...], nv per node;
%   midpoint states after all nodes, nx per interval; q is airframe state 3.
%   Tp = sum(dtk), so J = wQd is "q_dot = qdRef for the whole flight".
%
%   See also PITCHRATECOSTG, CURVATURE_COST, SIGINDEXG.
ix  = sigIndexG();
iQ  = ix.x.q;
nx  = numel(fieldnames(ix.x));
Tp  = sum(dtk);
c   = wQd / (Tp * qdRef^2);
J   = 0;
g   = zeros(nTot, 1);
for k = 1:N-1
    hh = dtk(k) / 2;
    ia = (k-1)*nv + iQ;            % node k
    ib = k*nv + iQ;                % node k+1
    im = N*nv + (k-1)*nx + iQ;     % midpoint of interval k
    d1 = V(im) - V(ia);
    d2 = V(ib) - V(im);
    J  = J + c * (d1^2 + d2^2) / hh;
    g(ia) = g(ia) - c * 2*d1 / hh;
    g(im) = g(im) + c * 2*(d1 - d2) / hh;
    g(ib) = g(ib) + c * 2*d2 / hh;
end
end
