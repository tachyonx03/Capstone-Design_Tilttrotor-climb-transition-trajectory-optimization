function [J, g] = curvature_cost(V, N, nv, dtk, wGeo, Vfade, nTot)
%CURVATURE_COST  Integral of the squared CURVATURE of the flight path, as an
%   objective term (2026-10-13).
%
%   [J, g] = CURVATURE_COST(V, N, nv, dtk, wGeo, Vfade, nTot)
%       J = wGeo * integral along the path of kappa^2 ds        [1/m before wGeo]
%       g = dJ/dV (physical unknowns, same length as V)
%
%   WHY.  The guidance follows the GEOMETRIC path (nearest point, tangent), so
%   a tight corner there is a problem even when the timing is smooth.  The
%   10-12 back transition turned from a -22 deg slope to vertical within the
%   last 3 - 4 m before the gate (smallest radius 1.3 m).  A PREFERENCE, not a
%   limit: no radius is imposed (that number has to come from the guidance);
%   the run scripts set wGeo from the start solution.
%
%   CURVATURE FROM THE STATES.  With no wind the path direction is
%       gamma = theta - atan2(w, u)          (pitch minus angle of attack)
%   and the speed along it V = sqrt(u^2 + w^2).  Over a piece of the path
%       int kappa^2 ds ~ (gamma_b - gamma_a)^2 / ds,   ds = (V_a + V_b)/2 * dt
%   Each interval is two pieces, node -> midpoint -> node (the midpoint states
%   are unknowns in both optimisers), dt = h/2.  The angle difference is
%   wrapped to [-pi, pi).
%
%   AT REST THE DIRECTION MEANS NOTHING (forward takeoff start).  Each piece is
%   weighted by f(V_a) f(V_b), f(V) = V^2 / (V^2 + Vfade^2): 0 at rest, about 1
%   well above Vfade.  The weight also keeps the gradient finite there:
%   d(gamma)/d(u, w) grows like 1/V^2 and f like V^2.  Vfade is a numerical
%   fade speed, not a flight limit.
%
%   Decision vector as PITCHRATECOSTG: node k = [u w q theta h xe ...], nv per node;
%   midpoint states after all nodes, nx per interval.
%
%   See also PITCHRATECOSTG, PITCHACCCOSTG, SIGINDEXG.
ix  = sigIndexG();
iU  = ix.x.u;   iW = ix.x.w;   iTh = ix.x.theta;
nx  = numel(fieldnames(ix.x));
J   = 0;
g   = zeros(nTot, 1);
for k = 1:N-1
    hh   = dtk(k) / 2;
    base = [(k-1)*nv, N*nv + (k-1)*nx, k*nv];        % node k, midpoint k, node k+1
    P    = zeros(5, 3);                              % [gamma V f dg/du dg/dw]
    D    = zeros(3, 3);                              % [dV/du dV/dw df/dV]
    for j = 1:3
        u  = V(base(j) + iU);   w = V(base(j) + iW);   th = V(base(j) + iTh);
        v2 = u^2 + w^2;   vv = sqrt(v2);
        f  = v2 / (v2 + Vfade^2);
        if vv > 1e-9
            P(:,j) = [th - atan2(w, u); vv; f; w / v2; -u / v2];
            D(:,j) = [u / vv; w / vv; 2*vv*Vfade^2 / (v2 + Vfade^2)^2];
        else
            P(:,j) = [th; 0; 0; 0; 0];
        end
    end
    for s = 1:2                                      % the two pieces
        a = s;   b = s + 1;
        dG = mod(P(1,b) - P(1,a) + pi, 2*pi) - pi;
        F  = P(3,a) * P(3,b);
        S  = 0.5*(P(2,a) + P(2,b))*hh + 1e-9;
        J  = J + wGeo * F * dG^2 / S;
        % d/d(gamma): -a, +b
        dJg = wGeo * 2 * F * dG / S;
        % d/dV through f and through S
        dJVa = wGeo * dG^2 * (D(3,a)*P(3,b) / S - F * 0.5*hh / S^2);
        dJVb = wGeo * dG^2 * (P(3,a)*D(3,b) / S - F * 0.5*hh / S^2);
        g = addPoint(g, base(a), iU, iW, iTh, -dJg, dJVa, P(:,a), D(:,a));
        g = addPoint(g, base(b), iU, iW, iTh,  dJg, dJVb, P(:,b), D(:,b));
    end
end
end

function g = addPoint(g, b0, iU, iW, iTh, dJgam, dJV, P, D)
% Chain rule at one point: gamma(u, w, theta) and V(u, w).
g(b0 + iTh) = g(b0 + iTh) + dJgam;                     % d gamma / d theta = 1
g(b0 + iU)  = g(b0 + iU)  + dJgam*P(4) + dJV*D(1);
g(b0 + iW)  = g(b0 + iW)  + dJgam*P(5) + dJV*D(2);
end
