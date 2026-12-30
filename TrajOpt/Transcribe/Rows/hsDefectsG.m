function [ceq, GCeq] = hsDefectsG(E, P, wantJac)
%HSDEFECTSG  The equations of motion as equality rows (TrajOpt, 1-2).
%   [ceq, GCeq] = HSDEFECTSG(E, P, wantJac)
%     E  EVALPOINTSG output (with the Jacobian parts when wantJac)
%     P  problem (P.L, P.dtk, P.p, P.prob.commandMode, P.one: row scales)
%   Per interval, 2*nx + nz rows:
%     Hermite interpolation  x_m - (x_k + x_k+1)/2 - (h/8)(f_k - f_k+1) = 0
%     Simpson                x_k+1 - x_k - (h/6)(f_k + 4 f_m + f_k+1) = 0
%     exact actuator lag     z_k+1 - a z_k - (1-a-b) u_k - b u_k+1 = 0
%   each divided by the state's own scale (P.one), so 1e-6 means a millionth
%   of that state's size.  GCeq is nTot x rows (FMINCON's orientation), in
%   physical variables.
%
%   WHY HERMITE-SIMPSON AND WHY SEPARATED (abridged from the old header)
%     Trapezoid -> Hermite-Simpson (2026-09-14): on the 53-node solution the
%     gap between the plan's peak pitch and the true one fell from 0.2756 deg
%     to 0.0052 deg.  x_m is an unknown (separated form) so every bound also
%     holds halfway through each interval without extra rows.  The actuator
%     states are a linear lag with an exact solution, so they are not
%     midpoint unknowns; commands stay piecewise LINEAR so that row stays
%     exact.
%   The 2026-10-07 optimisers' COLLOCATION defect rows and their Jacobian,
%   unchanged.
L  = P.L;   p = P.p;   prob = P.prob;   dtk = P.dtk;
nx = L.nx;   nz = L.nz;   nv = L.nv;   nX = L.nX;
N  = L.N;    nMid = L.nMid;
X  = E.X;   F = E.F;   Xm = E.Xm;   Fm = E.Fm;   Vn = E.Vn;   tauL = E.tauL;

rowScale = P.one(1:nX);
nEqPer   = 2*nx + nz;
ceq = zeros(nEqPer*nMid, 1);
for k = 1:nMid
    h  = dtk(k);
    r0 = (k-1)*nEqPer;
    ceq(r0 + (1:nx)) = ( Xm(:,k) - 0.5*(X(1:nx,k) + X(1:nx,k+1)) ...
                         - (h/8)*(F(1:nx,k) - F(1:nx,k+1)) ) ./ rowScale(1:nx);
    ceq(r0 + nx + (1:nx)) = ( X(1:nx,k+1) - X(1:nx,k) ...
                         - (h/6)*(F(1:nx,k) + 4*Fm(:,k) + F(1:nx,k+1)) ) ./ rowScale(1:nx);
    % Exact lag for the selected command convention, independent of body HS.
    % Locked servos take the new command at a clock tick; motors are continuous.
    [aL, bL] = commandLagCoefG(h, tauL, p.ctrl.Ts, prob.commandMode, 1);
    for j = 1:nz
        ceq(r0 + 2*nx + j) = ( Vn(nx+j, k+1) - aL(j)*Vn(nx+j, k) ...
                     + (bL(j) - 1 + aL(j))*Vn(L.cmdOf(j), k) ...
                     - bL(j)*Vn(L.cmdOf(j), k+1) ) / rowScale(nx+j);
    end
end
GCeq = [];
if ~wantJac, return, end

Jn   = E.Jn;   Jm = E.Jm;
nTot = L.nTot;
Em   = zeros(nx, nv);   Em(:,1:nx) = eye(nx);
Inx  = eye(nx);
rs   = rowScale(1:nx);
rsz  = rowScale(nx+(1:nz));
nEq  = nEqPer*nMid;
iE = zeros(8*nv*nEqPer*nMid, 1);  jE = iE;  vE = iE;  ne = 0;
for k = 1:nMid
    h  = dtk(k);
    Jmk  = Jm{k}(1:nx, :);
    dfmA = Jmk * E.Mk{k};         % d f_m / d v_k
    dfmC = Jmk * E.Mk1{k};        % d f_m / d v_{k+1}
    dfmM = Jmk(:, 1:nx);          % d f_m / d x_m

    A1 = ( -0.5*Em - (h/8)*Jn{k}(1:nx,:)   ) ./ rs;      % Hermite interpolation
    C1 = ( -0.5*Em + (h/8)*Jn{k+1}(1:nx,:) ) ./ rs;
    M1 =   Inx ./ rs;
    A2 = ( -Em - (h/6)*( Jn{k}(1:nx,:)   + 4*dfmA ) ) ./ rs;   % Simpson
    C2 = (  Em - (h/6)*( Jn{k+1}(1:nx,:) + 4*dfmC ) ) ./ rs;
    M2 = (     - (h/6)*( 4*dfmM ) ) ./ rs;

    r0 = (k-1)*nEqPer;
    cA = (k-1)*nv + (1:nv);
    cC =  k   *nv + (1:nv);
    cM = nv*N + (k-1)*nx + (1:nx);
    [iE,jE,vE,ne] = addTripletsG(iE,jE,vE,ne, r0     +(1:nx).', cA, A1);
    [iE,jE,vE,ne] = addTripletsG(iE,jE,vE,ne, r0     +(1:nx).', cC, C1);
    [iE,jE,vE,ne] = addTripletsG(iE,jE,vE,ne, r0     +(1:nx).', cM, M1);
    [iE,jE,vE,ne] = addTripletsG(iE,jE,vE,ne, r0+nx  +(1:nx).', cA, A2);
    [iE,jE,vE,ne] = addTripletsG(iE,jE,vE,ne, r0+nx  +(1:nx).', cC, C2);
    [iE,jE,vE,ne] = addTripletsG(iE,jE,vE,ne, r0+nx  +(1:nx).', cM, M2);

    % Exact lag rows: linear in the node blocks.
    [aL, bL] = commandLagCoefG(h, tauL, p.ctrl.Ts, prob.commandMode, 1);
    Aa = zeros(nz, nv);   Ca = zeros(nz, nv);
    for j = 1:nz
        cj = L.cmdOf(j);
        Aa(j, nx+j) = -aL(j);   Aa(j, cj) = bL(j) - 1 + aL(j);
        Ca(j, nx+j) =  1;       Ca(j, cj) = -bL(j);
    end
    Aa = Aa ./ rsz;   Ca = Ca ./ rsz;
    [iE,jE,vE,ne] = addTripletsG(iE,jE,vE,ne, r0+2*nx+(1:nz).', cA, Aa);
    [iE,jE,vE,ne] = addTripletsG(iE,jE,vE,ne, r0+2*nx+(1:nz).', cC, Ca);
end
GCeq = sparse(jE(1:ne), iE(1:ne), vE(1:ne), nTot, nEq);   % variables x rows
end
