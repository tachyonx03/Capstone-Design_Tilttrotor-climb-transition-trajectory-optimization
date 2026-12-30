function [A, b] = marginRowsG(L, p, prob, dtk)
%MARGINROWSG  Linear rows of the per-item limit margins (TrajOpt, 1-3):
%   each limit backed off by its own margin m (a fraction of that limit).
%   [A, b] = MARGINROWSG(L, p, prob, dtk)
%     pitch     +-theta_k + m pUp/pDn <= pUp/pDn at every node, and the two
%               inner Bernstein coefficients of every interval      2N + 4(N-1)
%     rotor     both rotors, states and commands, n + m nMax <= nMax   4 N
%     elevator  state and command, +-de + m eMax <= eMax              4 N
%   The alpha and VRS margins live inside the point rows (POINTCONSTRAINT), not
%   here.  The 2026-10-07 optimisers' LIMITMARGINROWS, unchanged.
N = L.N;   nv = L.nv;   nx = L.nx;   nz = L.nz;   nTot = L.nTot;
iQ = 3;   iTheta = 4;
iRot = [nx+2, nx+3, nx+nz+1, nx+nz+2];        % nF, nR states; nF, nR commands
iEl  = [nx+nz, nx+nz+4];                      % elevator state; command
cP = L.margin.pitch;
cR = L.margin.rotor;
cE = L.margin.elevator;
rows = (cP > 0)*(2*N + 4*(N-1)) + (cR > 0)*numel(iRot)*N + (cE > 0)*2*numel(iEl)*N;
A = spalloc(rows, nTot, 4*rows);   b = zeros(rows, 1);   r = 0;
if cP
    [pUp, pDn] = pitchLimG(p);
    for k = 1:N
        base = (k-1)*nv;
        r = r+1; A(r, base+iTheta) =  1; A(r, cP) = pUp; b(r) = pUp;
        r = r+1; A(r, base+iTheta) = -1; A(r, cP) = pDn; b(r) = pDn;
    end
    for k = 1:N-1
        ba = (k-1)*nv;   bb = k*nv;
        r = r+1; A(r, ba+iTheta) =  1; A(r, ba+iQ) =  dtk(k)/3; A(r, cP) = pUp; b(r) = pUp;
        r = r+1; A(r, ba+iTheta) = -1; A(r, ba+iQ) = -dtk(k)/3; A(r, cP) = pDn; b(r) = pDn;
        r = r+1; A(r, bb+iTheta) =  1; A(r, bb+iQ) = -dtk(k)/3; A(r, cP) = pUp; b(r) = pUp;
        r = r+1; A(r, bb+iTheta) = -1; A(r, bb+iQ) =  dtk(k)/3; A(r, cP) = pDn; b(r) = pDn;
    end
end
if cR
    nMax = prob.nMax;
    for k = 1:N
        base = (k-1)*nv;
        for i = iRot
            r = r+1; A(r, base+i) = 1; A(r, cR) = nMax; b(r) = nMax;
        end
    end
end
if cE
    eMax = prob.elevMax;
    for k = 1:N
        base = (k-1)*nv;
        for i = iEl
            r = r+1; A(r, base+i) =  1; A(r, cE) = eMax; b(r) = eMax;
            r = r+1; A(r, base+i) = -1; A(r, cE) = eMax; b(r) = eMax;
        end
    end
end
if r ~= rows
    error('marginRowsG:rows', 'marginRowsG filled %d of %d rows.', r, rows);
end
end
