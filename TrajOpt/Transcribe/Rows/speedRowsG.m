function [A, b] = speedRowsG(N, nv, Vmax, nTot)

sp   = optimization_param().speed;
dPhi = sp.dPhi;
phi  = sp.phi;
nD   = numel(phi);
rows = nD * N;
A = spalloc(rows, nTot, 2*rows);
b = repmat(Vmax * cos(dPhi/2), rows, 1);
r = 0;
for k = 1:N
    base = (k-1)*nv;                       % node variables: [u w q theta h xe ...]
    for j = 1:nD
        r = r + 1;
        A(r, base + 1) = cos(phi(j));      %#ok<SPRIX>
        A(r, base + 2) = sin(phi(j));      %#ok<SPRIX>
    end
end
end
