function [i, j, v, n] = addTripletsG(i, j, v, n, rows, cols, B)
%ADDTRIPLETSG  Append the dense block B at (rows, cols) to sparse triplets
%   i, j, v (n used so far).  The 2026-10-07 optimisers' STUFF, unchanged.
[R, C] = ndgrid(rows, cols);
m = numel(B);
i(n+1:n+m) = R(:);  j(n+1:n+m) = C(:);  v(n+1:n+m) = B(:);
n = n + m;
end
