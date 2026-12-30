function B = bspline_path(knots, p, t, d)

if nargin < 4 || isempty(d), d = 0; end
knots = knots(:).';   t = t(:);
nK = numel(knots);
if p < 0 || p ~= round(p)
    error('bspline_path:degree', 'p must be a nonnegative integer.');
end
if d < 0 || d > p || d ~= round(d)
    error('bspline_path:deriv', 'd must be an integer in 0 ... p.');
end
if nK < 2*p + 2
    error('bspline_path:knots', 'need at least 2p+2 knots (one interval, clamped).');
end
if any(diff(knots) < 0) || knots(end) <= knots(1)
    error('bspline_path:knots', 'knots must be nondecreasing and span a time.');
end
tol = 1e-9 * (knots(end) - knots(1));
if any(t < knots(1) - tol | t > knots(end) + tol)
    error('bspline_path:range', 't outside [knots(1), knots(end)].');
end
t = min(max(t, knots(1)), knots(end));

N = basisOfDegree(knots, p - d, t);    % numel(t) x (nK - 1 - (p-d))
for q = p - d + 1 : p
    N = N * derivMap(knots, q);        % one derivative, one degree up
end
B = sparse(N);
end

%% ------------------------------------------------------------------------
function N = basisOfDegree(knots, q, t)
%BASISOFDEGREE  All nK-1-q basis functions of degree q at times t.
nK = numel(knots);   nt = numel(t);
N = zeros(nt, nK - 1);                 % degree 0: 1 on its own interval
for i = 1:nK-1
    N(:,i) = knots(i) <= t & t < knots(i+1);
end
iLast = find(knots(1:end-1) < knots(2:end), 1, 'last');   % last nonempty interval
atEnd = t == knots(end);
N(atEnd, :) = 0;   N(atEnd, iLast) = 1;
for r = 1:q                            % one degree up per pass
    Nr = zeros(nt, nK - 1 - r);
    for i = 1:nK-1-r
        den1 = knots(i+r)   - knots(i);
        den2 = knots(i+r+1) - knots(i+1);
        if den1 > 0, Nr(:,i) = Nr(:,i) + (t - knots(i)) / den1 .* N(:,i); end
        if den2 > 0, Nr(:,i) = Nr(:,i) + (knots(i+r+1) - t) / den2 .* N(:,i+1); end
    end
    N = Nr;
end
end

function M = derivMap(knots, q)
%DERIVMAP  (nK-q) x (nK-1-q): d/dt(degree-q basis) = (degree q-1 basis) * M.
nK = numel(knots);   n = nK - 1 - q;
M = zeros(n + 1, n);
for i = 1:n
    den1 = knots(i+q)   - knots(i);
    den2 = knots(i+q+1) - knots(i+1);
    if den1 > 0, M(i, i)   =  q / den1; end
    if den2 > 0, M(i+1, i) = -q / den2; end
end
end
