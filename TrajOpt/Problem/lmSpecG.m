function [items, w, lo, hi] = lmSpecG(prob)
%LMSPECG  The limit-margin items and their weights and ranges (TrajOpt, 0).
%   [items, w, lo, hi] = LMSPECG(prob)
%     prob.limitMargin      items, a unique subset of
%                           {pitch, alpha, vrs, rotor, elevator}; {} = off
%     prob.limitMarginW     weight per item (>= 0, one > 0)
%     prob.limitMarginMin   floor per item
%     prob.limitMarginMax   ceiling per item
%   Defaults (1, 0, 0.5) and the ceiling cap (0.95) live in OPTIMIZATION_PARAM
%   (s.margin) since 2026-11-03.
%   Each margin is a fraction of its own limit.  The 2026-10-07 optimisers'
%   LMSPEC + LMVEC, unchanged.
items = {};   w = zeros(1, 0);   lo = w;   hi = w;
if ~isfield(prob, 'limitMargin') || isempty(prob.limitMargin), return, end
items = cellstr(prob.limitMargin);   items = items(:).';   n = numel(items);
ok = {'pitch', 'alpha', 'vrs', 'rotor', 'elevator'};
bad = setdiff(items, ok);
if ~isempty(bad) || numel(unique(items)) ~= n
    error('limitMargin:items', 'limitMargin items are a unique subset of {%s}; got {%s}.', ...
          strjoin(ok, ', '), strjoin(items, ', '));
end
lm = optimization_param().margin;
w  = lmVec(prob, 'limitMarginW',   lm.wDefault*ones(1, n), n);
lo = lmVec(prob, 'limitMarginMin', lm.minDefault*ones(1, n), n);
hi = lmVec(prob, 'limitMarginMax', lm.maxDefault*ones(1, n), n);
if any(w < 0) || ~any(w > 0) || any(lo < 0) || any(hi > lm.maxCap) || any(lo > hi)
    error('limitMargin:range', 'limitMargin: w >= 0 (one > 0), 0 <= Min <= Max <= %g.', lm.maxCap);
end
end

%% ------------------------------------------------------------------------
function v = lmVec(prob, f, d, n)
if isfield(prob, f) && ~isempty(prob.(f)), v = prob.(f)(:).'; else, v = d; end
if numel(v) ~= n
    error('limitMargin:size', '%s needs one number per limitMargin item (%d).', f, n);
end
end
