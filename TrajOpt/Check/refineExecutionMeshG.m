function [tNew, D] = refineExecutionMeshG(t, E, Ts, opts)
%REFINEEXECUTIONMESHG Subdivide only intervals exceeding local error targets.
% Original nodes are retained. New nodes lie on the global controller clock.
% At most opts.maxSplits pieces per interval per pass; never below minInterval.
% This is an engineering refinement rule, not a mathematical error bound.
if nargin < 4, opts = struct(); end
minH = pick(opts,'minInterval',0.025);
maxSplits = pick(opts,'maxSplits',4);
if ~isscalar(Ts) || ~isfinite(Ts) || Ts <= 0 || ...
        ~isscalar(minH) || ~isfinite(minH) || minH <= 0 || ...
        ~isscalar(maxSplits) || ~isfinite(maxSplits) || maxSplits < 2 || maxSplits ~= round(maxSplits)
    error('refineExecutionMeshG:options','Require positive times and integer maxSplits >= 2.');
end
t = t(:); tick = round(t/Ts); n = numel(t)-1;
if any(abs(t/Ts-tick) > 1e-8) || any(diff(tick) < 1) || ...
        numel(E.score) ~= n || any(~isfinite(E.score)) || any(E.score < 0)
    error('refineExecutionMeshG:grid','Require aligned nodes and one finite error score per interval.');
end
minTicks = max(1,ceil(minH/Ts-1e-9));
tNew = t(1); pieces = ones(n,1); blocked = false(n,1);
for k = 1:n
    ticks = tick(k+1)-tick(k);
    if E.score(k) > 1
        % A large miss gets four pieces; a small miss two. Re-measure after
        % solving; a score is not assumed to scale with any fixed power of h.
        wanted = min(maxSplits,max(2,ceil(sqrt(E.score(k)))));
        pieces(k) = max(1,min(wanted,floor(ticks/minTicks)));
        blocked(k) = pieces(k) == 1;
    end
    splitTick = tick(k) + round((1:pieces(k)).'*ticks/pieces(k));
    tNew = [tNew; splitTick*Ts]; %#ok<AGROW>
end
tNew(1) = t(1); tNew(end) = t(end);
D = struct('pieces',pieces,'refined',find(pieces>1),'blocked',find(blocked), ...
    'oldNodes',numel(t),'newNodes',numel(tNew),'minInterval',minTicks*Ts);
end

function v = pick(s,f,d)
if isfield(s,f) && ~isempty(s.(f)), v = s.(f); else, v = d; end
end
