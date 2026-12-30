function t = segmentMeshG(segment)
%SEGMENTMESHG Relative node times for takeoff, landing or settling.
% .mesh is optional and always spans [0, .T]; .n retains the uniform default.
if isfield(segment,'mesh') && ~isempty(segment.mesh)
    t = segment.mesh(:);
    if numel(t) < 2 || any(~isfinite(t)) || any(diff(t) <= 0) || ...
            abs(t(1)) > 1e-10 || abs(t(end)-segment.T) > 1e-10
        error('segmentMeshG:mesh', 'Segment mesh must increase from 0 to segment.T.');
    end
    t(1) = 0; t(end) = segment.T;
else
    if segment.n < 1 || segment.n ~= round(segment.n)
        error('segmentMeshG:n', 'Segment n must be a positive integer.');
    end
    t = linspace(0,segment.T,segment.n+1).';
end
end
