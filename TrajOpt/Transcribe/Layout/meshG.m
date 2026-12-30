function [tk, seg] = meshG(tTrans, front, back)
%MESHG  The plan's time grid: the transition mesh with whole segments joined
%   on (TrajOpt, 1-1).
%   [tk, seg] = MESHG(tTrans, front, back)
%     tTrans  transition mesh [s], column, starting at 0 and increasing
%     front   segment put IN FRONT of the transition (the takeoff), [] for none
%     back    cell of segments appended in order after it (landing, settle),
%             {} for none; an empty entry is skipped
%   A segment is a struct with T [s] and n (intervals), meshed by SEGMENTMESHG.
%
%   seg.front.idx    nodes of the front segment (1 : n+1), [] without one
%   seg.front.n      its interval count as meshed
%   seg.transEnd     last node of the transition
%   seg.back(j).idx  nodes of back segment j, the joint node included
%   seg.back(j).n    its interval count as meshed
%
%   The arithmetic is the 2026-10-07 optimisers' own (front.T + tTrans(2:end),
%   tk(end) + tS(2:end)), so the nodes are bit for bit the same.
tk  = tTrans(:);
seg = struct('front', struct('idx', [], 'n', []), 'transEnd', [], ...
             'back', struct('idx', {}, 'n', {}));
if ~isempty(front)
    tO = segmentMeshG(front);
    n  = numel(tO) - 1;
    tk = [tO; front.T + tk(2:end)];
    seg.front = struct('idx', 1 : n + 1, 'n', n);
end
seg.transEnd = numel(tk);
for j = 1:numel(back)
    if isempty(back{j}), continue, end
    j0 = numel(tk);
    tS = segmentMeshG(back{j});
    tk = [tk; tk(end) + tS(2:end)]; %#ok<AGROW>
    seg.back(end+1) = struct('idx', j0 : numel(tk), 'n', numel(tS) - 1);
end
end
