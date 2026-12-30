function knots = bspline_knots(edges, nSeg, p, mult)
% 매듭 줄 만들기 : 양 끝 (p+1) 번 겹침 + 안쪽 경계마다 매듭 mult 번 + 경계 사이 등분
%   edges  경계 값 [시작 ... 끝], 증가. 시각 또는 진행 위치 s
%          (예 시각 [0 12 38] = 시작 · 이륙 관문 · 끝 / s [0 0.066 1] = 시작 · 관문 · 끝)
%   nSeg   경계 사이마다 구간 수, numel(edges) - 1 개 (예 [2 8])
%   p      차수
%   mult   안쪽 경계마다 겹침 횟수, numel(edges) - 2 개 (생략하면 전부 1 = 옛 동작)
%          겹침 m → 그 경계에서 (p - m) 번 미분까지 이어짐 (예 5 차 · 3 겹 = C2)
%   제어점 수 = sum(nSeg) + sum(mult - 1) + p
%   예 : bspline_knots([0 0.066 1], [1 1], 5, 3) → [0 x6, 0.066 x3, 1 x6], 제어점 9
edges = edges(:).';   nSeg = nSeg(:).';
if numel(edges) < 2 || any(diff(edges) <= 0)
    error('bspline_knots:edges', 'edges must have 2 or more increasing values.');
end
if numel(nSeg) ~= numel(edges) - 1
    error('bspline_knots:nSeg', 'need one interval count per gap between edges (%d).', numel(edges) - 1);
end
if any(nSeg < 1) || any(nSeg ~= round(nSeg))
    error('bspline_knots:nSeg', 'interval counts must be positive integers.');
end
if nargin < 4 || isempty(mult), mult = ones(1, numel(edges) - 2); end
mult = mult(:).';
if numel(mult) ~= numel(edges) - 2
    error('bspline_knots:mult', 'need one multiplicity per inner edge (%d).', numel(edges) - 2);
end
if any(mult < 1) || any(mult > p) || any(mult ~= round(mult))
    error('bspline_knots:mult', 'multiplicities must be integers in 1 ... p (%d).', p);
end
inner = [];
for j = 1:numel(nSeg)
    a = linspace(edges(j), edges(j+1), nSeg(j) + 1);
    inner = [inner, a(2:end-1)]; %#ok<AGROW>                          % 경계 사이 등분점
    if j < numel(nSeg)
        inner = [inner, repmat(edges(j+1), 1, mult(j))]; %#ok<AGROW>  % 안쪽 경계를 mult 번
    end
end
knots = [repmat(edges(1), 1, p+1), inner, repmat(edges(end), 1, p+1)];
end
