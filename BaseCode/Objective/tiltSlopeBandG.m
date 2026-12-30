function [J, g] = tiltSlopeBandG(V, P)
%TILTSLOPEBANDG  틸트/속력 기울기가 상한의 bandStart (0.9) 를 넘는 만큼 벌점 (PLANOBJECTIVEG 의 wSlopeBand 항)
%   [J, g] = TILTSLOPEBANDG(V, P)   V 물리 단위, g = nTot x 1.  자유 틸트 ('free') 에서만 의미 있음
%   쌍 = TILTFREECONSTRAINT 의 기울기 줄과 같은 이웃 노드 쌍
%   넘는 양 e = sg [(틸트_1 - 틸트_2) - b S (v_1 - v_2)]   (sg = +1 역천이, -1 천이, b = prob.bandStart, S = 기울기 상한)
%   J = sum max(e, 0)^2 / (1 deg)^2   -> 상한 근처에 붙어 가는 구간을 서서히 다가가게 함 (한계 근접 벌점의 기울기판)
J = 0;   g = zeros(P.L.nTot, 1);
if ~isfield(P.tiltTab, 'mode') || ~strcmpi(P.tiltTab.mode, 'free'), return, end
L  = P.L;   nv = L.nv;   iTilt = L.nx + L.nz + 3;   T = P.tiltTab;
S  = P.prob.tiltTabSlopeMax;   b = 0.9;
if isfield(P.prob, 'bandStart') && ~isempty(P.prob.bandStart), b = P.prob.bandStart; end
sg = 1;   if ~isfield(P.prob, 'landing'), sg = -1; end
k  = T.nodes(:);
isT = false(L.N, 1);   isT(k) = true;   km = find(isT(1:end-1) & isT(2:end));
pr = [km, km + 1];
edge = ~isfield(P.prob, 'tiltFreeEdge') || isempty(P.prob.tiltFreeEdge) || P.prob.tiltFreeEdge;
if edge
    a = k(k > 1 & ~isT(max(k - 1, 1)));   e = k(k < L.N & ~isT(min(k + 1, L.N)));
    pr = [pr; a - 1, a; e, e + 1];
end
if isempty(pr), return, end
bp1 = (pr(:, 1) - 1)*nv;   bp2 = (pr(:, 2) - 1)*nv;
[v1, d1u, d1w, d1t] = TiltScheduleSpeed(V(bp1 + 1), V(bp1 + 2), V(bp1 + 4), 'horizontal');
[v2, d2u, d2w, d2t] = TiltScheduleSpeed(V(bp2 + 1), V(bp2 + 2), V(bp2 + 4), 'horizontal');
ex = sg*((V(bp1 + iTilt) - V(bp2 + iTilt)) - b*S*(v1 - v2));
d1 = deg2rad(1);
pe = max(ex, 0);
J  = sum(pe.^2) / d1^2;
if nargout < 2 || ~any(pe > 0), return, end
q  = 2*sg*pe / d1^2;
g  = accumarray([bp1 + iTilt; bp2 + iTilt; bp1 + 1; bp1 + 2; bp1 + 4; bp2 + 1; bp2 + 2; bp2 + 4], ...
                [q; -q; -b*S*q.*d1u; -b*S*q.*d1w; -b*S*q.*d1t; b*S*q.*d2u; b*S*q.*d2w; b*S*q.*d2t], [L.nTot, 1]);
end
