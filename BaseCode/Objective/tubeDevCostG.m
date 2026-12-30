function [D, g] = tubeDevCostG(V, P)
%TUBEDEVCOSTG  위치 - 곡선 거리 제곱의 시간 평균 (위치 통로 문제의 목적 항, PLANOBJECTIVEG 의 wDev 항)
%   [D, g] = TUBEDEVCOSTG(V, P)   V 물리 단위, g = nTot x 1
%   D = sum_i w_i |d_i|^2 / (T tube^2)   [-]
%     d_i = 위치 - P(s) : POSITIONTUBEG 의 통로 줄과 같은 점 (노드 + 가운데 점, 가운데 점 위치 = 에르미트)
%     w_i = 심프슨 무게 (노드 h/6 씩, 가운데 점 4h/6), T = 계획 전체 시간
%     -> 통로 끝에 늘 붙어 있으면 1, 곡선 위면 0
%   통로 (|d| <= tube) 는 안에 있기만 하면 거리가 공짜라 위치가 곡선과 떨어져 출렁여도 목적이 모름.
%   경로 추종 제어 (MPCC) 의 윤곽 오차 제곱 벌점과 같은 생각으로 거리를 목적에 넣음 (통로 줄은 그대로)
%   통로 줄 c = (|d|^2 - tube^2) / (2 tube) 를 되씀 : |d|^2 = 2 tube c + tube^2, 기울기 = 2 tube dc
L = P.L;   N = L.N;   nv = L.nv;   nx = L.nx;   nMid = L.nMid;
D = 0;   g = zeros(L.nTot, 1);
if ~(isfield(L, 'nPos') && L.nPos > 0), return, end
tube = P.prob.curveTube;
cst  = P.cst;   cst.cp = [V(L.cp.xe), V(L.cp.h)];
E = struct('cst', cst, 'pos', [V(L.pos.xe).'; V(L.pos.h).'], ...
           'Vn', reshape(V(1:nv*N), nv, N), 'Xm', reshape(V(nv*N + (1:nx*nMid)), nx, nMid));
[~, c, ~, GC] = positionTubeG(E, P, nargout > 1);
h  = P.dtk(:).';   h = h(1:nMid);
wN = zeros(1, N);   wN(1:end-1) = h/6;   wN(2:end) = wN(2:end) + h/6;
w  = [wN, 4*h/6].';
sc = 1 / (sum(h) * tube^2);
D  = sc * (w.' * (2*tube*c + tube^2));
if nargout > 1, g = sc * 2*tube * (GC * w); end
end
