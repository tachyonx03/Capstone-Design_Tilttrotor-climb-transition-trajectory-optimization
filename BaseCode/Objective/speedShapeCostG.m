function [A, gA, Jk, gJ, D, gD] = speedShapeCostG(V, P)
%SPEEDSHAPECOSTG  대기속력 모양 벌점 (PLANOBJECTIVEG 의 wSpdAcc · wSpdJerk · wDecel 항, 2026-11-26)
%   [A, gA, Jk, gJ, D, gD] = SPEEDSHAPECOSTG(V, P)   V 물리 단위, g = nTot x 1
%   딱딱한 가속 띠 · 감속 금지 · 저크 상한 대신 쓰는 부드러운 벌점 (선호는 벌점, 딱딱한 제약은 물리 한계만)
%   점 = 노드 · 가운데 점 차례 (VERTACCCOSTG 와 같은 순서, 간격 = 구간 길이 / 2)
%   범위 = P.speedRange 의 노드 사이 (PLAN_PROBLEM : 천이 관문 ~ 끝, 역천이 처음 ~ 관문)
%   V_i = sqrt(u^2 + w^2) (무풍 대기속력 = 유도기 기준 속력),  a_j = (V_j+1 - V_j) / dt_j
%   A  = sum a_j^2 dt_j                                ~ 적분 a^2 dt          [m^2/s^3]  가속을 고르게
%   Jk = sum (a_j+1 - a_j)^2 / tau_j,  tau_j = (dt_j + dt_j+1)/2   ~ 적분 (da/dt)^2 dt  [m^2/s^5]  가속을 천천히
%   D  = sum max(-sg a_j, 0)^2 dt_j                    ~ 적분 (감속)^2 dt     [m^2/s^3]  관문 뒤 꺼짐 막기
%        sg = +1 천이 (감속을 벌함), -1 역천이 (재가속을 벌함)
nT = P.L.nTot;
A = 0;   Jk = 0;   D = 0;   gA = zeros(nT, 1);   gJ = gA;   gD = gA;
if ~isfield(P, 'speedRange') || numel(P.speedRange) < 2, return, end
L  = P.L;   N = L.N;   nv = L.nv;   nx = L.nx;
k  = P.speedRange(:);   nK = numel(k);
h  = P.dtk(:);   h = h(k(1:end-1));
iN = (k - 1)*nv;   iM = nv*N + (k(1:end-1) - 1)*nx;
n  = 2*nK - 1;   c = zeros(n, 1);
c(1:2:end) = iN;   c(2:2:end) = iM;
u  = V(c + 1);   w = V(c + 2);
Vp = sqrt(u.^2 + w.^2 + 1e-8);
dt = reshape([h.'/2; h.'/2], [], 1);              % 점 사이 간격 (n-1)
sg = 1;   if isfield(P.prob, 'landing'), sg = -1; end
dV = diff(Vp);   a = dV ./ dt;
A  = sum(a.^2 .* dt);
m  = max(-sg*dV, 0);
D  = sum(m.^2 ./ dt);
tau = (dt(1:end-1) + dt(2:end)) / 2;
e  = diff(a);
Jk = sum(e.^2 ./ tau);
% 기울기 : 점 속력 -> u, w
Dm = spdiags([-ones(n-1, 1), ones(n-1, 1)], [0 1], n-1, n);
dA_dV = Dm.' * (2*a);                              % d(sum dV^2/dt)/dV = Dm' (2 dV/dt)
dD_dV = Dm.' * (-2*sg*m ./ dt);
De = spdiags([-ones(n-2, 1), ones(n-2, 1)], [0 1], n-2, n-1);
dJ_da = De.' * (2*e ./ tau);
dJ_dV = Dm.' * (dJ_da ./ dt);
du = u ./ Vp;   dw = w ./ Vp;
gA(c + 1) = dA_dV .* du;   gA(c + 2) = dA_dV .* dw;
gD(c + 1) = dD_dV .* du;   gD(c + 2) = dD_dV .* dw;
gJ(c + 1) = dJ_dV .* du;   gJ(c + 2) = dJ_dV .* dw;
end
