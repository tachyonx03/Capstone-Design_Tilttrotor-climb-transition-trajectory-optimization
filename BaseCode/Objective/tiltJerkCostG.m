function [J, g] = tiltJerkCostG(V, P)
%TILTJERKCOSTG  틸트 명령 저크 (3 차 미분) 제곱 적분 (PLANOBJECTIVEG 의 wTiltJerk 항)
%   [J, g] = TILTJERKCOSTG(V, P)   V 물리 단위, g = nTot x 1
%   노드 틸트 명령 c_k, 노드 시각 t_k 에서 3 차 나눗셈 차분 f[k..k+3] 로 저크 = 6 f[k..k+3]
%   J = sum_k (6 f[k..k+3])^2 (t_k+3 - t_k)/3   [rad^2/s^5]  ~ 적분 (d^3 c/dt^3)^2 dt
%   제약이 켜지고 꺼지는 곳에서 틸트 각가속도가 계단처럼 튀는 것 (틸트 각속도 꺾임) 을 무디게 하는 정칙화
L  = P.L;   N = L.N;   nv = L.nv;
iC = (0:N-1).'*nv + L.nx + L.nz + 3;
t  = [0; cumsum(P.dtk(:))];   t = t(1:N);
c  = V(iC);
D3 = jerkOperator(t);
w  = (t(4:end) - t(1:end-3)) / 3;
j3 = 6*(D3*c);
J  = sum(w .* j3.^2);
if nargout < 2, return, end
g  = zeros(L.nTot, 1);
g(iC) = 12 * (D3.' * (w .* j3));
end

function D3 = jerkOperator(t)
% 3 차 나눗셈 차분 f[k..k+3] = D3 c  (간격이 고르지 않은 격자)
n  = numel(t);
h  = diff(t);
D1 = spdiags([-1./h, 1./h], [0 1], n-1, n);                       % f[k,k+1]
d2 = t(3:end) - t(1:end-2);
D2 = spdiags([-1./d2, 1./d2], [0 1], n-2, n-1) * D1;              % f[k..k+2]
d3 = t(4:end) - t(1:end-3);
D3 = spdiags([-1./d3, 1./d3], [0 1], n-3, n-2) * D2;              % f[k..k+3]
end
