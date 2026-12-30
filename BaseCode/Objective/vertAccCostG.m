function [Z, g] = vertAccCostG(V, P)
%VERTACCCOSTG  상하 가속도 제곱 적분 (PLANOBJECTIVEG 의 wVz 항)
%   [Z, g] = VERTACCCOSTG(V, P)   V 물리 단위, g = nTot x 1
%   Z = sum_j (hd_j+1 - hd_j)^2 / dt_j   [m^2/s^3]  ~ 적분 (d hd/dt)^2 dt
%     점 순서 = 노드 1, 가운데 점 1, 노드 2, ..., 노드 N (간격 = 구간 길이 / 2)
%     hd = u sin(th) - w cos(th) = 상승률 (POINTCONSTRAINT 와 같은 식)
%   감속 + 하강 몫 합만 막는 줄 (고속 최대 감속) 이 꽉 찬 구간에서 감속 · 하강 나누는 몫이
%   노드마다 번갈아 바뀌는 출렁임을 막는 정칙화 (목적이 몫을 정하지 않는 특이 구간형)
L  = P.L;   N = L.N;   nv = L.nv;   nx = L.nx;   nMid = L.nMid;
h  = P.dtk(:);   h = h(1:nMid);
iN = (0:N-1).'*nv;   iM = nv*N + (0:nMid-1).'*nx;
c  = zeros(N + nMid, 1);                      % 점마다 변수 시작 번호 (차례대로)
c(1:2:end) = iN;   c(2:2:end) = iM;
u  = V(c + 1);   w = V(c + 2);   th = V(c + 4);
hd = u.*sin(th) - w.*cos(th);
dt = reshape([h.'/2; h.'/2], [], 1);          % 점 사이 간격
d  = diff(hd);
Z  = sum(d.^2 ./ dt);
if nargout < 2, return, end
gk = 2*d ./ dt;
gh = zeros(N + nMid, 1);   gh(1:end-1) = gh(1:end-1) - gk;   gh(2:end) = gh(2:end) + gk;
g  = zeros(L.nTot, 1);
g(c + 1) = gh .* sin(th);
g(c + 2) = -gh .* cos(th);
g(c + 4) = gh .* (u.*cos(th) + w.*sin(th));
end
