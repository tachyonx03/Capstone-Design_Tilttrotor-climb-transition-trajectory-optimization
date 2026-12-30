function [ceq, info] = defectsCasadi(V, P, o)
%DEFECTSCASADI  운동방정식 등식 줄 (HSDEFECTSG) 의 CasADi 판. 같은 Hermite-Simpson 식.
%   [ceq, info] = DEFECTSCASADI(V, P, o)
%     V     casadi.MX, P.L.nTot x 1, 물리 단위 (VAR_INDEX 배치)
%     P     문제 구조체 (TRANSITION_PROBLEM · BACK_TRANSITION_PROBLEM 의 출력)
%     o     PLANTCASADI 의 선택 설정
%     ceq   casadi.MX, 줄 순서 · 크기 조정 = HSDEFECTSG 와 같음 (구간마다 16 줄)
%             1 ~ 6    x_m - (x_k + x_k+1)/2 - (h/8)(f_k - f_k+1)
%             7 ~ 12   x_k+1 - x_k - (h/6)(f_k + 4 f_m + f_k+1)
%             13 ~ 16  구동기 지연의 정확해
%     info  .plant 기체 함수, .interval 구간 하나의 함수
%   자유 시간 (P.L.T > 0) : 구간 시간 = TIMEGRIDG (T 의 1 차식)
%
%   See also HSDEFECTSG, EVALPOINTSG, PLANTCASADI, COMMANDLAGCOEFG.

if nargin < 3, o = struct(); end
L = P.L;   nx = L.nx;   nz = L.nz;   nv = L.nv;   nX = L.nX;   N = L.N;   nM = L.nMid;
P = timeGridG(V, P);
F = plantCasadi(P.p, o);

%% 구간마다 값 : [h; 가운데 (a b 명령비율); 끝 (a b)]
h = reshape(P.dtk(1:nM), 1, nM);
[ah, bh, fh] = lagCasadi(h, P, 0.5);
[aL, bL]     = lagCasadi(h, P, 1);
C = [h; ah; bh; fh; aL; bL];

%% 구간 하나
vk = casadi.SX.sym('vk', nv);   v1 = casadi.SX.sym('v1', nv);
xm = casadi.SX.sym('xm', nx);   c  = casadi.SX.sym('c', size(C, 1));
h  = c(1);   ah = c(1 + (1:nz));   bh = c(1 + nz + (1:nz));   fh = c(2 + 2*nz);
aL = c(2 + 2*nz + (1:nz));   bL = c(2 + 3*nz + (1:nz));
zk = vk(nx + (1:nz));   z1 = v1(nx + (1:nz));
uk = vk(L.cmdOf);       u1 = v1(L.cmdOf);           % 구동기 상태 순서로 놓은 명령
zm = ah.*zk + (1 - ah - bh).*uk + bh.*u1;
am = (1 - fh)*vk(L.as) + fh*v1(L.as);
fk = rate(F, vk(1:nx), zk, vk(L.as));
f1 = rate(F, v1(1:nx), z1, v1(L.as));
fm = rate(F, xm, zm, am);
xk = vk(1:nx);   x1 = v1(1:nx);
sx = P.one(1:nx);   sz = P.one(nx + (1:nz));
r  = [ (xm - (xk + x1)/2 - (h/8)*(fk - f1)) ./ sx
       (x1 - xk - (h/6)*(fk + 4*fm + f1)) ./ sx
       (z1 - aL.*zk - (1 - aL - bL).*uk - bL.*u1) ./ sz ];
D  = casadi.Function('interval', {vk, v1, xm, c}, {r});

%% 전 구간
Vn  = reshape(V(1:nv*N), nv, N);
Xm  = reshape(V(nv*N + (1:nx*nM)), nx, nM);
R   = D.map(nM);
ceq = reshape(R(Vn(:, 1:N-1), Vn(:, 2:N), Xm, C), (2*nx + nz)*nM, 1);
info = struct('plant', F, 'interval', D);
end

function f = rate(F, x, z, as)
%RATE  상태 변화율 6 개. 5 · 6 번째는 지도 진행 : ds/dt = s_d, d(s_d)/dt = a_s
xd = F(x, z([2 3 1 4]));                            % 구동기 상태 [틸트 앞 뒤 엘리베이터] -> [앞 뒤 틸트 엘리베이터]
f  = [xd(1:4); x(6); as];
end
