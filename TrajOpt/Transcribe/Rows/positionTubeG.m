function [ceq, c, GCeq, GC] = positionTubeG(E, P, wantJac)
%POSITIONTUBEG  위치 상태 + 곡선 통로 (TrajOpt, 2026-11-07, 사용자 결정 "보통 방식")
%   [ceq, c, GCeq, GC] = POSITIONTUBEG(E, P, wantJac)
%     E  EVALPOINTSG output (E.pos = 노드 위치 [xe; h] 2 x N, E.Vn, E.Xm, E.cst.cp)
%     P  problem (P.L : L.pos.xe / L.pos.h, P.dtk, P.prob.curveTube [m])
%   위치 = 지면 속도를 적분한 실제 상태. 곡선 P(s) 와의 차이를 +-tube 안으로 묶음
%   (MPCC 드론 레이싱 · 터널 따라가기 · 옛 전사의 이륙 xBand 와 같은 방식).
%   옛 곡선 따라가기 (CURVEFOLLOWCONSTRAINT, 속도 등식 또는 속도 띠) 를 대신함
%
%   ceq  구간마다 2 줄 [전방; 고도], 단위 m (위반 1e-6 = 1 마이크로미터)
%          pos_k+1 - pos_k - (h/6) (v_k + 4 v_m + v_k+1) = 0      심프슨 (운동방정식과 같은 규칙)
%          v = [u cos th + w sin th;  u sin th - w cos th] = 지면 속도, v_m 은 가운데 점 변수 (E.Xm)
%   c    노드 N 개 다음 가운데 점 nMid 개, 점마다 1 줄 (|d|^2 - tube^2) / (2 tube) <= 0  [m]
%          d = 위치 - P(s) (2 줄 [xe; h]), 곧 곡선 위 점과의 거리 <= tube (원 모양 통로, 사용자 결정
%          2026-11-07 : 축마다 상자 대신 거리. 경로를 따라 밀린 양은 s 가 흡수 -> 사실상 수직 거리 제한).
%          경계 근처에서 줄 값 ~ |d| - tube [m].  가운데 점 위치 = 에르미트
%          (pos_k + pos_k+1)/2 + (h/8) (v_k - v_k+1), 가운데 점 s = 가운데 점 변수 (E.Xm 5 줄)
%   GCeq, GC  nTot x 줄 (FMINCON 방향, 물리 단위 변수), 손 미분
L    = P.L;   cst = E.cst;
nx   = L.nx;   nv = L.nv;   N = L.N;   nMid = L.nMid;   nTot = L.nTot;   nCp = L.nCp;
tube = P.prob.curveTube;
h    = P.dtk(:).';   h = h(1:nMid);                 % 1 x nMid
pos  = E.pos;                                      % 2 x N [xe; h]
Xn   = E.Vn(1:nx, :);   Xm = E.Xm;
[vN, nU, nW, nT] = groundVel(Xn);                  % 2 x N 와 그 미분
[vM, mU, mW, mT] = groundVel(Xm);                  % 2 x nMid

% ---- 위치 적분 등식 --------------------------------------------------------
R   = pos(:, 2:end) - pos(:, 1:end-1) - (h/6) .* (vN(:, 1:end-1) + 4*vM + vN(:, 2:end));
ceq = R(:);                                        % [xe 1; h 1; xe 2; h 2; ...]

% ---- 통로 부등식 ------------------------------------------------------------
sN = Xn(L.s, :).';   sM = Xm(L.s, :).';
pM = 0.5*(pos(:, 1:end-1) + pos(:, 2:end)) + (h/8) .* (vN(:, 1:end-1) - vN(:, 2:end));
[PN, dPN, ~, BN] = s_to_position(sN, cst.cp, cst.knots, cst.splineP);   % BN = 섞는 비율 N(s)
[PM, dPM, ~, BM] = s_to_position(sM, cst.cp, cst.knots, cst.splineP);
dN = pos - PN.';                                   % 2 x N
dM = pM  - PM.';                                   % 2 x nMid
c  = ([sum(dN.^2, 1), sum(dM.^2, 1)].' - tube^2) / (2*tube);
GCeq = [];   GC = [];
if ~wantJac, return, end

% ---- 등식 기울기 -----------------------------------------------------------
I2  = eye(2);
iE = zeros(22*nMid, 1);   jE = iE;   vE = iE;   ne = 0;
for k = 1:nMid
    r  = 2*(k-1) + (1:2).';
    [iE, jE, vE, ne] = addTripletsG(iE, jE, vE, ne, r, [L.pos.xe(k), L.pos.h(k)],     -I2);
    [iE, jE, vE, ne] = addTripletsG(iE, jE, vE, ne, r, [L.pos.xe(k+1), L.pos.h(k+1)],  I2);
    [iE, jE, vE, ne] = addTripletsG(iE, jE, vE, ne, r, (k-1)*nv + [1 2 4], ...
                                    -(h(k)/6) * [nU(:,k), nW(:,k), nT(:,k)]);
    [iE, jE, vE, ne] = addTripletsG(iE, jE, vE, ne, r,  k   *nv + [1 2 4], ...
                                    -(h(k)/6) * [nU(:,k+1), nW(:,k+1), nT(:,k+1)]);
    [iE, jE, vE, ne] = addTripletsG(iE, jE, vE, ne, r, nv*N + (k-1)*nx + [1 2 4], ...
                                    -(4*h(k)/6) * [mU(:,k), mW(:,k), mT(:,k)]);
end
GCeq = sparse(jE(1:ne), iE(1:ne), vE(1:ne), nTot, 2*nMid);

% ---- 통로 기울기 : d(줄)/d(d) = d' / tube (1 x 2), 그 뒤 d 의 미분 -------------
nPer = 2 + 1 + 2*nCp + 6 + 2;
iC = zeros(nPer*(N + nMid), 1);   jC = iC;   vC = iC;   nc = 0;
cpX = L.cp.xe.';   cpH = L.cp.h.';
for i = 1:N
    gv = dN(:,i).' / tube;
    [iC, jC, vC, nc] = addTripletsG(iC, jC, vC, nc, i, [L.pos.xe(i), L.pos.h(i)], gv);
    [iC, jC, vC, nc] = addTripletsG(iC, jC, vC, nc, i, (i-1)*nv + L.s, -gv*dPN(i,:).');
    b = full(BN(i,:));
    [iC, jC, vC, nc] = addTripletsG(iC, jC, vC, nc, i, cpX, -gv(1)*b);
    [iC, jC, vC, nc] = addTripletsG(iC, jC, vC, nc, i, cpH, -gv(2)*b);
end
for k = 1:nMid
    r  = N + k;
    gv = dM(:,k).' / tube;
    [iC, jC, vC, nc] = addTripletsG(iC, jC, vC, nc, r, [L.pos.xe(k), L.pos.h(k)],     0.5*gv);
    [iC, jC, vC, nc] = addTripletsG(iC, jC, vC, nc, r, [L.pos.xe(k+1), L.pos.h(k+1)], 0.5*gv);
    [iC, jC, vC, nc] = addTripletsG(iC, jC, vC, nc, r, (k-1)*nv + [1 2 4], ...
                                    gv * ((h(k)/8) * [nU(:,k), nW(:,k), nT(:,k)]));
    [iC, jC, vC, nc] = addTripletsG(iC, jC, vC, nc, r,  k   *nv + [1 2 4], ...
                                    gv * (-(h(k)/8) * [nU(:,k+1), nW(:,k+1), nT(:,k+1)]));
    [iC, jC, vC, nc] = addTripletsG(iC, jC, vC, nc, r, nv*N + (k-1)*nx + L.s, -gv*dPM(k,:).');
    b = full(BM(k,:));
    [iC, jC, vC, nc] = addTripletsG(iC, jC, vC, nc, r, cpX, -gv(1)*b);
    [iC, jC, vC, nc] = addTripletsG(iC, jC, vC, nc, r, cpH, -gv(2)*b);
end
GC = sparse(jC(1:nc), iC(1:nc), vC(1:nc), nTot, N + nMid);
end

%% ------------------------------------------------------------------------
function [v, dU, dW, dT] = groundVel(X)
%GROUNDVEL  지면 속도 [전방; 고도] 와 u_b · w_b · theta 미분 (모두 2 x 점 수)
u = X(1,:);   w = X(2,:);   ct = cos(X(4,:));   st = sin(X(4,:));
v  = [u.*ct + w.*st;  u.*st - w.*ct];
dU = [ct; st];
dW = [st; -ct];
dT = [-u.*st + w.*ct;  u.*ct + w.*st];
end
