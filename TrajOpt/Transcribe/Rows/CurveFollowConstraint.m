function [ceq, GCeq] = CurveFollowConstraint(E, P, wantJac)
%CURVEFOLLOWCONSTRAINT  곡선 따라가기 등식 : 기체가 지도 곡선 위를 달리게 묶음
%   (TrajOpt, 지도 기준 정리형 2026-11-06, MDfiles/04_작업계획.md 4-2 · 4-4 단계 5)
%   [ceq, GCeq] = CURVEFOLLOWCONSTRAINT(E, P, wantJac)
%     E  EVALPOINTSG output : E.Vn (노드 칸), E.Xm (가운데 점 상태),
%        E.cst.cp (제어점 nCp x 2 [x_e h]), E.cst.knots, E.cst.splineP,
%        E.cst.sInflow (순항 속도, 줄을 나누는 값)
%     P  problem (P.L = VAR_INDEX)
%
%   점마다 2 줄 [전방; 고도], 노드 N 개 → 가운데 점 nMid 개 순서 (가운데 점은 prob.curveFollowMid 일 때만)
%     P'(s) * s_d - [u_b cos(th) + w_b sin(th);  u_b sin(th) - w_b cos(th)] = 0
%     = 곡선 방향 x 진행 속도 - 기체 지면 속도
%   출발 s = 0 이 곡선 시작점 → 속도가 매 순간 같으면 위치도 곡선 위
%   줄은 cst.sInflow 로 나눔 (POINTCONSTRAINT 의 줄과 같은 크기)
%   s 는 매듭 범위 (0 ~ 1) 안이어야 함 → 노드 · 가운데 점 s 경계 = 문제 파일 (단계 6)
%
%   기울기 (GCeq = nTot x 줄, FMINCON 방향, 물리 단위 변수)
%     u_b, w_b, theta  지면 속도 식의 미분 (부호 -)
%     s                P''(s) * s_d
%     s_d              P'(s)
%     제어점            N'(s) * s_d  (전방 줄 → L.cp.xe 열, 고도 줄 → L.cp.h 열)
L   = P.L;   cst = E.cst;
nx  = L.nx;   nv = L.nv;   N = L.N;   nMid = L.nMid;   nCp = L.nCp;
if nCp == 0
    error('CurveFollowConstraint:noCurve', 'map transcription needs control points (VAR_INDEX nCp > 0).');
end
% 가운데 점에도 걸지 (2026-11-07) : prob.curveFollowMid (기본 false = 노드만).
%   노드 + 가운데 점 둘 다면 구간마다 미지수 21 vs 등식 20 -> 자유도 1 (이륙 수직 구간 0) 로
%   과구속 -> 11-07 1 단계 풀이가 불가능도 1.16e-2 에서 멈춤. 노드만이면 자유도 3.
useMid = isfield(P.prob, 'curveFollowMid') && ~isempty(P.prob.curveFollowMid) && P.prob.curveFollowMid;
if useMid
    Xall = [E.Vn(1:nx, :), E.Xm];             % nx x (N + nMid) : 노드 → 가운데 점
    nPt  = N + nMid;
else
    Xall = E.Vn(1:nx, :);                     % 노드만
    nPt  = N;
end
ub = Xall(1,:).';   wb = Xall(2,:).';   th = Xall(4,:).';
s  = Xall(L.s,:).';   sd = Xall(L.sd,:).';
ct = cos(th);   st = sin(th);
[~, dP, ddP, ~, dN] = s_to_position(s, cst.cp, cst.knots, cst.splineP);
vg  = [ub.*ct + wb.*st, ub.*st - wb.*ct];      % 지면 속도 [전방, 고도], nPt x 2
R   = (dP .* sd - vg) / cst.sInflow;           % nPt x 2
ceq = reshape(R.', [], 1);                     % [전방 1; 고도 1; 전방 2; 고도 2; ...]
GCeq = [];
if ~wantJac, return, end

base  = [(0:N-1)*nv, nv*N + (0:nMid-1)*nx];    % 점마다 상태 칸 앞 번호 (노드 칸 · 가운데 점 칸)
base  = base(1:nPt);
slots = [1 2 4 L.s L.sd];                      % u_b w_b theta s s_d
iC = zeros(nPt*(10 + 2*nCp), 1);   jC = iC;   vC = iC;   nc = 0;
for i = 1:nPt
    r = 2*(i-1) + (1:2).';
    B = [ -ct(i), -st(i),  ub(i)*st(i) - wb(i)*ct(i), ddP(i,1)*sd(i), dP(i,1)
          -st(i),  ct(i), -ub(i)*ct(i) - wb(i)*st(i), ddP(i,2)*sd(i), dP(i,2) ] / cst.sInflow;
    [iC, jC, vC, nc] = addTripletsG(iC, jC, vC, nc, r, base(i) + slots, B);
    dNi = full(dN(i,:)) * sd(i) / cst.sInflow;
    [iC, jC, vC, nc] = addTripletsG(iC, jC, vC, nc, r(1), L.cp.xe.', dNi);
    [iC, jC, vC, nc] = addTripletsG(iC, jC, vC, nc, r(2), L.cp.h.',  dNi);
end
GCeq = sparse(jC(1:nc), iC(1:nc), vC(1:nc), L.nTot, 2*nPt);
end
