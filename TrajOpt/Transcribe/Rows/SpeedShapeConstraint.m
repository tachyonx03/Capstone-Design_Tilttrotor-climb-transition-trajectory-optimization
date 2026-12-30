function [c, GC] = SpeedShapeConstraint(E, P, wantJac)
%SPEEDSHAPECONSTRAINT  대기속력 모양 줄 (모두 <= 0) : 감속 금지 · 저크 상한 (2026-11-26)
%   [c, GC] = SPEEDSHAPECONSTRAINT(E, P, wantJac)     E = EVALPOINTSG (노드 블록 Vn, 상태 변화율 F, 기울기 Jn)
%   속력 = 노드 대기속력 크기 V_k = sqrt(u^2 + w^2)  (무풍 계획 = 유도기가 받는 기준 속력)
%   노드 범위 P.speedShape.nodes (PLAN_PROBLEM) : 천이 = 관문 ~ 끝, 역천이 = 처음 ~ 관문
%     1  단조 (prob.speedMono)    : sg (V_k - V_k+1) - tol <= 0
%                                   sg = +1 천이 (관문 뒤 안 줄어듦), -1 역천이 (관문 앞 안 늘어남), tol = prob.speedMonoTol
%        관문 뒤 상승을 줄이며 수평 속도가 덜 붙어 대기속력이 꺼지는 것 (v3 · v4tj : 3.1 ~ 3.4 -> 1.4 m/s) 을 막음
%     2  저크 (prob.speedJerkMax) : +- (a_k+1 - a_k) / (dt_k jMax) - 1 <= 0
%        a_k = dV/dt = (u du/dt + w dw/dt) / V  : 노드의 운동방정식 값 (E.F).  노드 속력의 3 차 차분은
%        촘촘한 격자 (0.06 s) 에서 작은 오차를 키워 (같은 곳 1.4 -> 19.6 m/s^3) 쓰지 않음
%        가속 띠 (speedRate) 끝에서 끝으로 1 초 만에 넘어가는 첨점 (13.5 m/s, 26 s) 을 경사로로 바꿈
%   자유 T : 구간 시간 P.dtk 가 T 를 따라 바뀜 -> NONLINEARCONSTRAINTS 의 T 중앙 차분이 처리
%   GC = nTot x 줄 (FMINCON 방향)
c = zeros(0, 1);   GC = sparse(P.L.nTot, 0);
if ~isfield(P, 'speedShape') || isempty(P.speedShape), return, end
S  = P.speedShape;   L = P.L;   nv = L.nv;
k  = S.nodes(:);   nK = numel(k);   b = (k - 1)*nv;
u  = E.Vn(1, k).';   w = E.Vn(2, k).';
f1 = E.F(1, k).';    f2 = E.F(2, k).';
Vk = sqrt(u.^2 + w.^2 + 1e-8);
cM = zeros(0, 1);   cJ = zeros(0, 1);   i1 = (1:nK-1).';
if S.mono && nK >= 2
    cM = S.sg*(Vk(i1) - Vk(i1 + 1)) - S.tol;
end
jOn = ~isempty(S.jMax) && S.jMax > 0 && nK >= 2;
if jOn
    a   = (u.*f1 + w.*f2) ./ Vk;
    dtj = reshape(P.dtk(k(i1)), [], 1);
    j   = (a(i1 + 1) - a(i1)) ./ (dtj * S.jMax);
    cJ  = [j - 1; -j - 1];
end
c = [cM; cJ];
if ~wantJac, return, end
GM = sparse(L.nTot, 0);   GJ = sparse(L.nTot, 0);
if ~isempty(cM)
    nM = numel(cM);   r = (1:nM).';
    du = u ./ Vk;   dw = w ./ Vk;
    GM = sparse([b(i1) + 1; b(i1) + 2; b(i1 + 1) + 1; b(i1 + 1) + 2], [r; r; r; r], ...
                S.sg*[du(i1); dw(i1); -du(i1 + 1); -dw(i1 + 1)], L.nTot, nM);
end
if jOn
    % d a_k / d (노드 블록 k) : (u J1 + w J2) / V + e_u (f1 - a u / V) / V + e_w (f2 - a w / V) / V
    Ga = zeros(nv, nK);
    for q = 1:nK
        Jq = E.Jn{k(q)};
        g  = (u(q)*Jq(1, :) + w(q)*Jq(2, :)).' / Vk(q);
        g(1) = g(1) + (f1(q) - a(q)*u(q)/Vk(q)) / Vk(q);
        g(2) = g(2) + (f2(q) - a(q)*w(q)/Vk(q)) / Vk(q);
        Ga(:, q) = g;
    end
    nJ = numel(i1);   s = 1 ./ (dtj * S.jMax);
    rr = repmat(1:nJ, nv, 1);   ii = (1:nv).';
    row1 = b(i1).' + ii;   row2 = b(i1 + 1).' + ii;      % nv x nJ
    G1 = sparse([row2(:); row1(:)], [rr(:); rr(:)], ...
                [reshape(Ga(:, i1 + 1).*s.', [], 1); reshape(-Ga(:, i1).*s.', [], 1)], L.nTot, nJ);
    GJ = [G1, -G1];
end
GC = [GM, GJ];
end
