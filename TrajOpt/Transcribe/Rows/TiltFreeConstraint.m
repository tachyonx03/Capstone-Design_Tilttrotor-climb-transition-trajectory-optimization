function [c, GC] = TiltFreeConstraint(V, P, wantJac)
%TILTFREECONSTRAINT  표 없이 틸트를 노드마다 자유로 둘 때 (prob.tiltTabMode = 'free') 의 줄 (모두 <= 0).
%   [c, GC] = TILTFREECONSTRAINT(V, P, wantJac)
%   표 대신 : 틸트 한 방향 (RATEROWSG, 항상 켜짐) + 수평 속력 단조 (speedRate 최소 감속) 이면 틸트가 속력의 함수
%   -> 표는 해에서 뽑음.  여기서는 표가 하던 제약만 노드 · 가운데 점에 직접 검
%     1  코리도어 봉투 : 틸트 <= U(v), 틸트 >= Lw(v)   (노드 + 양 끝이 자유 노드인 구간의 가운데 점)
%        U(v)  = min_{v' <= v} [위 경계(v')  + S (v - v')]   (코리도어 위 경계 + 기울기 상한을 합친 선, 끊김 없음)
%        Lw(v) = max_{v' >= v} [아래 경계(v') - S (v' - v)]
%        P.tiltTab.Vs · Uf · Lf (PLAN_PROBLEM 이 만듦), 선형 보간
%     2  기울기 : 이웃 노드 쌍에서 sg [(틸트_k - 틸트_k+1) - S (v_k - v_k+1)] <= eps   (S = prob.tiltTabSlopeMax)
%        sg = +1 역천이 (속력 · 틸트가 함께 줄어듦), -1 천이 (함께 늘어남)
%        쌍 = 이웃 자유 노드 + 자유 노드와 붙은 고정 노드 (역천이 처음 90 · 끝 0, 천이 처음 0 · 끝 90 고정, prob.tiltFreeEdge 기본 true)
%        -> 속력이 안 바뀌면 틸트도 못 바뀜이 처음부터 끝까지 걸림 (격자를 쪼개도 같은 규칙)
%        eps = prob.tiltTabMidTol (속력이 아주 조금 멈칫해도 줄이 막히지 않게)
%   v = 수평 속력 (TILTSCHEDULESPEED 'horizontal'), 가운데 점 명령 = 앞뒤 명령의 시간 직선 (COMMANDLAGCOEFG 비율)
%   GC = nTot x 줄 (FMINCON 방향)
L = P.L;   nv = L.nv;   iTilt = L.nx + L.nz + 3;   T = P.tiltTab;
S = P.prob.tiltTabSlopeMax;
sg = 1;   if ~isfield(P.prob, 'landing'), sg = -1; end   % 천이 (착륙 구간 없음) : 속력 · 틸트가 함께 늘어남
ep = 0;   if isfield(P.prob, 'tiltTabMidTol') && ~isempty(P.prob.tiltTabMidTol), ep = P.prob.tiltTabMidTol; end
k  = T.nodes(:);   nR = numel(k);   b = (k - 1)*nv;
[vk, dvu, dvw, dvth] = TiltScheduleSpeed(V(b + 1), V(b + 2), V(b + 4), 'horizontal');
[Uk, dUk] = env(T.Vs, T.Uf, vk);   [Lk, dLk] = env(T.Vs, T.Lf, vk);
tk = V(b + iTilt);
useL = max(T.Lf) > 1e-12;                 % 아래 경계가 전부 0 (역천이) 이면 변수 범위 (틸트 >= 0) 와 같은 줄 -> 뺌
cU = tk - Uk;   cL = Lk - tk;
if ~useL, cL = zeros(0, 1); end
% 가운데 점
isT = false(L.N, 1);   isT(k) = true;   km = find(isT(1:end-1) & isT(2:end));   nM = numel(km);
cUm = zeros(0, 1);   cLm = cUm;
if nM > 0
    tauL = lagTauG(P.p);   dtk = P.dtk(:);   fm = zeros(nM, 1);
    for i = 1:nM
        [~, ~, fm(i)] = commandLagCoefG(dtk(km(i)), tauL, P.p.ctrl.Ts, P.prob.commandMode, 0.5);
    end
    bm = L.N*nv + (km - 1)*L.nx;
    [vm, dmu, dmw, dmth] = TiltScheduleSpeed(V(bm + 1), V(bm + 2), V(bm + 4), 'horizontal');
    [Um, dUm] = env(T.Vs, T.Uf, vm);   [Lm, dLm] = env(T.Vs, T.Lf, vm);
    tm = (1 - fm).*V((km - 1)*nv + iTilt) + fm.*V(km*nv + iTilt);
    cUm = tm - Um;   cLm = Lm - tm;
    if ~useL, cLm = zeros(0, 1); end
end
% 기울기 : 이웃 자유 노드 쌍 + 고정 노드와 붙은 쌍
pr = zeros(0, 2);
if nM > 0, pr = [km, km + 1]; end
edge = ~isfield(P.prob, 'tiltFreeEdge') || isempty(P.prob.tiltFreeEdge) || P.prob.tiltFreeEdge;
if edge
    a = k(k > 1 & ~isT(max(k - 1, 1)));   e = k(k < L.N & ~isT(min(k + 1, L.N)));
    pr = [pr; a - 1, a; e, e + 1];
end
nS = size(pr, 1);   cS = zeros(0, 1);
if nS > 0
    bp1 = (pr(:, 1) - 1)*nv;   bp2 = (pr(:, 2) - 1)*nv;
    [v1, d1u, d1w, d1t] = TiltScheduleSpeed(V(bp1 + 1), V(bp1 + 2), V(bp1 + 4), 'horizontal');
    [v2, d2u, d2w, d2t] = TiltScheduleSpeed(V(bp2 + 1), V(bp2 + 2), V(bp2 + 4), 'horizontal');
    cS = sg*((V(bp1 + iTilt) - V(bp2 + iTilt)) - S*(v1 - v2)) - ep;
end
c = [cU; cL; cUm; cLm; cS];
GC = [];
if ~wantJac, return, end
r = (1:nR).';
GU = sparse([b + iTilt; b + 1; b + 2; b + 4], [r; r; r; r], [ones(nR, 1); -dUk.*dvu; -dUk.*dvw; -dUk.*dvth], L.nTot, nR);
GL = sparse([b + iTilt; b + 1; b + 2; b + 4], [r; r; r; r], [-ones(nR, 1); dLk.*dvu; dLk.*dvw; dLk.*dvth], L.nTot, nR);
GUm = sparse(L.nTot, 0);   GLm = GUm;   GS = GUm;
if nM > 0
    rm = (1:nM).';   it1 = (km - 1)*nv + iTilt;   it2 = km*nv + iTilt;
    GUm = sparse([it1; it2; bm + 1; bm + 2; bm + 4], [rm; rm; rm; rm; rm], ...
                 [1 - fm; fm; -dUm.*dmu; -dUm.*dmw; -dUm.*dmth], L.nTot, nM);
    GLm = sparse([it1; it2; bm + 1; bm + 2; bm + 4], [rm; rm; rm; rm; rm], ...
                 [-(1 - fm); -fm; dLm.*dmu; dLm.*dmw; dLm.*dmth], L.nTot, nM);
end
if nS > 0
    rs = (1:nS).';
    GS = sparse([bp1 + iTilt; bp2 + iTilt; bp1 + 1; bp1 + 2; bp1 + 4; bp2 + 1; bp2 + 2; bp2 + 4], repmat(rs, 8, 1), ...
                sg*[ones(nS, 1); -ones(nS, 1); -S*d1u; -S*d1w; -S*d1t; S*d2u; S*d2w; S*d2t], L.nTot, nS);
end
if ~useL, GL = sparse(L.nTot, 0);   GLm = sparse(L.nTot, 0); end
GC = [GU, GL, GUm, GLm, GS];
end

function [y, dy] = env(Vs, F, v)
% 선형 보간 + 기울기 (범위 밖은 끝값, 기울기 0)
v = v(:);   n = numel(Vs);
vc = min(max(v, Vs(1)), Vs(end));
i  = min(max(floor((vc - Vs(1)) / (Vs(2) - Vs(1))) + 1, 1), n - 1);
% 간격이 고르지 않을 수 있어 실제 구간을 찾음
for q = 1:numel(vc)
    while i(q) < n - 1 && vc(q) > Vs(i(q) + 1), i(q) = i(q) + 1; end
    while i(q) > 1 && vc(q) < Vs(i(q)), i(q) = i(q) - 1; end
end
h  = Vs(i + 1) - Vs(i);
dy = (F(i + 1) - F(i)) ./ h;
y  = F(i) + dy .* (vc - Vs(i));
dy(v < Vs(1) | v > Vs(end)) = 0;
end
