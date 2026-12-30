function [ceq, GCeq, c, GC] = TiltScheduleConstraint(V, P, wantJac)
%TILTSCHEDULECONSTRAINT  틸트 명령 = 표(속력) : 틸트를 속력의 함수로 묶는 줄.
%   [ceq, GCeq, c, GC] = TILTSCHEDULECONSTRAINT(V, P, wantJac)
%     V                   변수 (물리 단위)
%     P.tiltTab.V         표 속력 격자 [m/s] (TILTSCHEDULE)
%     P.tiltTab.kind      보간 'linear' · 'bspline' (TILTSCHEDULE), 없음 = 'linear'
%     P.tiltTab.speed     표에 넣는 속력 (TILTSCHEDULESPEED) 'horizontal' · 'airspeed', 없음 = 'airspeed'
%     P.tiltTab.nodes     표 줄을 거는 노드 (틸트 명령이 자유인 노드)
%     P.tiltTab.lowNodes  틸트 명령이 0 으로 고정된 노드 (없으면 줄 없음, 표 첫 속력 > 0 일 때만)
%     P.prob.tiltTabBand  띠 [rad], 0 · 없음 = 등식
%     P.L.tab             표 값 칸 [rad]
%   d(k) = 틸트 명령_k - TiltSchedule(v_k),   v_k = TiltScheduleSpeed(u_k, w_k, theta_k)
%   P.prob.tiltTabMid (참) : 양 끝이 표 노드인 구간의 가운데 점에도 같은 줄 dm = 가운데 명령 - TiltSchedule(v_m),
%     가운데 명령 = 앞뒤 명령의 시간 직선 (COMMANDLAGCOEFG 비율), v_m = 가운데 점 기체 상태의 속력
%     가운데 점 띠 = max(띠, P.prob.tiltTabMidTol) (평평한 곳의 중복 등식을 피함)
%     띠 0 : ceq = d, c 앞쪽에 [dm - 가운데 띠; -dm - 가운데 띠] (가운데 띠도 0 이면 ceq = [d; dm])
%     띠 > 0 : 등식 없음, c 앞쪽에 [d - 띠; -d - 띠; dm - 가운데 띠; -dm - 가운데 띠] <= 0
%   c 끝쪽 (k) = (Va_k^2 - V1^2) / (2 V1 Vn) <= 0,   Va = 대기속력 크기, V1 · Vn = 표 첫 · 끝 속력
%            틸트 0 고정 노드는 표가 0 인 속력 (Va <= V1) 에 머묾. 한계 근처에서 (Va - V1) / Vn
%   GCeq, GC = nTot x 줄 (FMINCON 방향)
L   = P.L;   nv = L.nv;   iTilt = L.nx + L.nz + 3;   Vtab = P.tiltTab.V;
kind = 'linear';
if isfield(P.tiltTab, 'kind') && ~isempty(P.tiltTab.kind), kind = P.tiltTab.kind; end
spd = 'airspeed';
if isfield(P.tiltTab, 'speed') && ~isempty(P.tiltTab.speed), spd = P.tiltTab.speed; end
bnd = 0;
if isfield(P.prob, 'tiltTabBand') && ~isempty(P.prob.tiltTabBand), bnd = P.prob.tiltTabBand; end
k   = P.tiltTab.nodes(:);   nR = numel(k);   b = (k - 1)*nv;
[vk, dvu, dvw, dvth] = TiltScheduleSpeed(V(b + 1), V(b + 2), V(b + 4), spd);
[t, dtdV, Wt] = TiltSchedule(vk, Vtab, V(L.tab), kind);
d   = V(b + iTilt) - t;
kl = zeros(0, 1);
if isfield(P.tiltTab, 'lowNodes'), kl = P.tiltTab.lowNodes(:); end
if ~isempty(kl) && Vtab(1) <= 0
    error('TiltScheduleConstraint:lowNodes', '표 첫 속력이 0 이면 속력 상한 줄 (lowNodes) 을 쓸 수 없음.');
end
nl = numel(kl);   bl = (kl - 1)*nv;   sl = 2*Vtab(1)*Vtab(end);
ul = V(bl + 1);   wl = V(bl + 2);
cl = (ul.^2 + wl.^2 - Vtab(1)^2) / sl;
% 가운데 점 (P.prob.tiltTabMid) : 양 끝 노드가 모두 표 노드인 구간.  명령 = 앞뒤 명령의 시간 직선
%   (EVALPOINTSG 와 같은 비율, 구동기 정확식 때문에 구간 안 명령은 직선으로 둠), 속력 = 가운데 점 기체 상태.
%   노드에서만 맞추면 표가 가파른 곳에서 노드 사이 명령이 표와 어긋남 (비행은 매 순간 표(속력))
km = zeros(0, 1);
if isfield(P.prob, 'tiltTabMid') && ~isempty(P.prob.tiltTabMid) && P.prob.tiltTabMid
    isT = false(L.N, 1);   isT(k) = true;
    km  = find(isT(1:end-1) & isT(2:end));          % 구간 번호 = 앞 노드
end
nM = numel(km);   dm = zeros(0, 1);
if nM > 0
    tauL = lagTauG(P.p);   dtk = P.dtk(:);   fm = zeros(nM, 1);
    for i = 1:nM
        [~, ~, fm(i)] = commandLagCoefG(dtk(km(i)), tauL, P.p.ctrl.Ts, P.prob.commandMode, 0.5);
    end
    bm = L.N*nv + (km - 1)*L.nx;                     % 가운데 점 기체 상태 칸 앞
    [vm, dmu, dmw, dmth] = TiltScheduleSpeed(V(bm + 1), V(bm + 2), V(bm + 4), spd);
    [tm, dtdVm, Wm] = TiltSchedule(vm, Vtab, V(L.tab), kind);
    dm = (1 - fm).*V((km - 1)*nv + iTilt) + fm.*V(km*nv + iTilt) - tm;
end
% 가운데 점 줄은 늘 부등식 |dm| <= max(띠, P.prob.tiltTabMidTol) : 표가 평평한 곳 (4 m/s 이하 0 deg) 에서
%   가운데 점 등식은 앞뒤 노드 등식의 합과 같은 식 (중복 : 띠 0 해에서 97 줄 중 24 줄이 의존)
mTol = 0;
if isfield(P.prob, 'tiltTabMidTol') && ~isempty(P.prob.tiltTabMidTol), mTol = P.prob.tiltTabMidTol; end
bmd = max(bnd, mTol);
if bnd > 0
    ceq = zeros(0, 1);   c = [d - bnd; -d - bnd; dm - bmd; -dm - bmd; cl];
elseif bmd > 0
    ceq = d;             c = [dm - bmd; -dm - bmd; cl];
else
    ceq = [d; dm];       c = cl;
end
GCeq = [];   GC = [];
if ~wantJac, return, end
r  = (1:nR).';
[ir, jc, wv] = find(Wt);                               % 표 칸 기울기 = -섞는 비율
Gd = sparse([b + iTilt; b + 1; b + 2; b + 4; L.tab(jc(:))], [r; r; r; r; ir(:)], ...
            [ones(nR, 1); -dtdV.*dvu; -dtdV.*dvw; -dtdV.*dvth; -wv(:)], L.nTot, nR);
rl = (1:nl).';
Gl = sparse([bl + 1; bl + 2], [rl; rl], [2*ul; 2*wl] / sl, L.nTot, nl);
Gm = sparse(L.nTot, 0);
if nM > 0
    rm = (1:nM).';
    [irm, jcm, wvm] = find(Wm);
    Gm = sparse([(km - 1)*nv + iTilt; km*nv + iTilt; bm + 1; bm + 2; bm + 4; L.tab(jcm(:))], ...
                [rm; rm; rm; rm; rm; irm(:)], ...
                [1 - fm; fm; -dtdVm.*dmu; -dtdVm.*dmw; -dtdVm.*dmth; -wvm(:)], L.nTot, nM);
end
if bnd > 0
    GCeq = sparse(L.nTot, 0);   GC = [Gd, -Gd, Gm, -Gm, Gl];
elseif bmd > 0
    GCeq = Gd;                  GC = [Gm, -Gm, Gl];
else
    GCeq = [Gd, Gm];            GC = Gl;
end
end
