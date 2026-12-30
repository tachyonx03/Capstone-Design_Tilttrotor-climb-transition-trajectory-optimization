function E = evalPointsG(V, P, wantJac)
%EVALPOINTSG  Everything the constraint rows need from the points of the
%   plan, computed once (TrajOpt, 1-2).  The expensive part of every
%   constraint call: the dynamics and the point rows at all N nodes and N-1
%   interval midpoints, and with wantJac their finite-difference Jacobians.
%   E = EVALPOINTSG(V, P, wantJac)
%     V  decision vector, PHYSICAL units (not scaled)
%     P  problem (P.L VAR_INDEX, P.dtk, P.p, P.prob.commandMode, P.cst,
%        P.lbJac / P.ubJac: the per-node bounds that decide one-sided steps)
%
%   E fields
%     cst            P.cst with the alpha / VRS margins taken from V
%     Vn  X  F  G    node blocks (nv x N), their states (nX x N), state rates,
%                    and all point rows POINTCONSTRAINT (nX + 2 + nExtra x N)
%     Xm             midpoint airframe states (unknowns, nx x nMid)
%     Vmid Fm GmW    full midpoint blocks (actuator states from the exact lag
%                    at h/2, commands on the selected convention), their
%                    airframe rates and extra point rows
%     ahAll bhAll umAll   the lag / command coefficients at h/2
%     tauL           LAGTAUG
%   with wantJac also
%     Jn{k} Jm{k}    d(point rows)/d(block) at node k / midpoint k
%     Mk{k} Mk1{k}   d(midpoint block)/d(node block k) and /d(node block k+1)
%                    for everything except the airframe states (those are the
%                    midpoint unknowns themselves)
%
%   The 2026-10-07 optimisers' COLLOCATION head and Jacobian preparation,
%   unchanged.
L  = P.L;   p = P.p;   prob = P.prob;   dtk = P.dtk;
nx = L.nx;   nz = L.nz;   nv = L.nv;   nX = L.nX;   nu = L.nu;
N  = L.N;    nMid = L.nMid;
cst = P.cst;
cMa = L.margin.alpha;
cMv = L.margin.vrs;
if cMa, cst.mA = V(cMa); end
if cMv, cst.mV = V(cMv); end
if L.nCp > 0                       % 지도 곡선 제어점 [x_e h] (POINTCONSTRAINT 착륙 하강 줄 · CURVEFOLLOWCONSTRAINT)
    cst.cp = [V(L.cp.xe), V(L.cp.h)];
end
Vn = reshape(V(1:nv*N), nv, N);
Xm = reshape(V(nv*N + (1:nx*nMid)), nx, nMid);

% 착륙 하강 줄의 고도 (2026-11-08) : 위치 통로면 실제 고도 (위치 상태), 아니면 곡선 위 점 (POINTCONSTRAINT)
%   노드 = 위치 변수 h, 가운데 점 = 에르미트 (h_k + h_k+1)/2 + (dt/8)(hdot_k - hdot_k+1) (POSITIONTUBEG 와 같은 식)
useH = cst.sinkOn && isfield(L, 'nPos') && L.nPos > 0;
hN = [];   hM = [];
if useH
    dtr = dtk(:).';
    hN  = V(L.pos.h).';
    hdN = Vn(1,:).*sin(Vn(4,:)) - Vn(2,:).*cos(Vn(4,:));
    hM  = 0.5*(hN(1:end-1) + hN(2:end)) + (dtr/8).*(hdN(1:end-1) - hdN(2:end));
end
G = zeros(nX + 2 + cst.nExtra, N);
for k = 1:N
    G(:,k) = PointConstraint(Vn(:,k), p, cstAt(cst, hN, k), nX);
end

% ---- Midpoints ---------------------------------------------------------
%   Airframe states are unknowns; actuator states come from the exact lag at
%   half an interval; commands follow the selected ramp/held convention.
tauL  = lagTauG(p);
cIdx  = [3 1 2 4];                     % command driving each actuator state
ahAll = zeros(nz, nMid);  bhAll = zeros(nz, nMid);
umAll = zeros(1, nMid);
Vmid  = zeros(nv, nMid);  Fm = zeros(nx, nMid);
GmW   = zeros(cst.nExtra, nMid);            % washed-part rows at the midpoints
for k = 1:nMid
    h   = dtk(k);
    uk  = Vn(nX+1:nv, k);   uk1 = Vn(nX+1:nv, k+1);
    [ah, bh, umFraction] = commandLagCoefG(h, tauL, p.ctrl.Ts, prob.commandMode, 0.5);
    zm  = ah.*Vn(nx+(1:nz), k) + (1 - ah - bh).*uk(cIdx) + bh.*uk1(cIdx);
    Vmid(:,k)  = [Xm(:,k); zm; (1-umFraction)*uk + umFraction*uk1];
    gm         = PointConstraint(Vmid(:,k), p, cstAt(cst, hM, k), nX);
    Fm(:,k)    = gm(1:nx);
    GmW(:,k)   = gm(nX+3:end);
    ahAll(:,k) = ah;   bhAll(:,k) = bh;
    umAll(k) = umFraction;
end

E = struct('cst', cst, 'Vn', Vn, 'X', Vn(1:nX, :), 'F', G(1:nX, :), 'G', G, ...
           'Xm', Xm, 'Vmid', Vmid, 'Fm', Fm, 'GmW', GmW, ...
           'ahAll', ahAll, 'bhAll', bhAll, 'umAll', umAll, 'tauL', tauL);
if isfield(L, 'nPos') && L.nPos > 0              % 위치 통로 (2026-11-07) : 노드 위치 [xe; h], 2 x N
    E.pos = [V(L.pos.xe).'; V(L.pos.h).'];
end
E.useH = useH;   E.hN = hN;   E.hM = hM;          % 착륙 하강 줄 고도 (2026-11-08)
if ~wantJac, return, end

% 노드 · 가운데 점 기울기 (2026-11-08) : POINTJACSG 로 옮김. prob.parJac = 일꾼 수
% (없음 · 빈값 · 0 = 옛 차례 계산 그대로, > 0 = 스레드 풀 parfor, 같은 결과)
nWork = 0;
if isfield(prob, 'parJac') && ~isempty(prob.parJac), nWork = prob.parJac; end
[Jn, Jm] = pointJacsG(Vn, Vmid, p, cst, hN, hM, nX, P.lbJac, P.ubJac, nWork);   % (nX+2+nExtra) x nv
if useH                                          % d(착륙 하강 줄)/d(고도), 점마다 중앙 차분 (PATHROWSG 가 씀)
    iS = nX + 2 + cst.nWash + 1;
    E.dSdhN = zeros(1, N);   E.dSdhM = zeros(1, nMid);
    for k = 1:N,    E.dSdhN(k) = sinkDh(Vn(:,k),   p, cst, nX, hN(k), iS); end
    for k = 1:nMid, E.dSdhM(k) = sinkDh(Vmid(:,k), p, cst, nX, hM(k), iS); end
end
Mk = cell(1, nMid);   Mk1 = cell(1, nMid);
for k = 1:nMid
    ah = ahAll(:,k);   bh = bhAll(:,k);
    % d(midpoint block)/d(node block): lag rows and command interpolation
    A0 = zeros(nv, nv);   A1 = zeros(nv, nv);
    for j = 1:nz
        cj = L.cmdOf(j);
        A0(nx+j, nx+j) = ah(j);
        A0(nx+j, cj)   = 1 - ah(j) - bh(j);
        A1(nx+j, cj)   = bh(j);
    end
    for i = 1:(nu + L.na)             % 명령 4 개 + a_s (VAR_INDEX 15 칸) : 가운데 점에서 같은 보간
        A0(nX+i, nX+i) = 1-umAll(k);   A1(nX+i, nX+i) = umAll(k);
    end
    Mk{k} = A0;   Mk1{k} = A1;
end
E.Jn = Jn;   E.Jm = Jm;   E.Mk = Mk;   E.Mk1 = Mk1;
end

%% ------------------------------------------------------------------------
function c = cstAt(cst, hAll, k)
%CSTAT  점 k 의 cst : 착륙 하강 줄 고도 hAll(k) 를 붙임 (2026-11-08). hAll 이 비면 그대로 (곡선 위 점 고도)
c = cst;
if ~isempty(hAll), c.hAct = hAll(k); end
end

function d = sinkDh(v, p, cst, nX, h0, iS)
%SINKDH  d(착륙 하강 줄)/d(고도) 중앙 차분 (2026-11-08)
e  = 1e-6;
cu = cst;   cu.hAct = h0 + e;
cl = cst;   cl.hAct = h0 - e;
gu = PointConstraint(v, p, cu, nX);   gl = PointConstraint(v, p, cl, nX);
d  = (gu(iS) - gl(iS)) / (2*e);
end

function J = nodeJac(v, p, cst, nX, lbNode, ubNode)
%NODEJAC  Central differences of POINTCONSTRAINT; one-sided (towards the inside)
%   where a step would leave the node bounds.
n  = numel(v);
J  = zeros(nX + 2 + cst.nExtra, n);
g0 = [];
for i = 1:n
    h  = 1e-6 * max(1, abs(v(i)));
    up = v(i) + h <= ubNode(i);
    dn = v(i) - h >= lbNode(i);
    if up && dn
        vp = v;  vp(i) = vp(i) + h;
        vm = v;  vm(i) = vm(i) - h;
        J(:,i) = (PointConstraint(vp, p, cst, nX) - PointConstraint(vm, p, cst, nX)) / (2*h);
    else
        if isempty(g0), g0 = PointConstraint(v, p, cst, nX); end
        s  = 1;  if ~up, s = -1; end          % step towards the inside
        vs = v;  vs(i) = vs(i) + s*h;
        J(:,i) = s * (PointConstraint(vs, p, cst, nX) - g0) / h;
    end
end
end
