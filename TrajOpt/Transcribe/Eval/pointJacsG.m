function [Jn, Jm] = pointJacsG(Vn, Vmid, p, cst, hN, hM, nX, lbJ, ubJ, nWork)
%POINTJACSG  노드 · 가운데 점마다 POINTCONSTRAINT 의 차분 기울기 (2026-11-08, EVALPOINTSG 에서 분리).
%   [Jn, Jm] = POINTJACSG(Vn, Vmid, p, cst, hN, hM, nX, lbJ, ubJ, nWork)
%     Vn Vmid   노드 · 가운데 점 블록 (nv x N, nv x nMid)
%     cst       POINTCONSTGG 묶음, hN hM = 점마다 착륙 하강 줄 고도 (빈값 = 안 씀, EVALPOINTSG)
%     lbJ ubJ   한쪽 차분을 고르는 점 범위 (P.lbJac, P.ubJac)
%     nWork     0 = 차례로 (옛 EVALPOINTSG 와 같은 계산), > 0 = 스레드 풀에서 나눠 계산 (일꾼 수)
%   Jn{k}, Jm{k} = d(점 줄)/d(블록) (nX + 2 + nExtra) x nv
%   점끼리 서로 상관없음 -> 나눠 계산해도 같은 산술, 같은 결과 (2026-11-08 확인 : dbg_parJacCheck)
%   스레드 풀 = 메모리를 같이 씀 (일꾼 프로세스를 띄우지 않음, 남은 메모리 약 9 GB 라서)
N  = size(Vn, 2);   nMid = size(Vmid, 2);
V  = [Vn, Vmid];   nP = N + nMid;
J  = cell(1, nP);
if nWork > 0
    ensurePool(nWork);
    parfor (k = 1:nP, nWork)
        J{k} = nodeJac(V(:,k), p, cstK(cst, hN, hM, N, k), nX, lbJ, ubJ);
    end
else
    for k = 1:nP
        J{k} = nodeJac(V(:,k), p, cstK(cst, hN, hM, N, k), nX, lbJ, ubJ);
    end
end
Jn = J(1:N);   Jm = J(N+1:end);
end

%% ------------------------------------------------------------------------
function c = cstK(cst, hN, hM, N, k)
%CSTK  점 k 의 cst : 착륙 하강 줄 고도를 붙임 (EVALPOINTSG 의 CSTAT 과 같음)
c = cst;
if k <= N
    if ~isempty(hN), c.hAct = hN(k); end
else
    if ~isempty(hM), c.hAct = hM(k - N); end
end
end

function ensurePool(nWork)
%ENSUREPOOL  스레드 풀이 없으면 만듦 (프로세스 풀이 이미 있으면 그대로 씀)
if isempty(gcp('nocreate'))
    parpool('Threads', nWork);
end
end

function J = nodeJac(v, p, cst, nX, lbNode, ubNode)
%NODEJAC  Central differences of POINTCONSTRAINT; one-sided (towards the inside)
%   where a step would leave the node bounds.  (EVALPOINTSG 의 것 그대로 옮김)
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
