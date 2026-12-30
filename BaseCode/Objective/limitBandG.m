function [B, g] = limitBandG(V, P)
%LIMITBANDG  한계 근처 띠 벌점 (PLANOBJECTIVEG 의 wBand 항, 사용자 제안 "가까워지면 벌점").
%   [B, g] = LIMITBANDG(V, P)   V 물리 단위, g = nTot x 1
%   B = 적분 sum_i [ max(0, (r_i - r0) / (1 - r0)) ]^2 dt     [s]
%     r_i = 사용률 (|값| / 계획 한계, 0 ~ 1), r0 = prob.bandStart (0.9)
%     -> 사용률 90 % 까지 0, 한계에 닿으면 1. B = 1 s = "한계에 1 초 붙어 있음"
%   한계 자체는 지금처럼 반드시 지키는 제약 (bounds / 줄) 그대로. 이 항은 마지막 띠에
%   들어가는 것만 싫어함 -> 띠 밖 궤적 모양에는 영향 0, 띠에 들어간 모든 점에 작용
%   (여유 최대화 M 은 가장 가까운 한 점만 밀었음)
%   항목 (계획 한계)
%     피치        노드 + 가운데 점, 위 pUp / 아래 pDn        (PITCHLIMG)
%     로터 회전수  노드, 앞 · 뒤 실제 + 명령, 하드웨어 최대 p.rotor.nMax (prob.bandRotorRef 'plan' 이면 prob.nMax)
%     엘리베이터  노드, 명령 · 실제 각, 계획 한계 prob.elevMax (15 deg, 한계 자체는 bounds 그대로).
%                 서보 범위 30 deg 의 절반이지만 15 deg 넘는 모델이 없고, 역천이에서 15 deg 에 붙으면 앞뒤 로터가
%                 피치를 대신 잡으며 출렁임 (사용자 결정으로 추가). prob.bandElev = false 면 뺌
%     받음각      노드 + 가운데 점, 위 · 아래 ALPHACONSTRAINT ('fwd') 허용값.
%                 허용값이 "제한 없음" 인 저속은 빼려고 속도 문턱 띠 (alphaFwdV, 3 ~ 4.0 m/s)
%                 에서 smoothstep 으로 켬 (수직 이륙 중 받음각 -90 deg 를 벌점으로 안 셈)
%     코리도어    노드 틸트 명령 / 그 속력의 코리도어 위 경계 (P.tiltTab.Vs · hi, 표 입력 속력 TILTSCHEDULESPEED).
%                 위 경계 = 90 deg 인 속력은 뺌 (틸트 끝값이지 코리도어 경계가 아님). 표 없는 문제는 없음.
%                 prob.bandCorridor = true 일 때만 (기본 끔. 코리도어 경계 자체는 제약 그대로)
%     로터 변화율 계획 줄 (RATEROWSG) sgn (명령 - 실제) <= 가속 · 감속 한계 x tau 의 사용률 = 줄 값 / 오른쪽
%                 (P.bandRate, 앞 · 뒤 · 가속 · 감속 모두). 직선이라 기울기 = 줄. prob.bandRotorRate = false 면 뺌
%     앞 로터 J   노드, sqrt(vAx^2 + eps^2) / (Jmax D n) : POINTCONSTRAINT 앞 로터 전진비 줄과 같은 식 (실제 틸트 ·
%                 실제 회전수 상태). 감속 중 앞 추력 0 (CT = 0) 에 붙는 곳. 가운데 점은 구동기 상태가 없어 노드만.
%                 prob.bandJ = false 면 뺌
%   시간 무게 : 노드만 = 사다리꼴, 노드 + 가운데 점 = 심프슨 (PITCHRATECOSTG 와 같음)
%   제곱 꺾은선 = 1 차 미분까지 연속.  받음각 항 기울기 = u · w 중앙 차분 (점마다, 벡터 계산)
L = P.L;   prob = P.prob;   p = P.p;   dtk = P.dtk(:).';
N = L.N;   nv = L.nv;   nx = L.nx;   nMid = L.nMid;   nTot = L.nTot;
r0 = prob.bandStart;   wd = 1 - r0;
% 로터만 따로 시작 : 호버만 해도 하드웨어 사용률 0.72 ~ 0.76 이라, 시작을 낮추면 정상 운전 전체가
% 벌점을 먹음. prob.bandStartRotor 빈값 = bandStart 와 같음
r0R = r0;
if isfield(prob, 'bandStartRotor') && ~isempty(prob.bandStartRotor), r0R = prob.bandStartRotor; end
B = 0;   g = zeros(nTot, 1);
wTr = zeros(1, N);   wTr(1:end-1) = dtk/2;   wTr(2:end) = wTr(2:end) + dtk/2;   % 사다리꼴
wSn = zeros(1, N);   wSn(1:end-1) = dtk/6;   wSn(2:end) = wSn(2:end) + dtk/6;   % 심프슨 노드
wPt = [wSn, 4*dtk/6];                                                        % + 가운데 점
iNode = (0:N-1)*nv;   iMid = nv*N + (0:nMid-1)*nx;

    function add(ii, wt, rr, dr, rs)
        % rr = 사용률 (행), dr = d(rr)/d(변수) (스칼라 또는 행), wt = 시간 무게, ii = 변수 번호, rs = 띠 시작
        hz = max(rr - rs, 0) / (1 - rs);
        B  = B + sum(wt .* hz.^2);
        g(ii) = g(ii) + (wt .* 2 .* hz / (1 - rs) .* dr).';
    end

% 피치
[pUp, pDn] = pitchLimG(p);
idx = [iNode, iMid] + 4;   th = V(idx).';
add(idx, wPt,  th/pUp,  1/pUp, r0);
add(idx, wPt, -th/pDn, -1/pDn, r0);
% 로터 회전수 : 실제 앞 8 · 뒤 9, 명령 앞 11 · 뒤 12
%   사용률 기준 : 기본 = 하드웨어 최대 (p.rotor.nMax, 9892 RPM) -> 띠는 8903 RPM 부터.
%   계획 한계 9000 RPM 이 이미 하드웨어 대비 여유라 (constraint.md 3-4) 계획 한계의 90 % (8100) 로 재면
%   상승 · 천이의 정상 운전 범위 (8000 ~ 8500) 가 벌점 받는 이중 여유가 됨 (X3 해 띠 벌점 0.75 s 전부 로터)
nRef = p.rotor.nMax;
if isfield(prob, 'bandRotorRef') && strcmpi(prob.bandRotorRef, 'plan'), nRef = prob.nMax; end
for slot = [8 9 11 12]
    idx = iNode + slot;
    add(idx, wTr, V(idx).'/nRef, 1/nRef, r0R);
end
% 엘리베이터 : 실제 각 nx + nz (구동기 상태 끝), 명령 nx + nz + 4
if ~(isfield(prob, 'bandElev') && ~prob.bandElev)
    eMax = prob.elevMax;
    for slot = [L.nx + L.nz, L.nx + L.nz + 4]
        idx = iNode + slot;
        add(idx, wTr,  V(idx).'/eMax,  1/eMax, r0);
        add(idx, wTr, -V(idx).'/eMax, -1/eMax, r0);
    end
end
% 받음각
iu = [iNode, iMid] + 1;   iw = iu + 1;
u  = V(iu).';   w = V(iw).';
fA = @(uu, ww) alphaBandPts(uu, ww, p, r0, wd);
val = fA(u, w);
B   = B + sum(wPt .* val);
du  = 1e-6 * max(1, abs(u));   dw = 1e-6 * max(1, abs(w));
gu  = (fA(u + du, w) - fA(u - du, w)) ./ (2*du);
gw  = (fA(u, w + dw) - fA(u, w - dw)) ./ (2*dw);
g(iu) = g(iu) + (wPt .* gu).';
g(iw) = g(iw) + (wPt .* gw).';
% 코리도어
if isfield(prob, 'bandCorridor') && prob.bandCorridor && isfield(P, 'tiltTab') && isstruct(P.tiltTab) && isfield(P.tiltTab, 'hi')
    [rc, dc, dv, vd] = corridorUse(V, P, iNode);
    hzC = max(rc - r0, 0) / wd;
    B   = B + sum(wTr .* hzC.^2);
    gcC = wTr .* 2 .* hzC / wd;
    g(iNode + 13) = g(iNode + 13) + (gcC .* dc).';
    g(iNode + 1)  = g(iNode + 1)  + (gcC .* dv .* vd.u).';
    g(iNode + 2)  = g(iNode + 2)  + (gcC .* dv .* vd.w).';
    g(iNode + 4)  = g(iNode + 4)  + (gcC .* dv .* vd.th).';
end
% 로터 변화율
if isfield(P, 'bandRate') && ~isempty(P.bandRate) && ~isempty(P.bandRate.b) && ...
   ~(isfield(prob, 'bandRotorRate') && ~prob.bandRotorRate)
    Rr  = P.bandRate;
    rr  = (Rr.A * V) ./ Rr.b;
    hzR = max(rr - r0, 0) / wd;
    B   = B + sum(Rr.w .* hzR.^2);
    g   = g + Rr.A.' * (Rr.w .* 2 .* hzR / wd ./ Rr.b);
end
% 앞 로터 J
if isfield(P, 'cst') && isfield(P.cst, 'JD') && ~(isfield(prob, 'bandJ') && ~prob.bandJ)
    [rj, dj] = frontJUse(V, P, iNode);
    hzJ = max(rj - r0, 0) / wd;
    B   = B + sum(wTr .* hzJ.^2);
    gJ  = wTr .* 2 .* hzJ / wd;
    for c = 1:numel(dj.slot)
        ii = iNode + dj.slot(c);
        g(ii) = g(ii) + (gJ .* dj.d(c,:)).';
    end
end
end

function [r, d] = frontJUse(V, P, iNode)
%FRONTJUSE  노드마다 앞 로터 전진비 사용률 r = sqrt(vAx^2 + eps^2) / (JD n)
%   vAx = (ub + q lzF) sin(tilt) - (wb - q lxF) cos(tilt)   (VTOLPLANT3DOFG, tilt · n = 실제 구동기 상태)
%   d.slot = 변수 칸 [ub wb q tilt nF], d.d = 5 x N 의 d r / d 변수.  회전수가 꺼짐 문턱 (nOffGate) 아래인 노드는 0
p = P.p;   cst = P.cst;   nx = P.L.nx;
if isfield(p.geom, 'hubF'), lx = p.geom.hubF(1);   lz = p.geom.hubF(2);
else,                       lx = p.geom.lx;        lz = p.geom.lz;
end
ub = V(iNode + 1).';   wb = V(iNode + 2).';   q = V(iNode + 3).';
dl = V(iNode + nx + 1).';   n = V(iNode + nx + 2).';
uF = ub + q*lz;   wF = wb - q*lx;   s = sin(dl);   c = cos(dl);
vA = uF.*s - wF.*c;
rt = sqrt(vA.^2 + cst.vAxEps^2);
on = n > cst.nGate;   nS = n;   nS(~on) = 1;
r  = on .* rt ./ (cst.JD * nS);
dv = on .* (vA ./ rt) ./ (cst.JD * nS);
d.slot = [1 2 3 nx+1 nx+2];
d.d = [ dv .* s
       -dv .* c
        dv .* (lz*s + lx*c)
        dv .* (uF.*c + wF.*s)
       -r ./ nS ];
end

function [rc, dc, dv, vd] = corridorUse(V, P, iNode)
%CORRIDORUSE  노드마다 코리도어 사용률 = 틸트 명령 / 위 경계(v), v = 표 입력 속력
%   dc = d rc / d 명령, dv = d rc / d v, vd.u · w · th = d v / d u · w · th
T   = P.tiltTab;   spd = 'airspeed';   vd = struct();
if isfield(T, 'speed') && ~isempty(T.speed), spd = T.speed; end
[v, vd.u, vd.w, vd.th] = TiltScheduleSpeed(V(iNode + 1).', V(iNode + 2).', V(iNode + 4).', spd);
Vs  = T.Vs(:).';   hs = T.hi(:).';
vc  = min(max(v, Vs(1)), Vs(end));
j   = min(discretize(vc, Vs), numel(Vs) - 1);
s   = (hs(j+1) - hs(j)) ./ (Vs(j+1) - Vs(j));
h   = hs(j) + s .* (vc - Vs(j));
dh  = s .* (v >= Vs(1) & v <= Vs(end));
on  = h < pi/2 - 1e-9 & h > deg2rad(1);   % 위 경계 0 (역천이 회전익 구간, 표가 틸트 0 으로 묶음) 은 뺌
hS  = h;   hS(~on) = 1;                      % 뺀 노드는 0 / 0 이 안 되게
c   = V(iNode + 13).';
rc  = on .* c ./ hS;
dc  = on ./ hS;
dv  = -on .* c .* dh ./ hS.^2;
end

function val = alphaBandPts(u, w, p, r0, wd)
%ALPHABANDPTS  점마다 받음각 띠 벌점 값 (시간 무게 곱하기 전)
Vs = hypot(u, w);
al = atan2(w, u);
[aP, aN] = AlphaConstraint(Vs, p, '', 'fwd');
Vf = [3 4.0];
if isfield(p.aero, 'alphaFwdV'), Vf = p.aero.alphaFwdV; end
t  = min(max((Vs - Vf(1)) / (Vf(2) - Vf(1)), 0), 1);
gate = t.^2 .* (3 - 2*t);
hP = max(al./aP - r0, 0) / wd;   hN = max(-al./aN - r0, 0) / wd;
val = gate .* (hP.^2 + hN.^2);
end
