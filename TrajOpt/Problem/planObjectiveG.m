function [J, g, parts] = planObjectiveG(V, P)
%PLANOBJECTIVEG  The plan's objective and its gradient (TrajOpt, 0).
%   [J, g, parts] = PLANOBJECTIVEG(V, P)   V physical; g physical, nTot x 1
%
%   FIRST OBJECTIVE (2026-11-07, prob.objRef set) :
%     J = (1/3) (S/S0 + K/K0 + Q/Q0) + wBand * B  [- wM * M, prob.limitMargin 을 줄 때만]
%       B   한계 띠 벌점 [s] (LIMITBANDG, BaseCode\Objective) : 사용률 bandStart (0.9) 넘는 만큼 제곱, 시간 적분
%       + wSpdAcc SA/SA0 + wSpdJerk SJ/SJ0 + wDecel SD : 대기속력 가속^2 · 저크^2 · 감속^2 (SPEEDSHAPECOSTG, 2026-11-26)
%       S   command smoothness          (SMOOTHNESS below)
%       K   command kinks               (CMD_KINKCOST)
%       Q/Q0 = 1/2 (Qq/Qq0 + Qqd/Qqd0)  pitch rate^2 and pitch acceleration^2,
%           both INTEGRALS over the plan (PITCHRATECOSTG / PITCHACCCOSTG with
%           wQ = Tp, qRef = 1, which cancels their 1/Tp)
%       M   = sum_i w_i m_i             limit margins (prob.limitMargin), each a
%           fraction of its limit; wM = prob.wM
%     prob.objRef = struct S0 K0 Qq0 Qqd0 (TRANSITION_PROBLEM fills it from the
%     start when asked with 'start', so the start has every term at 1).
%     wQ / wQd must be 0 here (Q is already in).  wGeo still adds on if > 0.
%     parts = raw S K Qq Qqd M and J, for reports.
%
%   OLD OBJECTIVE (prob.objRef empty, unchanged) :
%     J = [wReg *] command smoothness  (wReg only with limit margins on)
%         - sum_i w_i m_i              limit margins, each a fraction of its limit
%         + wQ  pitch-rate preference  (PITCHRATECOSTG,  2026-10-09)
%         + wQd pitch-acceleration     (PITCHACCCOSTG,   2026-10-13)
%         + wGeo path-curvature        (CURVATURE_COST,  2026-10-13)
%   The 2026-10-07 optimisers' SCALEDOBJECTIVE in physical variables (the
%   chain rule to the scaled ones is FMINCON_SOLVER's), less what was retired on
%   2026-11-01: minimum peak vertical acceleration, the single shared margin
%   and the ride-comfort burden (wAz / wPitch / wJerk).
%
%   에너지 + 시간 (2026-11-07, objRef 모드, objective.md 2) :
%     J = wE E/E0 + wT T/T0 + wSmooth (S/S0 + K/K0 + Q/Q0) + wBand B
%     E = ENERGYCOSTG (P.en), T = 천이 구간 시간.  wSmooth 빈값 = 1/3 (첫 목적함수 그대로),
%     wE = wT = 0 이면 첫 목적함수 그대로.  objRef 에 E0 · T0 추가
%   prob.wPitchSmooth (2026-11-08) : Q/Q0 에만 곱하는 배수, 없음 · 빈값 = 1 (예전 그대로)
%   자유 T (P.L.T > 0) : 구간 시간 = TIMEGRIDG, T 칸 기울기 = 목적을 T +- dT 로 두 번 더 계산한 중앙 차분
iT = P.L.T;
if iT == 0
    [J, g, parts] = objectiveAt(V, P);
else
    [J, g, parts] = objectiveAt(V, timeGridG(V, P));
    if nargout > 1
        dT = 1e-4;                               % [s]
        Vp = V;   Vp(iT) = V(iT) + dT;
        Vm = V;   Vm(iT) = V(iT) - dT;
        g(iT) = (objectiveAt(Vp, timeGridG(Vp, P)) - objectiveAt(Vm, timeGridG(Vm, P))) / (2*dT);
    end
end
iW = 0;   if isfield(P.L, 'tubeW'), iW = P.L.tubeW; end
if iW > 0                                        % 통로 폭 변수 (2026-11-08) : J += wTube * w / b (objScale 안 곱함)
    b = P.prob.curveTube;
    J = J + P.prob.wTube * V(iW) / b;
    g(iW) = g(iW) + P.prob.wTube / b;
    parts.tubeW = V(iW);
end
end

%% ------------------------------------------------------------------------
function [J, g, parts] = objectiveAt(V, P)
%OBJECTIVEAT  주어진 구간 시간 P.dtk 에서 목적과 기울기 (T 칸 기울기 없음).
L = P.L;   prob = P.prob;   p = P.p;   dtk = P.dtk;
N = L.N;   nv = L.nv;   nTot = L.nTot;
% 진단 옵션 (2026-11-07) : prob.objScale 로 목적 전체를 곱함 (예 1e-6 = 사실상 "제약만 맞춰라")
os = 1;
if isfield(prob, 'objScale') && ~isempty(prob.objScale), os = prob.objScale; end
if isfield(prob, 'objRef') && isstruct(prob.objRef) && ~isempty(prob.objRef)
    [J, g, parts] = firstObjective(V, P);
    J = os*J;   g = os*g;
    return
end
[J, g] = smoothness(V, N, nv, dtk, p, prob, nTot);
cols = L.marginCols;
if ~isempty(cols)
    % The margins are the objective; the smoothness is a small regulariser.
    J = prob.wReg * J;   g = prob.wReg * g;
    w = prob.limitMarginW(:);
    J = J - sum(w .* V(cols));
    g(cols) = g(cols) - w;
end
if prob.wQ > 0                         % pitch-rate preference (2026-10-09)
    [Jq, gq] = pitchRateCostG(V, N, nv, dtk, prob.wQ, prob.qRef, nTot);
    J = J + Jq;   g = g + gq;
end
if prob.wQd > 0                        % pitch-acceleration preference (2026-10-13)
    [Jd, gd] = pitchAccCostG(V, N, nv, dtk, prob.wQd, prob.qdRef, nTot);
    J = J + Jd;   g = g + gd;
end
if prob.wGeo > 0                       % path-curvature preference (2026-10-13)
    [Jc, gc] = curvature_cost(V, N, nv, dtk, prob.wGeo, prob.Vfade, nTot);
    J = J + Jc;   g = g + gc;
end
J = os*J;   g = os*g;
parts = struct();
end

%% ------------------------------------------------------------------------
function [J, g, parts] = firstObjective(V, P)
%FIRSTOBJECTIVE  (1/3)(S/S0 + K/K0 + Q/Q0) - wM M   (2026-11-07, see header).
L = P.L;   prob = P.prob;   p = P.p;   dtk = P.dtk;
N = L.N;   nv = L.nv;   nTot = L.nTot;
r = prob.objRef;
if prob.wQ > 0 || prob.wQd > 0
    error('planObjectiveG:objRef', 'objRef 모드는 피치 항 Q 를 이미 포함 : wQ · wQd 는 0 이어야 함.');
end
sc = [p.rotor.nMax; p.rotor.nMax; pi/2; prob.elevMax];      % SMOOTHNESS 와 같은 기준 크기
Tp = sum(dtk);
[S,  gS]  = smoothness(V, N, nv, dtk, p, prob, nTot);
[K,  gK]  = cmd_KinkCost(V, N, nv, dtk, sc, nTot);
[Qq, gQq] = pitchRateCostG(V, N, nv, dtk, Tp, 1, nTot);    % = 적분 q^2
[Qd, gQd] = pitchAccCostG(V, N, nv, dtk, Tp, 1, nTot);     % = 적분 qdot^2
wS = 1/3;                             % 첫 목적함수 기본 (S · K · Q 각 1/3)
if isfield(prob, 'wSmooth') && ~isempty(prob.wSmooth), wS = prob.wSmooth; end
wPq = 1;                              % 피치 항 (Qq · Qqd) 만 곱하는 배수 (2026-11-08, 사용자 "피치 모양 매끈")
wPa = 1;
if isfield(prob, 'wPitchAcc') && ~isempty(prob.wPitchAcc)
    wPa = prob.wPitchAcc;
end
if isfield(prob, 'wPitchSmooth') && ~isempty(prob.wPitchSmooth), wPq = prob.wPitchSmooth; end   % 빈값 · 없음 = 1 = 예전 그대로
J = wS * (S/r.S0 + K/r.K0 + 0.5*wPq*(Qq/r.Qq0 + wPa*Qd/r.Qqd0));

g = wS * (gS/r.S0 + gK/r.K0 + 0.5*wPq*(gQq/r.Qq0 + wPa*gQd/r.Qqd0));
E = 0;   Eplan = 0;   Erest = 0;
if isfield(prob, 'wE') && prob.wE > 0      % 총 에너지 (2026-11-07, ENERGYCOSTG)
    [E, gE, ei] = energyCostG(V, N, nv, dtk, P.en, p, nTot);
    Eplan = ei.Eplan;   Erest = ei.Erest;
    J = J + prob.wE * E / r.E0;
    g = g + (prob.wE / r.E0) * gE;
end
Tt = prob.T;                          % 천이 구간 시간 (자유 T 면 V 의 T 칸)
if L.T > 0, Tt = V(L.T); end
if isfield(prob, 'wT') && prob.wT > 0      % 시간 항 : T 칸 기울기는 PLANOBJECTIVEG 입구의 중앙 차분이 담당
    J = J + prob.wT * Tt / r.T0;
end
M = 0;
cols = L.marginCols;
if ~isempty(cols)                     % 여유 최대화 : 빼기 (클수록 좋음). 11-07 부터 기본 = 끔 (띠 벌점 사용)
    w = prob.limitMarginW(:);
    M = sum(w .* V(cols));
    J = J - prob.wM * M;
    g(cols) = g(cols) - prob.wM * w;
end
B = 0;
if isfield(prob, 'wBand') && prob.wBand > 0          % 한계 띠 벌점 (2026-11-07)
    [B, gB] = limitBandG(V, P);
    J = J + prob.wBand * B;   g = g + prob.wBand * gB;
end
C = 0;
if prob.wGeo > 0                       % 경로 곡률^2 (CURVATURE_COST, 기본 끔)
    % 2026-11-24 : objRef 에 G0 가 있으면 다른 항처럼 출발 해 기준 정규화 -> wGeo * C/G0 (wGeo 1/3 = S · K · Q 한 항과 같은 무게).
    %   G0 없으면 옛 방식 (wGeo 절대 무게).  C = 적분 kappa^2 ds 원값 [1/m] (요약 · 기준값용)
    [C, gc] = curvature_cost(V, N, nv, dtk, 1, prob.Vfade, nTot);
    wC = prob.wGeo;
    if isfield(r, 'G0') && ~isempty(r.G0), wC = prob.wGeo / r.G0; end
    J = J + wC * C;   g = g + wC * gc;
end
Dv = 0;
if isfield(prob, 'wDev') && ~isempty(prob.wDev) && prob.wDev > 0   % 위치 - 곡선 거리 제곱 평균 / 통로^2 (TUBEDEVCOSTG, 기본 끔)
    [Dv, gDv] = tubeDevCostG(V, P);
    J = J + prob.wDev * Dv;   g = g + prob.wDev * gDv;
end
Zv = 0;
if isfield(prob, 'wVz') && ~isempty(prob.wVz) && prob.wVz > 0      % 상하 가속도 제곱 (VERTACCCOSTG), objRef.Z0 로 정규화
    [Zv, gZ] = vertAccCostG(V, P);
    wZ = prob.wVz;
    if isfield(r, 'Z0') && ~isempty(r.Z0), wZ = prob.wVz / r.Z0; end
    J = J + wZ * Zv;   g = g + wZ * gZ;
end
TJ = 0;
if isfield(prob, 'wTiltJerk') && ~isempty(prob.wTiltJerk) && prob.wTiltJerk > 0   % 틸트 명령 저크^2 (TILTJERKCOSTG), objRef.TJ0 로 정규화
    [TJ, gTJ] = tiltJerkCostG(V, P);
    wJ = prob.wTiltJerk;
    if isfield(r, 'TJ0') && ~isempty(r.TJ0), wJ = prob.wTiltJerk / r.TJ0; end
    J = J + wJ * TJ;   g = g + wJ * gTJ;
end
SB = 0;
if isfield(prob, 'wSlopeBand') && ~isempty(prob.wSlopeBand) && prob.wSlopeBand > 0   % 틸트/속력 기울기 근접 벌점 (TILTSLOPEBANDG), [deg^2]
    [SB, gSB] = tiltSlopeBandG(V, P);
    J = J + prob.wSlopeBand * SB;   g = g + prob.wSlopeBand * gSB;
end
SA = 0;   SJ = 0;   SD = 0;                  % 대기속력 모양 벌점 (SPEEDSHAPECOSTG, 2026-11-26) : 가속^2 · 저크^2 (objRef.SA0 · SJ0 로 정규화) · 감속^2 (절대)
wSA = 0;   wSJ = 0;   wSD = 0;
if isfield(prob, 'wSpdAcc') && ~isempty(prob.wSpdAcc), wSA = prob.wSpdAcc; end
if isfield(prob, 'wSpdJerk') && ~isempty(prob.wSpdJerk), wSJ = prob.wSpdJerk; end
if isfield(prob, 'wDecel') && ~isempty(prob.wDecel), wSD = prob.wDecel; end
if wSA > 0 || wSJ > 0 || wSD > 0
    [SA, gSA, SJ, gSJ, SD, gSD] = speedShapeCostG(V, P);
    if isfield(r, 'SA0') && ~isempty(r.SA0), wSA = wSA / r.SA0; end
    if isfield(r, 'SJ0') && ~isempty(r.SJ0), wSJ = wSJ / r.SJ0; end
    J = J + wSA*SA + wSJ*SJ + wSD*SD;
    g = g + wSA*gSA + wSJ*gSJ + wSD*gSD;
end
parts = struct('S', S, 'K', K, 'Qq', Qq, 'Qqd', Qd, 'M', M, 'B', B, 'J', J, 'TJ', TJ, 'SB', SB, ...
               'E', E, 'Eplan', Eplan, 'Erest', Erest, 'T', Tt, 'C', C, 'Dev', Dv, 'Z', Zv, ...
               'SA', SA, 'SJ', SJ, 'SD', SD);
end

%% ------------------------------------------------------------------------
function [J, g] = smoothness(V, N, nv, dtk, p, prob, nTot)
%SMOOTHNESS  sum over intervals of |delta command / scale|^2 / h: the four
%   commands [nF nR tilt de] (node-block slots 11:14) may not jump.
scale = [p.rotor.nMax; p.rotor.nMax; pi/2; prob.elevMax];
J = 0;
g = zeros(nTot, 1);
for k = 1:N-1
    ia = (k-1)*nv + (11:14);
    ib = k*nv     + (11:14);
    d  = (V(ib) - V(ia)) ./ scale;
    J  = J + sum(d.^2) / dtk(k);
    gk = 2*d ./ (scale * dtk(k));
    g(ia) = g(ia) - gk;
    g(ib) = g(ib) + gk;
end
end
