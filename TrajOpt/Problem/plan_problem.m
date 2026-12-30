function P = plan_problem(p, prob, parts)
%PLAN_PROBLEM  천이 · 역천이 문제의 공통 흐름 (FMINCON_SOLVER 에 넘길 P).
%   P = PLAN_PROBLEM(p, prob, parts)
%     p      기체 (VTOLPARAMSGRAVITYG). 계획용 스위치 몇 개는 여기서 정함
%     prob   설정. 빈 칸은 DEFAULTS
%     parts  방향 부품 (TRANSITION_PROBLEM · BACK_TRANSITION_PROBLEM 이 넘김)
%              .name          오류 이름 앞부분
%              .dir           'fwd' (천이) | 'back' (역천이)
%              .guess         첫 출발값 (천이 TRIMGUESS · 역천이 BACKPHASEGUESS)
%              .mapGuess      출발값 -> 지도 곡선 맞춤
%              .terminalRows  끝 조건 줄
%              .replay        재생 판정
%
%   구간  천이   = [이륙 (수직 상승)] + 천이 + [정착 (순항 트림 고정)]
%         역천이 = 천이 + [착륙 (수직 하강)] + [정착 (호버 트림 고정)]
%   위치 = 지도 곡선 P(s) 하나 (5 차, 3 조각, 조각 사이 C3). 노드 5 · 6 · 15 칸 = s · s_d · a_s
%   역천이 고도는 순항 기준 (순항 0, 호버 dH < 0)
%   틸트 = 수평 속력의 함수 (요구사항 68 줄) : 속력 - 틸트 표 값 = 변수 (3 차 B-스플라인 제어점),
%     수직 구간 · 고정 노드를 뺀 노드마다 틸트 명령 = 표(수평 속력). 표는 단조 + 코리도어 안
%     (천이 Params\tiltCorridorG.mat 가속만, 역천이 tiltCorridorBackG.mat 감속만).
%     표 값은 방향마다 따로. 0 m/s = 0 deg, 순항 속력 = 90 deg
%
%   공통 설정
%     tiltTabFreeStart true = 표 첫 값 자유, false = 0 고정
%     tiltTabBand      > 0 이면 |틸트 명령 - 표| <= 띠 (등식 대신) [rad]
%     pitchMinTrans    천이 구간 피치 하한 [rad], -Inf = 끔. 기본 0 = 기수 숙임 금지 (요구사항 58 줄)
%                      천이 = 관문 ~ 끝, 역천이 = 처음 ~ 관문 (노드 · 가운데 점)
%     curveTube        위치 통로 [m]. > 0 = 노드 위치 변수 + 곡선과 거리 <= 통로 (POSITIONTUBEG)
%     curveRmin        곡선 곡률 반경 하한 [m], [] = 끔. 수직 구간을 뺀 곡선 (천이 관문 ~ 끝, 역천이 처음 ~ 관문)
%                      표본 1001 점 (CURVATURERowsG)
%     tubeVar          통로 폭을 변수로 [tubeMin, curveTube]
%     vGateMax         관문 노드 |u_b|, |w_b| 상한 [m/s], [] = 끔
%     Tfree · Tbounds  천이 구간 시간을 변수로
%     objRef · wM · wBand · bandStart · bandStartRotor · wE · wT · wSmooth  목적 (PLANOBJECTIVEG)
%     startOffBound    출발값을 범위 끝에서 살짝 띄움
%   공통      pathShape 'rightAngle' = 곡선 직선 2 개, 모서리 (관문) = 순항 고도에서 정지
%             (천이 : 수직 상승 -> 순항 고도 유지 천이, 역천이 : 순항 고도 유지 감속 -> 수직 착륙)
%   천이만    Vend · takeoff · climbMax (수직 상승률 상한) · takeoffBox
%   역천이만  Vcruise · landing · hCruise · hMin · sinkProfile (착륙 하강률, 항상 켜짐) · touchdown ·
%             alphaRate · speedRate · landingBox · guessShape

fwd = strcmp(parts.dir, 'fwd');
nm  = parts.name;
if nargin < 2 || isempty(prob), prob = struct(); end
retiredCheckG(prob);
alwaysOnCheckG(prob);      % 고도 단조 · 틸트 한 방향 · 로터 변화율 · (역천이) 착륙 하강률 = 항상 켜짐
prob = rmfield(prob, intersect(fieldnames(prob), {'tiltTable', 'tiltTabKind', 'tiltTabSpeed', 'curveMerge'}));   % 옛 해 설정의 고정된 칸
if ~fwd && isfield(prob, 'sinkProfile') && islogical(prob.sinkProfile)
    prob.sinkProfile = [];   % true = 기본 하강 프로파일 (false 는 위에서 거부됨)
end
prob = defaults(prob, p, fwd);
if fwd, Vref = prob.Vend; else, Vref = prob.Vcruise; end   % 순항 속력
% 계획 한계는 기체 한계를 안 넘음 (s.plan <= s.judge <= 하드웨어)
prob.elevMax  = min(prob.elevMax,  p.act.elevMax);
prob.elevRate = min(prob.elevRate, p.act.elevRate);
prob.tiltRate = min(prob.tiltRate, p.sched.tiltRate);
prob.nMax     = min(prob.nMax,     p.rotor.nMax);
prob.rotorRateAcc = min(prob.rotorRateAcc, pickField(p.act, 'rotorRateAcc', Inf));
prob.rotorRateDec = min(prob.rotorRateDec, pickField(p.act, 'rotorRateDec', Inf));
if ~(isfinite(prob.rotorRateAcc) && isfinite(prob.rotorRateDec) && ...
     prob.rotorRateAcc > 0 && prob.rotorRateDec > 0)
    error([nm ':rotorRate'], 'rotorRateAcc/Dec must be finite and positive (always on).');
end
p.act.rotorRateAcc = prob.rotorRateAcc;
p.act.rotorRateDec = prob.rotorRateDec;
p.ctrl.azMax   = [];          % 승차감 한계는 계획 안 함
p.ctrl.jerkMax = [];
if ~fwd
    % 착륙 하강률 : 지면 근처 하강률 <= factor * v(h), 관문 속력 Vgate 아래에서 켜짐 (h = 지면 위 m)
    if ~isempty(prob.sinkProfile)
        sp = prob.sinkProfile;
        if ~isfield(sp, 'factor') || isempty(sp.factor), sp.factor = designSpecG().plan.sinkFactor; end
        if numel(sp.h) ~= numel(sp.v) || any(diff(sp.h) <= 0) || any(sp.v <= 0) || ...
                numel(sp.Vgate) ~= 2 || diff(sp.Vgate) <= 0 || sp.factor <= 0 || sp.factor > 1
            error([nm ':sinkProfile'], ...
                  'sinkProfile needs increasing h, positive v, Vgate [lo hi] and 0 < factor <= 1.');
        end
        sp.hGround = -prob.hCruise;
        prob.sinkProfile = sp;
    end
    p.ctrl.sinkProfile = prob.sinkProfile;
    % 접지 : 계획이 지면에서 이 하강률 [m/s] 로 끝남
    if ~isempty(prob.touchdown)
        if prob.touchdown <= 0
            error([nm ':touchdown'], 'touchdown must be a positive sink [m/s].');
        end
        if isempty(prob.landing)
            error([nm ':touchdownLanding'], 'touchdown ends ON the ground: it needs the landing segment.');
        end
    end
    p.ctrl.touchdownSink = prob.touchdown;
end
p.rotor.model               = 'quadratic';   % finite at any inflow, no 1/n
p.rotor.allowStop           = true;          % the rear rotors may be SWITCHED OFF
p.opt.thrustUsesLaggedRotor = true;          % motor lag inside the force path
p.opt.tiltLimiter           = 'bypass';      % no limiter state in the plan

%% ---- Mesh --------------------------------------------------------------
if isempty(prob.mesh)
    tTr = linspace(0, prob.T, prob.N).';
else
    tTr = prob.mesh(:);
    if tTr(1) ~= 0 || any(diff(tTr) <= 0)
        error([nm ':mesh'], 'prob.mesh must start at 0 and increase.');
    end
    prob.T = tTr(end);
    prob.N = numel(tTr);
end
prob.mesh = tTr;                               % transition mesh, as given

%% ---- 앞뒤 구간 (이륙 · 착륙 · 정착) -------------------------------------
%   이륙 : 지면에서 관문 높이까지 수직 상승 (gate 'time' = 관문이 구간 끝, 'height' = 수직일 때 hGate 이하)
%   착륙 : 관문 (천이 마지막 노드) 에서 지면까지 수직 하강
%   정착 : 명령 = 끝 트림 고정, 끝 조건 줄은 정착 노드 전부
iGate = [];   iVert = [];   iSettle = [];
to = [];   ld = [];
if fwd
    prob.Ttakeoff = 0;
    if ~isempty(prob.takeoff)
        to = prob.takeoff;
        if ~isfield(to, 'T')     || isempty(to.T),     to.T     = 5;    end
        if ~isfield(to, 'n')     || isempty(to.n),     to.n     = 20;   end
        if ~isfield(to, 'hGate') || isempty(to.hGate), to.hGate = 1;    end
        if ~isfield(to, 'xBand') || isempty(to.xBand), to.xBand = 0.05; end
        if ~isfield(to, 'gate')  || isempty(to.gate),  to.gate  = 'time'; end
        if ~isfield(to, 'xLean') || isempty(to.xLean), to.xLean = 0;    end   % 옛 해 설정 = 수직 그대로
        if to.T <= 0 || to.n < 1 || to.hGate <= 0 || to.xBand <= 0
            error([nm ':takeoff'], 'takeoff needs T, n, hGate, xBand > 0.');
        end
        if ~(isscalar(to.xLean) && isfinite(to.xLean) && to.xLean >= 0)
            error([nm ':xLean'], 'takeoff.xLean 은 0 이상 유한한 값 [m].');
        end
        if to.xLean > 0 && isfield(prob, 'takeoffBox') && isequal(prob.takeoffBox, true)
            error([nm ':xLean'], 'takeoff.xLean > 0 (수평 이탈 허용) 과 takeoffBox (|xe| <= xBand) 는 같이 못 씀.');
        end
        if ~any(strcmp(to.gate, {'time', 'height'}))
            error([nm ':takeoffGate'], 'takeoff.gate is ''time'' or ''height''.');
        end
    end
else
    prob.Tlanding = 0;
    if ~isempty(prob.landing)
        ld = prob.landing;
        if ~isfield(ld, 'T')     || isempty(ld.T),     ld.T     = 12;   end
        if ~isfield(ld, 'n')     || isempty(ld.n),     ld.n     = 30;   end
        if ~isfield(ld, 'hGate') || isempty(ld.hGate), ld.hGate = prob.hMin; end
        if ~isfield(ld, 'xBand') || isempty(ld.xBand), ld.xBand = 0.05; end
        if ld.T <= 0 || ld.n < 1 || ld.xBand <= 0
            error([nm ':landing'], 'landing needs T, n, xBand > 0.');
        end
    end
end
prob.Tsettle = 0;
st = [];
if ~isempty(prob.settle)
    st = prob.settle;
    if ~isfield(st, 'T') || isempty(st.T), st.T = 1.0; end
    if ~isfield(st, 'n') || isempty(st.n), st.n = 5;   end
    if st.T <= 0 || st.n < 1
        error([nm ':settle'], 'settle needs T > 0 and n >= 1.');
    end
end
if fwd
    [tk, seg] = meshG(tTr, to, {st});
    if ~isempty(to)
        to.n     = seg.front.n;
        iGate    = to.n + 1;                   % 마지막 수직 노드
        iVert    = 1 : iGate;
        prob.takeoff  = to;
        prob.Ttakeoff = to.T;
    end
    nTrans = seg.transEnd;
    if ~isempty(st)
        st.n         = seg.back(1).n;
        iSettle      = seg.back(1).idx;        % 이음 노드 포함
        prob.settle  = st;
        prob.Tsettle = st.T;
    end
else
    [tk, seg] = meshG(tTr, [], {ld, st});
    jb = 0;
    if ~isempty(ld)
        jb    = jb + 1;
        ld.n  = seg.back(jb).n;
        iVert = seg.back(jb).idx;              % 관문 노드 포함
        iGate = iVert(1);                      % 천이 마지막 노드
        prob.landing  = ld;
        prob.Tlanding = ld.T;
    end
    prob.iGate = iGate;
    nTrans = numel(tk);                        % 정착 고정이 시작하는 노드
    if ~isempty(st)
        jb      = jb + 1;
        st.n    = seg.back(jb).n;
        iSettle = seg.back(jb).idx;            % 이음 노드 포함
        nTrans  = iSettle(1);
        prob.settle  = st;
        prob.Tsettle = st.T;
    end
end
prob.N     = numel(tk);                        % 모든 구간의 노드 수
prob.Tplan = tk(end);
validateCommandGridG(tk, p, prob);
if isempty(iSettle), prob.termNodes = prob.N; else, prob.termNodes = iSettle; end

N    = prob.N;
dtk  = diff(tk);
nMid = N - 1;

%% ---- Unknowns ----------------------------------------------------------
[lmItems, lmW, lmLo, lmHi] = lmSpecG(prob);
prob.limitMargin = lmItems;   prob.limitMarginW = lmW;
prob.limitMarginMin = lmLo;   prob.limitMarginMax = lmHi;
if isempty(iGate)
    if fwd
        error([nm ':noTakeoff'], '지도 곡선은 이륙 조각이 필요함 (prob.takeoff = false 미지원).');
    else
        error([nm ':noLanding'], '지도 곡선은 착륙 조각이 필요함 (prob.landing = false 미지원).');
    end
end
% 지도 곡선 : 5 차, 3 구간 = 천이 [수직 + 천이 2] / 역천이 [천이 2 + 수직], 구간 사이 모두 C3 (2 겹)
%   prob.curveSeg = 구간마다 조각 수 (기본 [1 1 1] = 제어점 10).  늘리면 구간 안에 홑 매듭이 생겨 제어점이 늘어남.
%   이어 풀기에서 매듭을 끼운 해 (같은 곡선, 제어점만 늘림) 를 받을 때 씀 : 제어점 수가 출발 해와 같아야 그대로 이어 받음
spP = 5;                                       % 차수
curveSeg  = prob.curveSeg(:).';
curveMult = [2 2];
if numel(curveSeg) ~= 3 || any(curveSeg < 1) || any(curveSeg ~= round(curveSeg))
    error([nm ':curveSeg'], 'curveSeg = 구간 3 개의 조각 수 (1 이상 정수).');
end
nCp = sum(curveSeg) + sum(curveMult - 1) + spP;   % 기본 10
% 자유 T : 천이 구간 시간 T 만 변수. 노드 수 고정, 구간 시간 = dtk0 + T dtkT (TIMEGRIDG)
if prob.Tfree
    if ~isempty(lmItems)
        error([nm ':Tfree'], '자유 T 와 여유 최대화 (limitMargin) 는 같이 못 씀 (marginRowsG 피치 줄).');
    end
    if ~strcmpi(prob.commandMode, 'continuous')
        error([nm ':Tfree'], '자유 T 는 commandMode continuous 만 (노드가 5 ms 시계에 못 맞음).');
    end
    if numel(prob.Tbounds) ~= 2 || prob.Tbounds(1) <= 0 || prob.Tbounds(1) >= prob.Tbounds(2)
        error([nm ':Tbounds'], 'Tbounds = [하한 상한], 0 < 하한 < 상한.');
    end
    prob.rotorRateMode = 'gap';                % 5 ms 줄은 줄 수가 T 를 따라 바뀜 (RATEROWSG)
end
posOn = prob.curveTube > 0;
if posOn && (prob.curveBand > 0 || prob.curveBandVert > 0)
    error([nm ':curveTube'], '위치 통로 (curveTube) 와 속도 띠 (curveBand) 는 같이 못 씀.');
end
tiltTab = tableSetup(prob, Vref, nm, fwd);     % 속력 - 틸트 표
nTab    = numel(tiltTab.V);
L  = var_index(N, lmItems, nCp, prob.Tfree, posOn, prob.tubeVar && posOn, nTab);
nx = L.nx;   nz = L.nz;   nu = L.nu;   nv = L.nv;   nL = L.nL;   nTot = L.nTot;
if fwd
    iTr = (iGate : nTrans-1).';                % 천이 구간 번호 (관문 ~ 정착 앞)
else
    iTr = (1 : iGate-1).';                     % 천이 구간 번호 (맨 앞 ~ 관문)
end
dtk0  = dtk;   dtk0(iTr) = 0;
dtkT  = zeros(size(dtk));   dtkT(iTr) = dtk(iTr) / prob.T;
nvOld = nx + nz + nu;                          % 위치 [h xe] 를 담은 14 칸 출발값 (parts.mapGuess 가 변환)

%% ---- End points -------------------------------------------------------
if fwd
    tp = trimPointsG(p, prob.Vend, 0, prob.dH);      % 호버 0, 순항 dH
    x0 = tp.hover.x;    z0 = tp.hover.z;    u0 = tp.hover.u;
    xf = tp.cruise.x;   zf = tp.cruise.z;   uf = tp.cruise.u;
    info.hover  = struct('x', x0, 'z', z0, 'u', u0);
    info.cruise = struct('x', xf, 'z', zf, 'u', uf);
    xc = xf;   zc = zf;                              % 순항점
    xStart = 0;                                      % 곡선 시작 전방
else
    tp = trimPointsG(p, prob.Vcruise, prob.dH, 0);   % 호버 dH, 순항 0
    x0 = tp.cruise.x;   z0 = tp.cruise.z;   u0 = tp.cruise.u;
    xf = tp.hover.x;    zf = tp.hover.z;    uf = tp.hover.u;
    info.cruise = struct('x', x0, 'z', z0, 'u', u0);
    info.hover  = struct('x', xf, 'z', zf, 'u', uf);
    xc = x0;   zc = z0;
    xStart = x0(6);
end
% 직각 경로 (수평 천이 · 역천이) : 관문 (모서리) = 순항 고도, 순항 쪽 조각의 고도 제어점 고정 (아래 제어점 범위),
%   관문 노드 정지
rightAngle = strcmpi(prob.pathShape, 'rightAngle');
if rightAngle
    if fwd
        okRA = strcmp(to.gate, 'height') && abs(to.hGate - xf(5)) < 1e-9 && to.xLean == 0 ...
               && ~(isfield(to, 'vGate') && ~isempty(to.vGate) && to.vGate > 0);
    else
        okRA = ~isempty(ld) && abs(ld.hGate - prob.hCruise) < 1e-9;
    end
    if ~okRA || prob.wGeo > 0 || ~isempty(prob.curveRmin)
        error([nm ':rightAngle'], ['rightAngle : 관문 = 순항 고도 (천이 takeoff.gate height · xLean 0 · vGate 없음, ' ...
                                   '역천이 landing.hGate = hCruise), wGeo 0, curveRmin [].']);
    end
    if isempty(prob.vGateMax), prob.vGateMax = prob.term.V; end   % 모서리 = 호버 정지 [m/s]
end

%% ---- Initial guess -----------------------------------------------------
%   출발 해 (prob.warmStart) 를 이 격자로 옮김, 없으면 parts.guess.  출발 해는 출발값일 뿐 :
%   문제 · 한계 · 끝점은 그대로
if isstruct(prob.warmStart) && isfield(prob.warmStart, 't')
    W  = prob.warmStart;
    if size(W.z, 1) == nz + 1
        W.z = W.z(2:end, :);   % limiter 상태가 있던 옛 해 : 그 줄만 뺌
    end
    % 정착 노드 = 출발 해 마지막 상태 (늘이지 않고 자름), 명령 = 끝 트림
    if strcmpi(prob.warmStartMode, 'hs')
        [Xa, Za, Ua] = Node_StateNCmd(W, tk, p, prob.commandMode);   % 계획의 HS 3 차 상태 + 정확한 구동기 지연
        Xw = [Xa; Za; Ua];
    else
        Xw = interp1(W.t(:), [W.x; W.z; W.u].', min(tk, W.t(end)), 'pchip').';
        Xw(nx+nz+(1:nu), :) = interp1(W.t(:), W.u.', min(tk, W.t(end)), 'linear').';   % 명령 = 직선
    end
    for kt = iSettle(:).'
        if fwd
            Xw(6, kt) = Xw(6, nTrans) + prob.Vend*(tk(kt) - tk(nTrans));   % 순항 속력으로 전진
        else
            Xw(6, kt) = Xw(6, nTrans);                                     % 호버 : 전방 그대로
        end
        Xw(nx+nz+(1:nu), kt) = uf;
    end
    G14 = Xw;                                     % 14 x N : [u w q th h xe; z; u]
    G14(:,1) = [x0; z0; u0];                      % 출발 = 이 점
    info.guess = 'warmStart';
else
    [V14, info.guessInfo] = parts.guess(tk, prob, p, nvOld, x0, z0, u0, xf, zf, uf, nTrans, tiltTab);
    G14 = reshape(V14, nvOld, N);
    info.guess = 'trim';
end
% 정확한 이어 풀기 : 같은 격자 · 같은 곡선 구조의 해는 변수 그대로
W = prob.warmStart;
exactWarm = isstruct(W) && all(isfield(W, {'s', 'sd', 'as', 'cp', 'knots', 'kappa', 'xm', 'sm', 'sdm'})) ...
    && numel(W.t) == N && max(abs(W.t(:) - tk(:))) < 1e-9 && size(W.cp, 1) == nCp;
% 격자만 바뀐 이어 풀기 : 곡선 (제어점 · 매듭 · kappa) 그대로, 노드 · 가운데 점 값은 옛 해의
%   3 차 곡선 (노드 + 가운데 점 pchip), 명령 · a_s 는 직선
interpWarm = ~exactWarm && isstruct(W) && all(isfield(W, {'s', 'sd', 'as', 'cp', 'knots', 'kappa', 'xm', 'sm', 'sdm', 'tm'})) ...
    && size(W.cp, 1) == nCp && abs(W.t(end) - tk(end)) < 1e-9;
if ~fwd        % 역천이 : 관문 시각도 같아야 함 (관문 노드 s = kappa 고정)
    interpWarm = interpWarm && isfield(W, 'iGate') && abs(W.t(W.iGate) - tk(iGate)) < 1e-9;
end
if exactWarm
    Vn0   = [W.x(1:4,:); W.s; W.sd; W.z; W.u; W.as];
    C0    = W.cp;   kappa = W.kappa;   knots = W.knots;
    Xm0   = [W.xm(1:4,:); W.sm; W.sdm];
    info.mapGuess = struct('exact', true, 'kappa', kappa);
    info.guess = 'warmStartExact';
elseif interpWarm
    [tAll, io] = sort([W.t(:); W.tm(:)]);
    XA  = [[W.x(1:4,:); W.s; W.sd], [W.xm(1:4,:); W.sm; W.sdm]];
    ppX = pchip(tAll, XA(:, io));
    tmd = (tk(1:end-1) + tk(2:end)) / 2;
    Xn  = ppval(ppX, tk(:).');   Xm0 = ppval(ppX, tmd(:).');
    Zn  = interp1(W.t(:), W.z.', tk(:), 'pchip').';
    tkc = min(tk(:), W.t(end));   % 끝 시각 자름 : 시각 옮김 뒤 W.t(end) 가 ~1e-14 s 짧으면 직선 보간 끝이 NaN
    Un  = interp1(W.t(:), W.u.', tkc, 'linear').';
    An  = interp1(W.t(:), W.as(:), tkc, 'linear').';
    Xn(5,:)  = min(max(Xn(5,:), 0), 1);    Xn(6,:)  = max(Xn(6,:), 0);
    Xm0(5,:) = min(max(Xm0(5,:), 0), 1);   Xm0(6,:) = max(Xm0(6,:), 0);
    if ~fwd, Xn(5, iGate) = W.kappa;   Xn(5, end) = 1; end   % 관문 · 끝 노드 s (범위로 고정되는 값)
    Vn0 = [Xn; Zn; Un; An];
    C0  = W.cp;   kappa = W.kappa;   knots = W.knots;
    info.mapGuess = struct('exact', false, 'interp', true, 'kappa', kappa);
    info.guess = 'warmStartInterp';
else
    [Vn0, C0, kappa, knots, info.mapGuess] = parts.mapGuess(G14, tk, iGate, spP, curveSeg, curveMult);
    % 경계에서 떼기 : FMINCON interior-point 는 경계에 1e-6 안으로 붙은 출발값을 범위의 45 % 안쪽으로 밂
    %   -> 자유 노드 (출발 · 관문 · 끝 노드 빼고) 의 s 는 [sIn, 1 - sIn], s_d 는 sIn / Tplan 이상에서 출발
    sIn  = 1e-4;
    kFr  = setdiff(2:N-1, iGate);
    Vn0(L.s, kFr)  = min(max(Vn0(L.s, kFr), sIn), 1 - sIn);
    Vn0(L.sd, kFr) = max(Vn0(L.sd, kFr), sIn / prob.Tplan);
    % 가운데 점 = 정확한 Hermite 식 -> 보간 줄은 만족한 채 출발
    V0 = Vn0(:);
    Vm = zeros(nx*nMid, 1);
    Fg = zeros(nx, N);
    for k = 1:N
        vk      = V0((k-1)*nv + (1:nv));
        fk      = planDynamic(vk(1:nx+nz), vk(nx+nz+(1:nu)), p);
        Fg(:,k) = [fk(1:4); vk(L.sd); vk(L.as)];      % ds/dt = s_d, d(s_d)/dt = a_s
    end
    for k = 1:nMid
        xa = V0((k-1)*nv + (1:nx));   xb = V0(k*nv + (1:nx));
        Vm((k-1)*nx + (1:nx)) = 0.5*(xa + xb) + (dtk(k)/8)*(Fg(:,k) - Fg(:,k+1));
    end
    Xm0 = reshape(Vm, nx, nMid);                      % s 가 0 ~ 1 밖이면 S_TO_POSITION 에러
    Xm0(L.s,:)  = min(max(Xm0(L.s,:), sIn), 1 - sIn);
    Xm0(L.sd,:) = max(Xm0(L.sd,:), sIn / prob.Tplan);
end
if numel(knots) - spP - 1 ~= nCp
    error([nm ':nCp'], '곡선 제어점 수 %d ~= %d.', numel(knots) - spP - 1, nCp);
end
V0 = [Vn0(:); Xm0(:); C0(:)];
if L.nPos > 0
    % 위치 출발값 : 출발 해가 위치 변수를 가진 해면 그 위치, 아니면 곡선 위 점 P(s)
    sN   = min(max(V0((0:N-1)*nv + L.s), 0), 1);
    posG = s_to_position(sN, C0, knots, spP);          % N x 2 [xe h]
    if (exactWarm || interpWarm) && isfield(W, 'posState') && W.posState
        posG = interp1(W.t(:), [W.x(6,:); W.x(5,:)].', tk(:), 'pchip');
    elseif isstruct(W) && isfield(W, 'posState') && W.posState
        % 곡선 구조가 바뀐 이어 풀기 : 옛 해의 실제 위치 (G14 5 · 6 행 = h · xe)
        posG = [G14(6,:).', G14(5,:).'];
    end
    posG(1,:) = [xStart, x0(5)];                       % 출발점 = 곡선 시작
    V0 = [V0; posG(:,1); posG(:,2)];
end
if nL > 0
    V0 = [V0; zeros(nL, 1)];   % 자리만. 실제 출발값은 FMINCON_SOLVER 의 LMSTART
end
if L.T > 0, V0 = [V0; prob.T]; end
if L.tubeW > 0, V0 = [V0; (1 - 1e-3)*prob.curveTube]; end   % 통로 폭 출발 = 상한 바로 안
Vn0 = reshape(V0(1:nv*N), nv, N);                           % 틸트 표 출발값 (WARMTABLE)
V0  = [V0; warmTable(W, tiltTab, TiltScheduleSpeed(Vn0(1,:), Vn0(2,:), Vn0(4,:), tiltTab.speed), ...
                     Vn0(nx+nz+3,:), nm)];

%% ---- Bounds -----------------------------------------------------------
[pUp, pDn] = pitchLimG(p);
bd = optimization_param().bound;
% 5 = s (0 ~ 1), 6 = s_d (>= 0), 15 = a_s.  위치 범위는 제어점에
lbNode = [  bd.uMin;  -bd.wMax; -bd.qMax; -pDn; 0;  0; ...
             0; p.rotor.nMin; 0; -prob.elevMax; ...
            p.rotor.nMin; 0; 0; -prob.elevMax; ...
            -Inf ];
ubNode = [  prob.Vmax;   bd.wMax;  bd.qMax;  pUp; 1; Inf; ...
          pi/2; prob.nMax; prob.nMax;  prob.elevMax; ...
          prob.nMax; prob.nMax; pi/2;  prob.elevMax; ...
          Inf ];
% 고정된 서보의 상태 = 명령 (명령에 바깥 범위) -> 상태 범위를 bd.lockOpen (1 deg) 만큼 열어 둘이 안 싸움
lockOpen = bd.lockOpen;
tiltLocked = isfield(p.lag, 'tauTilt') && ~isempty(p.lag.tauTilt) && p.lag.tauTilt == 0;
if tiltLocked
    lbNode(7)  = lbNode(7)  - lockOpen;   ubNode(7)  = ubNode(7)  + lockOpen;
end
if elevLockedG(p)
    lbNode(10) = lbNode(10) - lockOpen;   ubNode(10) = ubNode(10) + lockOpen;
end
lb = repmat(lbNode, N, 1);
ub = repmat(ubNode, N, 1);
iStart = 1 : L.nX + nu;
if fwd                                                       % 출발 = 호버, s = s_d = 0 (a_s 자유)
    lb(iStart) = [x0(1:4); 0; 0; z0; u0];   ub(iStart) = lb(iStart);
else                                                         % 출발 = 순항, s = 0, s_d 자유 (순항 속력 = 곡선 기울기 x s_d)
    lb(iStart) = [x0(1:4); 0; 0;   z0; u0];
    ub(iStart) = [x0(1:4); 0; Inf; z0; u0];
end
for k = iVert                                                % 수직 구간 (이륙 · 착륙) : 틸트 명령 0
    b = (k-1)*nv + (1:nv).';
    ub(b(13)) = 0;
    if k > 1, lb(b(7)) = -lockOpen; end                      % 틸트 상태, 위 참고
end
bG = (iGate-1)*nv;                                           % 관문 노드
lb(bG + L.s) = kappa;   ub(bG + L.s) = kappa;
if ~isempty(prob.vGateMax)
    lb(bG + [1 2]) = max(lb(bG + [1 2]), -prob.vGateMax);   % u_b, w_b
    ub(bG + [1 2]) = min(ub(bG + [1 2]),  prob.vGateMax);
end
lb((N-1)*nv + L.s) = 1;   ub((N-1)*nv + L.s) = 1;           % 마지막 노드 = 곡선 끝
% 끝 조건 : 한 점이 아니라 범위, 마지막 노드 또는 정착 노드 전부
tm = prob.term;
if fwd                                                       % 순항 : 틸트 90, 뒤 로터 정지
    for kt = prob.termNodes(:).'
        b  = (kt-1)*nv + (1:nv).';
        lb(b(3))  = -tm.q;                     ub(b(3))  = tm.q;             % pitch rate
        lb(b(7))  = p.sched.tiltFinal - tm.tilt;   ub(b(7))  = p.sched.tiltFinal + tm.tilt*tiltLocked;
        lb(b(13)) = p.sched.tiltFinal - tm.tilt;   ub(b(13)) = p.sched.tiltFinal;
        lb(b(9))  = 0;   ub(b(9))  = tm.nRear;                                % rear rotor stopped
        lb(b(12)) = 0;   ub(b(12)) = 0;                                       % and commanded off
    end
else                                                         % 호버 : 기체 속도 +-term.V, 틸트 0
    for kt = prob.termNodes(:).'
        b  = (kt-1)*nv + (1:nv).';
        lb(b(1))  = -tm.V;                     ub(b(1))  = tm.V;             % ub
        lb(b(2))  = -tm.V;                     ub(b(2))  = tm.V;             % wb
        lb(b(3))  = -tm.q;                     ub(b(3))  = tm.q;             % pitch rate
        if ~isempty(prob.touchdown)
            ub(b(2)) = prob.touchdown + 2*tm.V;                              % 지면에서 접지 하강률로
        end
        lb(b(7))  = -tm.tilt*tiltLocked;       ub(b(7))  = tm.tilt;
        lb(b(13)) = 0;                         ub(b(13)) = tm.tilt;
    end
end
for kt = iSettle(:).'                                        % 정착 : 명령 = 끝 트림
    b = (kt-1)*nv + (1:nv).';
    lb(b(nx+nz+(1:nu))) = uf;   ub(b(nx+nz+(1:nu))) = uf;
end
if ~fwd
    % 역천이 뒤 로터 : 시작 tRearOn 뒤부터 끝까지 명령 >= 최저 회전수 (미리 돌려둠).
    %   정지 -> 호버 회전수는 로터 가속 한계로 수 초 걸리고, 날개가 실속에 가까워질 때 바로 힘을 내야 함.
    %   tRearOn = 0 -> nMin 가속 시간 + 재시동 지연 (0.2 s 가정)
    tRearOn = 0.5;
    for k = find(tk(:).' >= tRearOn)
        b = (k-1)*nv;
        lb(b + 12) = max(lb(b + 12), p.rotor.nMin);
    end
end
% 'free' 저속 틸트 0 : prob.tiltZeroTime [s] 부터 끝까지 틸트 명령 = 0 고정 (변수 고정).
%   봉투선 위 = 0 인 구간을 "틸트 <= 0" 줄과 범위 "틸트 >= 0" 로 같이 누르면 내부점법이 설 안쪽이 없음
%   (표 방식이 0 칸을 TABLEFIXED 로 고정하는 것과 같은 이유).  시각은 설정값 (속력을 보고 노드를 고르지 않음)
if strcmpi(prob.tiltTabMode, 'free') && ~isempty(prob.tiltZeroTime)
    iCz = ((find(tk(:).' >= prob.tiltZeroTime - 1e-9)) - 1)*nv + nx + nz + 3;
    lb(iCz) = 0;   ub(iCz) = 0;   V0(iCz) = 0;
end
% 띠 0 (틸트 명령 = 표, 등식) : 표 노드 (명령이 고정 아닌 노드) 의 명령 범위 중 0 · 90 deg 쪽만 bd.lockOpen 만큼 엶.
%   표 값은 표 칸 범위 (0 ~ 90) 와 B-스플라인 성질 (무게 0 이상 · 합 1) 로 이미 0 ~ 90 안 -> 이 두 범위는 표와 겹침.
%   안 열면 표가 0 또는 90 으로 고정된 속력 (역천이 4 m/s 이하 = 0, 표 칸 0 · 90 고정 구간) 에서 명령이 등식과 범위에
%   함께 묶여 안쪽이 없음 (내부점법 정체, 출발값을 범위 끝에서 띄우는 처리가 등식을 깸).
%   0 · 90 이 아닌 범위 (끝 조건 등) 는 그대로
if L.nTab > 0 && ~strcmpi(prob.tiltTabMode, 'free') && isfield(prob, 'tiltTabBand') && ~isempty(prob.tiltTabBand) && prob.tiltTabBand == 0
    iCmd = (0:N-1).'*nv + nx + nz + 3;
    onTab = lb(iCmd) < ub(iCmd);
    k0 = iCmd(onTab & abs(lb(iCmd)) <= 1e-12);          lb(k0) = -lockOpen;
    k9 = iCmd(onTab & abs(ub(iCmd) - pi/2) <= 1e-12);   ub(k9) = pi/2 + lockOpen;
end
% 가운데 점 기체 상태 : 노드와 같은 상자
lb = [lb; repmat(lbNode(1:nx), nMid, 1)];
ub = [ub; repmat(ubNode(1:nx), nMid, 1)];
if ~isempty(prob.pitchMinTrans)                              % 천이 구간 피치 하한
    if fwd                                                   % 관문 ~ 끝 : 노드 kP.. N, 가운데 점 kP.. N-1
        kP = 2;
        if ~isempty(iGate), kP = max(iGate, 2); end
        iP = [((kP:N) - 1)*nv + 4, nv*N + ((kP:nMid) - 1)*nx + 4].';
    else                                                     % 처음 ~ 관문 : 노드 2.. iGate, 가운데 점 1.. iGate-1
        iP = [((2:iGate) - 1)*nv + 4, nv*N + ((1:iGate-1) - 1)*nx + 4].';
    end
    lb(iP) = max(lb(iP), prob.pitchMinTrans);
    if isfield(prob, 'pitchMaxTrans') && ~isempty(prob.pitchMaxTrans)   % 천이 구간 피치 상한 (계획만)
        ub(iP) = min(ub(iP), prob.pitchMaxTrans);
    end
    if any(lb(iP) > ub(iP))
        error([nm ':pitchMinTrans'], '피치 하한이 상한보다 큼 (고정 노드 또는 기체 상한).');
    end
end
% 제어점 범위
if fwd
    % 전방 상한은 끝 제어점에만 (전방 단조 줄이 나머지를 그 아래로 묶음)
    lbCx = repmat(bd.xeMin, nCp, 1);   ubCx = Inf(nCp, 1);
    ubCx(nCp) = prob.xMax;
    lbCh = repmat(bd.hMin,  nCp, 1);   ubCh = repmat(prob.hMax, nCp, 1);
    lbCx(1:spP+1) = 0;   ubCx(1:spP+1) = 0;            % 이륙 수직 : 조각 1 의 전방 제어점 6 개 = 0
    if to.xLean > 0                                    % 수평 이탈 허용 (2026-11-24) : 제어점 4 ~ 6 은 0 ~ xLean
        ubCx(4:spP+1) = to.xLean;                      %   1 ~ 3 = 0 : 출발 접선 수직 · 출발 곡률 0 (지면에서 수직으로 뜸)
    end                                                %   이륙 조각 곡선 전방 <= 제어점 최대 (B-스플라인 볼록 껍질) <= xLean
    lbCh(1) = x0(5);     ubCh(1) = x0(5);              % 곡선 시작 = 출발 고도
    lbCh(nCp) = xf(5) - tm.h;   ubCh(nCp) = xf(5) + tm.h;   % 곡선 끝 = 순항 고도 +- 띠
    if rightAngle                                      % 관문 ~ 끝 곡선의 고도 제어점 = 순항 고도 -> 곡선 = 직선 2 개
        jR = any(full(bspline_path(knots, spP, linspace(kappa, 1, 201).')) > 0, 1);
        lbCh(jR) = xf(5);   ubCh(jR) = xf(5);
    end
else
    % 고도는 순항 기준 : 관문 landing.hGate - hCruise, 천장 hMax - hCruise, 지면 -hCruise
    hHi      = prob.hMax - prob.hCruise;
    hGround  = -prob.hCruise;
    hGateRel = prob.landing.hGate - prob.hCruise;
    lbCx = repmat(bd.xeMin, nCp, 1);   ubCx = repmat(prob.xMax, nCp, 1);
    lbCh = repmat(hGround, nCp, 1);    ubCh = repmat(hHi, nCp, 1);
    lbCx(1) = x0(6);     ubCx(1) = x0(6);              % 곡선 시작 = 출발 전방
    lbCh(1:4) = x0(5);   ubCh(1:4) = x0(5);            % 시작 4 개 = 순항 고도 (G3)
    ubCh(5)   = x0(5) + designSpecG().back.climbAllow; % 시작 직후 허용 상승 (그 뒤 단조 감소, 아래 곡선 모양)
    lbCh(nCp) = max(xf(5) - tm.h, hGround);   ubCh(nCp) = xf(5) + tm.h;   % 곡선 끝 = 지면 호버 띠
    if ~isempty(prob.touchdown), ubCh(nCp) = xf(5) + 0.02; end
    if rightAngle                                      % 처음 ~ 관문 곡선의 고도 제어점 = 순항 고도 -> 곡선 = 직선 2 개
        jR = any(full(bspline_path(knots, spP, linspace(0, kappa, 201).')) > 0, 1);
        lbCh(jR) = x0(5);   ubCh(jR) = x0(5);
    end
end
lb = [lb; lbCx; lbCh];   ub = [ub; ubCx; ubCh];
if L.nPos > 0                                      % 위치 [xe; h] : 출발점 고정, 최대 수평거리 · 마지막 고도 띠
    if fwd, hLow = bd.hMin; else, hLow = hGround; end
    lbP = [repmat(bd.xeMin, N, 1); repmat(hLow, N, 1)];   ubP = Inf(2*N, 1);
    lbP(1)   = xStart;   ubP(1)   = xStart;        % 출발 전방 = 곡선 시작
    lbP(N+1) = x0(5);    ubP(N+1) = x0(5);         % 출발 고도
    ubP(1:N) = min(ubP(1:N), prob.xMax);
    lbP(2*N) = max(lbP(2*N), xf(5) - tm.h);   ubP(2*N) = min(ubP(2*N), xf(5) + tm.h);
    if fwd
        if prob.takeoffBox && ~isempty(iVert)      % 이륙 위치 상자 : 통로가 넓어도 이륙 노드 |xe| <= xBand
            lbP(iVert) = max(lbP(iVert), -to.xBand);   ubP(iVert) = to.xBand;
            lbP(1) = 0;   ubP(1) = 0;
        end
    elseif ~isempty(prob.touchdown)
        ubP(2*N) = min(ubP(2*N), xf(5) + 0.02);
    end
    % 끝 노드 고도 띠는 변수 범위 대신 직선 줄 (아래 '끝 고도 줄').  이어 풀 때 FMINCON 내부점법은 범위 끝에 붙은
    %   출발값을 안쪽으로 옮기고 (STARTOFFBOUND 도), 그게 위치 적분식을 깨서 단계마다 불가능도 약 9e-3 에서 출발했음.
    %   직선 줄은 출발값이 안 지켜도 되고 옮기지도 않음.  일반 고도 하한 (hLow) 은 범위로 남김
    hEndLo = lbP(2*N);   hEndHi = ubP(2*N);
    lbP(2*N) = hLow;     ubP(2*N) = Inf;
    lb = [lb; lbP];   ub = [ub; ubP];
end
if nL > 0
    lb = [lb; lmLo(:)];   ub = [ub; lmHi(:)];   % 항목별 한계의 비율
end
if L.T > 0
    lb = [lb; prob.Tbounds(1)];   ub = [ub; prob.Tbounds(2)];
end
if L.tubeW > 0                                   % 통로 폭 변수 : [tubeMin, curveTube]
    lb = [lb; prob.tubeMin];   ub = [ub; prob.curveTube];
end
lbT = zeros(L.nTab, 1);   ubT = (pi/2)*ones(L.nTab, 1);  % 틸트 표 : 0 ~ 90 deg, 고정 칸 = TABLEFIXED
[fxT, cFxT] = tableFixed(tiltTab);                        %   (첫 칸 0 · 끝 nEnd 칸 90 · 0 만 되는 칸 0)
lbT(fxT) = cFxT;   ubT(fxT) = cFxT;
if strcmpi(prob.tiltTabMode, 'free')                      % 'free' : 표 칸은 쓰는 줄이 없음 -> 출발값으로 고정 (빈 자유도 제거)
    lbT = min(max(V0(L.tab), 0), pi/2);   ubT = lbT;
end
lb = [lb; lbT];   ub = [ub; ubT];

%% ---- Linear inequalities ----------------------------------------------
%   틸트는 한 방향으로만 (항상 켜짐) : 천이 = 순항 쪽 (내림 0), 역천이 = 호버 쪽 (올림 0)
if fwd
    [A, bineq, iRot, wRot] = rateRowsG(L, p, prob, dtk, prob.tiltRate, 0, struct('d0', dtk0, 'dT', dtkT));
else
    [A, bineq, iRot, wRot] = rateRowsG(L, p, prob, dtk, 0, prob.tiltRate, struct('d0', dtk0, 'dT', dtkT));
end
bandRate = struct('A', A(iRot, :), 'b', bineq(iRot), 'w', wRot);   % 로터 변화율 줄 사본 (LIMITBANDG 띠 벌점)
[As, bs]   = speedRowsG(N, nv, prob.Vmax, nTot);   % 대기속력 상한
A = [A; As];   bineq = [bineq; bs];
if ~strcmpi(prob.tiltTabMode, 'free')               % 'free' : 표 칸은 아무 줄에도 안 묶임 (코리도어 · 기울기는 TILTFREECONSTRAINT)
[At, bt] = tableRows(L, tiltTab);                     % 틸트 표 : 단조 + 코리도어
live = full(any(At(:, lb < ub), 2));                  % 고정 칸만 든 줄 = 상수 줄, 뺌
if any(At(~live, L.tab)*lb(L.tab) > bt(~live) + 1e-9)
    error([nm ':tableFixed'], '고정한 표 칸이 코리도어 밖.');
end
A = [A; At(live, :)];   bineq = [bineq; bt(live)];
end
if L.nPos > 0                                         % 끝 고도 줄 (위 위치 범위 참고) : hEndLo <= h_N <= hEndHi
    iE = L.pos.h(end);
    if isfinite(hEndHi), A = [A; sparse(1, iE, 1, 1, nTot)];    bineq = [bineq; hEndHi]; end
    if hEndLo > hLow,    A = [A; sparse(1, iE, -1, 1, nTot)];   bineq = [bineq; -hEndLo]; end
end
if nL > 0                                             % 피치 · 로터 · 엘리베이터 여유 줄
    [Al, bl] = marginRowsG(L, p, prob, dtk);
    A = [A; Al];   bineq = [bineq; bl];
end
%% ---- Curve shape ------------------------------------------------------
% 고도 단조 : 고도 제어점이 한 방향이면 곡선도 (B-스플라인 성질).
%   천이 = 상승만, 역천이 = 시작 직후 한 번 climbAllow 이내 상승 허용 후 하강만 (designSpecG s.back.climbAllow)
jj = (1:nCp-1).';
if fwd                                                % 증가. 끝 nEq 개는 아래 끝 G3 등식이 같게 묶음
    nEq = 4;
    jh  = (1:nCp-nEq).';
    Ah  = sparse([jh; jh], [L.cp.h(jh); L.cp.h(jh+1)], [ones(numel(jh),1); -ones(numel(jh),1)], numel(jh), nTot);
else                                                  % 감소. 단 제어점 4 -> 5 는 빼서 시작 직후 한 번 상승 허용
    jd  = jj(jj ~= 4);                                % (h5 <= 순항 + climbAllow, 제어점 범위) -> 곡선은 많아야 한 번 오르고 그 뒤 하강
    Ah  = sparse([(1:numel(jd)).'; (1:numel(jd)).'], [L.cp.h(jd+1); L.cp.h(jd)], ...
                 [ones(numel(jd),1); -ones(numel(jd),1)], numel(jd), nTot);
end
A = [A; Ah];   bineq = [bineq; zeros(size(Ah, 1), 1)];
% 전방 단조 : 전방 제어점이 안 줄어들면 곡선도 뒤로 안 감 (VFG 최근접점용 "되돌아가지 않는 경로")
%   역천이 끝 (차수 + 1) 개는 아래 착륙 수직 등식이 같게 묶음 -> 그 사이 단조 줄은 등식과 같은 줄.
%   늘 붙어 있는 같은 줄은 KKT 를 특이하게 만듦 (천이 고도 단조가 끝 G3 줄을 빼는 것과 같은 이유) -> 뺌
if fwd, jx = jj; else, jx = (1:nCp-spP-1).'; end
Ax = sparse([jx; jx], [L.cp.xe(jx); L.cp.xe(jx+1)], [ones(numel(jx),1); -ones(numel(jx),1)], numel(jx), nTot);
A = [A; Ax];   bineq = [bineq; zeros(numel(jx), 1)];
% 앞방향 대기속도 단조 (prob.uMonoV [m/s], 천이만) : 관문 노드부터 출발값 수평 속력이 uMonoV 에 닿는 노드까지
%   u_b (무풍 = 동체 앞방향 대기속도) 가 노드 k -> 가운데 점 k -> 노드 k+1 로 안 줄어듦.
%   배포 틸트 표 입력이 동체 앞방향 대기속도라서, 수평 속력 표의 계획 틸트가 속력 하나에 틸트 하나로 옮겨지려면
%   틸트 구간에서 u_b 가 단조여야 함 (MISSION_RELEASE 의 틸트 스케줄 검사)
if fwd && isfield(prob, 'uMonoV') && ~isempty(prob.uMonoV) && isfinite(prob.uMonoV)
    bN  = ((1:N) - 1)*nv;
    vh0 = V0(bN + 1).*cos(V0(bN + 4)) + V0(bN + 2).*sin(V0(bN + 4));
    kE  = find((1:N).' > iGate & vh0(:) >= prob.uMonoV, 1);
    if isempty(kE), kE = nTrans; end
    kk  = (iGate : kE-1).';   nk = numel(kk);
    cN1 = (kk - 1)*nv + 1;   cM = nv*N + (kk - 1)*nx + 1;   cN2 = kk*nv + 1;   r = (1:nk).';
    Au  = [sparse([r; r], [cN1; cM], [ones(nk,1); -ones(nk,1)], nk, nTot)
           sparse([r; r], [cM; cN2], [ones(nk,1); -ones(nk,1)], nk, nTot)];
    A = [A; Au];   bineq = [bineq; zeros(2*nk, 1)];
end
% 관문 고도 = N(kappa) * h
Ng   = full(bspline_path(knots, spP, kappa));
rowG = sparse(ones(1, nCp), L.cp.h.', Ng, 1, nTot);
if fwd
    Aeq = sparse(0, nTot);   beq = zeros(0, 1);
    if strcmp(to.gate, 'height')
        Aeq = [Aeq; rowG];   beq = [beq; to.hGate];
    else                                                         % 'time' : >= hGate
        A = [A; -rowG];      bineq = [bineq; -to.hGate];
    end
    % 끝 G3 : 고도 제어점 끝 nEq (4) 개 같게
    je  = (nCp-nEq+1 : nCp-1).';
    Aeq = [Aeq; sparse([1:nEq-1, 1:nEq-1].', [L.cp.h(je); L.cp.h(je+1)], ...
                       [ones(nEq-1,1); -ones(nEq-1,1)], nEq-1, nTot)];
    beq = [beq; zeros(nEq-1, 1)];
else
    Aeq = rowG;   beq = hGateRel;
    % 착륙 수직 : 끝 제어점 (차수 + 1) 개 전방 같게
    nV  = spP + 1;
    jv  = (nCp-nV+1 : nCp-1).';
    Aeq = [Aeq; sparse([1:nV-1, 1:nV-1].', [L.cp.xe(jv); L.cp.xe(jv+1)], ...
                       [ones(nV-1,1); -ones(nV-1,1)], nV-1, nTot)];
    beq = [beq; zeros(nV-1, 1)];
    % 착륙 위치 상자 (prob.landingBox) : 관문 뒤 모든 노드 전방이 관문 노드 전방 +- landing.xBand 안
    if prob.landingBox && L.nPos > 0
        kB = (iGate+1 : N).';   nB = numel(kB);
        cK = L.pos.xe(kB);   cG = repmat(L.pos.xe(iGate), nB, 1);   rB = (1:nB).';
        Ab = [sparse([rB; rB], [cK; cG], [ones(nB,1); -ones(nB,1)], nB, nTot)
              sparse([rB; rB], [cK; cG], [-ones(nB,1); ones(nB,1)], nB, nTot)];
        A = [A; Ab];   bineq = [bineq; repmat(ld.xBand, 2*nB, 1)];
    end
end
% 상수 줄 제외 : 자유 변수가 없는 직선 부등식 줄 (고정 변수끼리의 줄)
isFix   = lb >= ub;
hasFree = full(any(A(:, ~isFix), 2));
if any(A(~hasFree, isFix)*lb(isFix) > bineq(~hasFree) + 1e-9)
    error([nm ':fixedRows'], '고정 변수만 든 직선 부등식 줄이 위반 상태.');
end
A = A(hasFree, :);   bineq = bineq(hasFree);
hasFreeEq = full(any(Aeq(:, ~isFix), 2));               % 직선 등식도 같은 처리 (직각 경로의 고정 제어점 줄)
if any(abs(Aeq(~hasFreeEq, isFix)*lb(isFix) - beq(~hasFreeEq)) > 1e-9)
    error([nm ':fixedRowsEq'], '고정 변수만 든 직선 등식 줄이 위반 상태.');
end
Aeq = Aeq(hasFreeEq, :);   beq = beq(hasFreeEq);

%% ---- Scales -----------------------------------------------------------
one = [Vref; Vref; 1; p.ctrl.maxPitch; ...
       1; 1/prob.Tplan; ...                     % s, s_d
       pi/2; p.rotor.nMax; p.rotor.nMax; prob.elevMax; ...
       p.rotor.nMax; p.rotor.nMax; pi/2; prob.elevMax; ...
       1/prob.Tplan^2];                         % a_s
oneCp = [max(Vref*prob.Tplan, 10); max(abs(prob.dH), 10)];   % 제어점 [xe h]

%% ---- Problem ----------------------------------------------------------
solHead.Ttrans      = prob.T;
solHead.Tsettle     = prob.Tsettle;
solHead.Tplan       = prob.Tplan;
solHead.commandMode = prob.commandMode;
solHead.commandTs   = p.ctrl.Ts;
if fwd
    solHead.Ttakeoff = prob.Ttakeoff;
else
    solHead.Tlanding = prob.Tlanding;
end
solHead.iGate       = iGate;           % 천이 = 마지막 수직 노드, 역천이 = 천이 마지막 노드
solHead.knots       = knots;
solHead.splineP     = spP;
solHead.kappa       = kappa;
solHead.tiltTabV     = tiltTab.V;       % 틸트 표 속력 격자 [m/s]
solHead.tiltTabKind  = tiltTab.kind;    % 틸트 표 보간 (TILTSCHEDULE), 해 파일을 읽는 쪽이 씀
solHead.tiltTabSpeed = tiltTab.speed;   % 틸트 표 입력 속력 (TILTSCHEDULESPEED)

climb = [];
if fwd
    cst = pointConstG(p, prob.Vend, [], true, 'fwd');
    % 수직 이륙 상승률 상한 (이륙 수직 구간만) : 노드 1 ~ iGate 와 그 사이 가운데 점에서
    %   (u sin th - w cos th - climbMax) / Vend <= 0  (PATHROWSG 'climb')
    if ~(isscalar(prob.climbMax) && prob.climbMax > 0)
        error([nm ':climbMax'], 'climbMax 는 양수 (Inf = 끔).');
    end
    % 관문 통과 : 관문 노드 상승 속력 >= takeoff.vGate (멈추지 않고 통과)
    vGateMin = [];
    if isfield(prob.takeoff, 'vGate') && ~isempty(prob.takeoff.vGate) && prob.takeoff.vGate > 0
        vGateMin = prob.takeoff.vGate;
    end
    if isfinite(prob.climbMax) || ~isempty(vGateMin)
        climb = struct('nodes', (1:iGate).', 'mids', (1:iGate-1).', ...
                       'vMax', prob.climbMax, 'scale', prob.Vend, ...
                       'gateNode', iGate, 'vGateMin', vGateMin);
        if ~isfinite(prob.climbMax), climb.nodes = zeros(0, 1);   climb.mids = zeros(0, 1); end
    end
else
    cst = pointConstG(p, prob.Vcruise, prob.sinkProfile, false, 'back');
    if ~isempty(prob.alphaRate)                    % 받음각 변화율 (POINTCONSTRAINT)
        cst.aRateOn  = true;
        cst.aRateMax = deg2rad(prob.alphaRate.max);   % struct('max', 상한 [deg/s], 'Vg', 저속 완화 속력 [m/s])
        cst.aRateVg  = prob.alphaRate.Vg;
        cst.nExtra   = cst.nExtra + 2;
    end
    if ~isempty(prob.riseMax)                      % 상승률 상한 [m/s] (점마다, POINTCONSTRAINT)
        cst.riseMax = prob.riseMax;
        cst.nExtra  = cst.nExtra + 1;
    end
end
if isfield(prob, 'speedRate') && ~isempty(prob.speedRate)   % 속력 변화율 상한 (POINTCONSTRAINT) : 천이 aMax > 0 = 가속 상한, 역천이 aMax < 0 = 최소 감속
    sr = prob.speedRate;
    assert(sr.Vhi > sr.Vlo && sr.Vlo >= 0);
    assert(isfinite(sr.aMax) && sr.aScale > 0);
    if isfield(sr, 'Voff') && ~isempty(sr.Voff), assert(sr.Voff > sr.Vtop && sr.Vtop >= sr.Vhi); end
    if isfield(sr, 'aMin') && ~isempty(sr.aMin)  % 최대 감속 줄 하나 더
        assert(sr.aMin < sr.aMax);
        cst.nExtra = cst.nExtra + 1;
    end
    if isfield(sr, 'aHi') && ~isempty(sr.aHi)    % 고속 최대 감속 줄 하나 더
        assert(sr.aHi < 0 && sr.VfullHi > sr.VonHi);
        cst.nExtra = cst.nExtra + 1;
    end
    cst.speedRate = sr;
    cst.nExtra = cst.nExtra + 1;
end
cst.knots   = knots;
cst.splineP = spP;

% 에너지 (ENERGYCOSTG) : 순항 트림 동력, 비교 거리 = 수평거리 상한, 끝 위치 = 마지막 제어점
[PFc, PRc] = rotorPowerG(xc(1), xc(2), xc(3), zc(1), zc(2), zc(3), p);
en = struct('Pcruise', PFc + PRc, 'Xref', prob.xMax, 'Vcruise', Vref, ...
            'iXend', L.cp.xe(end), 'eps', 1);

% 출발값을 범위 끝에서 살짝 띄움 (prob.startOffBound) : FMINCON interior-point 는 범위 끝에서
%   크기 조정 단위 약 1e-4 안쪽인 출발 성분을 범위의 약 45 % 안쪽으로 옮김 -> 크기 조정 단위
%   2e-4 만큼만 띄워 둠 (크기 = FMINCON_SOLVER 와 같은 구성). 범위 폭이 8e-4 보다 좁은 칸은 범위 안으로만 자름
if prob.startOffBound
    scV = [repmat(one, N, 1); repmat(one(1:L.nx), L.nMid, 1); repmat(oneCp(1), nCp, 1); repmat(oneCp(2), nCp, 1)];
    if L.nPos > 0, scV = [scV; repmat(oneCp(1), L.nPos, 1); repmat(oneCp(2), L.nPos, 1)]; end
    scV = [scV; 0.1*ones(nL, 1)];
    if L.T > 0, scV = [scV; prob.T]; end
    if L.tubeW > 0, scV = [scV; prob.curveTube]; end
    scV = [scV; (pi/2)*ones(L.nTab, 1)];
    free = lb < ub;   free(L.marginCols) = false;   % 여유 칸은 FMINCON_SOLVER 가 정함
    V0(free) = min(max(V0(free), lb(free)), ub(free));
    mOff = 2e-4;   wide = free & (ub - lb) ./ scV > 4*mOff;
    lo = wide & isfinite(lb) & (V0 - lb) ./ scV < mOff;   V0(lo) = lb(lo) + mOff*scV(lo);
    hi = wide & isfinite(ub) & (ub - V0) ./ scV < mOff;   V0(hi) = ub(hi) - mOff*scV(hi);
    info.startOffBound = [nnz(lo), nnz(hi)];
end

if fwd, vertNodes = iVert(:); else, vertNodes = (iGate:N).'; end
P = struct('p', p, 'prob', prob, 'L', L, 'tk', tk, 'dtk', dtk, 'dtk0', dtk0, 'dtkT', dtkT, 'en', en, ...
           'V0', V0, 'lb', lb, 'ub', ub, 'A', A, 'b', bineq, 'one', one, 'oneCp', oneCp, ...
           'Aeq', Aeq, 'beq', beq, ...
           'lbJac', lbNode, 'ubJac', ubNode, ...
           'cst', cst, 'climb', climb, 'vertNodes', vertNodes, ...
           'tiltTab', [], ...
           'terminalRows', parts.terminalRows, ...
           'lm', struct('items', {lmItems}, 'w', lmW, 'lo', lmLo, 'hi', lmHi), ...
           'info', info, 'solHead', solHead, 'replay', parts.replay);
P.bandRate = bandRate;
% 대기속력 모양 (2026-11-26) : 노드 범위 천이 = 관문 ~ 끝, 역천이 = 처음 ~ 관문
%   벌점 (SPEEDSHAPECOSTG) 은 P.speedRange, 딱딱한 줄 (SPEEDSHAPECONSTRAINT) 은 P.speedShape
if fwd, kR = (iGate:N).'; else, kR = (1:iGate).'; end
P.speedRange = kR;
P.speedShape = [];
jOn = ~isempty(prob.speedJerkMax) && prob.speedJerkMax > 0;
if (~isempty(prob.speedMono) && prob.speedMono) || jOn
    P.speedShape = struct('nodes', kR, 'sg', 2*double(fwd) - 1, 'mono', ~isempty(prob.speedMono) && prob.speedMono, ...
                          'tol', prob.speedMonoTol, 'jMax', prob.speedJerkMax);
end
iTc  = (0:N-1).'*nv + nx + nz + 3;             % 틸트 = 표(속력) (TILTSCHEDULECONSTRAINT) : 틸트 명령이 자유인 노드
fixT = lb(iTc) >= ub(iTc);
kLow = zeros(0, 1);                              % 0 고정 노드의 속력 상한 : 표 첫 속력 > 0 일 때만
if tiltTab.V(1) > 0, kLow = find(fixT & ub(iTc) <= 0 & (1:N).' > 1); end
P.tiltTab = struct('V', tiltTab.V, 'kind', tiltTab.kind, 'speed', tiltTab.speed, 'nodes', find(~fixT), ...
                   'lowNodes', kLow, ...
                   'Vs', tiltTab.Vs, 'lo', tiltTab.lo, 'hi', tiltTab.hi, 'mode', prob.tiltTabMode);
% 'free' 용 코리도어 봉투 (TILTFREECONSTRAINT) : 위 경계 + 기울기 상한, 아래 경계 - 기울기 상한
%   Uf(v) = min_{v' <= v} [hi(v') + S (v - v')],  Lf(v) = max_{v' >= v} [lo(v') - S (v' - v)]
%   천이 : 표 끝 줄 (endRow, V90 = 1.2 x 실속 부터 90 deg) 을 아래 경계에 넣음 -> Lf 가 V90 앞에서 기울기 상한으로 90 deg 까지 올라감
Sv = prob.tiltTabSlopeMax;   if ~isfinite(Sv), Sv = 1e3; end
vs = tiltTab.Vs(:);   nVs = numel(vs);   Uf = zeros(nVs, 1);   Lf = Uf;
loF = tiltTab.lo(:);
if fwd, iE = vs >= tiltTab.endRow.V - 1e-9;   loF(iE) = max(loF(iE), tiltTab.endRow.tilt); end
for i = 1:nVs
    Uf(i) = min(tiltTab.hi(1:i) + Sv*(vs(i) - vs(1:i)));
    Lf(i) = max(loF(i:end) - Sv*(vs(i:end) - vs(i)));
end
P.tiltTab.Uf = Uf;   P.tiltTab.Lf = Lf;
if all(x0(1:2) == 0)                             % 출발 노드 (정지 · s_d = 0 고정) 의 곡선 따라가기 2 줄 = 상수 0
    P.curveSkip = [1 2];
end
P.curv = [];                                     % 곡률 반경 하한 (CURVATURERowsG) : 수직 구간 뺀 곡선의 표본점
if ~isempty(prob.curveRmin)
    if ~(isscalar(prob.curveRmin) && isfinite(prob.curveRmin) && prob.curveRmin > 0)
        error([nm ':curveRmin'], 'curveRmin 은 양의 유한한 값 [m] (끄려면 []).');
    end
    if fwd, sC = linspace(kappa, 1, 1001).'; else, sC = linspace(0, kappa, 1001).'; end
    P.curv = struct('s', sC, 'B1', bspline_path(knots, spP, sC, 1), 'B2', bspline_path(knots, spP, sC, 2), ...
                    'Rmin', prob.curveRmin);
end

% 첫 목적함수 정규화 기준값 : 'start' = 이 문제의 출발값 (같은 격자) 에서 S · K · Qq · Qqd 계산
if ~isempty(prob.objRef)
    if ischar(prob.objRef) || isstring(prob.objRef)
        if ~strcmpi(prob.objRef, 'start')
            error([nm ':objRef'], 'objRef 는 [] · ''start'' · 구조체 (S0 K0 Qq0 Qqd0) 중 하나.');
        end
        Pu = P;   Pu.prob.objRef = struct('S0', 1, 'K0', 1, 'Qq0', 1, 'Qqd0', 1, 'E0', 1, 'T0', 1, 'G0', 1, 'Z0', 1, 'TJ0', 1);
        [~, ~, pt] = planObjectiveG(V0, Pu);
        ref = struct('S0', pt.S, 'K0', pt.K, 'Qq0', pt.Qq, 'Qqd0', pt.Qqd, 'E0', pt.E, 'T0', pt.T);
        if prob.wGeo > 0, ref.G0 = pt.C; end           % 경로 곡률^2 기준값 (2026-11-24)
        if prob.wVz > 0, ref.Z0 = pt.Z; end            % 상하 가속도^2 기준값
        if prob.wTiltJerk > 0, ref.TJ0 = pt.TJ; end    % 틸트 명령 저크^2 기준값
        if prob.wSpdAcc > 0, ref.SA0 = pt.SA; end      % 대기속력 가속^2 기준값 (2026-11-26)
        if prob.wSpdJerk > 0, ref.SJ0 = pt.SJ; end     % 대기속력 저크^2 기준값
    else
        ref = prob.objRef;
    end
    % 저장된 기준값에 E0 · T0 · G0 가 없거나 0 이면 이 문제의 출발값으로 채움. S0 K0 Qq0 Qqd0 는 저장된 값 그대로
    if (prob.wE > 0 && ~(isfield(ref, 'E0') && ref.E0 > 0)) || (prob.wT > 0 && ~(isfield(ref, 'T0') && ref.T0 > 0)) ...
            || (prob.wGeo > 0 && ~(isfield(ref, 'G0') && ~isempty(ref.G0) && ref.G0 > 0)) ...
            || (prob.wVz > 0 && ~(isfield(ref, 'Z0') && ~isempty(ref.Z0) && ref.Z0 > 0)) ...
            || (prob.wTiltJerk > 0 && ~(isfield(ref, 'TJ0') && ~isempty(ref.TJ0) && ref.TJ0 > 0)) ...
            || (prob.wSpdAcc > 0 && ~(isfield(ref, 'SA0') && ~isempty(ref.SA0) && ref.SA0 > 0)) ...
            || (prob.wSpdJerk > 0 && ~(isfield(ref, 'SJ0') && ~isempty(ref.SJ0) && ref.SJ0 > 0))
        Pu = P;  Pu.prob.objRef = struct('S0', 1, 'K0', 1, 'Qq0', 1, 'Qqd0', 1, 'E0', 1, 'T0', 1, 'G0', 1, 'Z0', 1, 'TJ0', 1);
        [~, ~, pt] = planObjectiveG(V0, Pu);
        if prob.wE > 0 && ~(isfield(ref, 'E0') && ref.E0 > 0), ref.E0 = pt.E; end
        if prob.wT > 0 && ~(isfield(ref, 'T0') && ref.T0 > 0), ref.T0 = pt.T; end
        if prob.wGeo > 0 && ~(isfield(ref, 'G0') && ~isempty(ref.G0) && ref.G0 > 0), ref.G0 = pt.C; end
        if prob.wVz > 0 && ~(isfield(ref, 'Z0') && ~isempty(ref.Z0) && ref.Z0 > 0), ref.Z0 = pt.Z; end
        if prob.wTiltJerk > 0 && ~(isfield(ref, 'TJ0') && ~isempty(ref.TJ0) && ref.TJ0 > 0), ref.TJ0 = pt.TJ; end
        if prob.wSpdAcc > 0 && ~(isfield(ref, 'SA0') && ~isempty(ref.SA0) && ref.SA0 > 0), ref.SA0 = pt.SA; end
        if prob.wSpdJerk > 0 && ~(isfield(ref, 'SJ0') && ~isempty(ref.SJ0) && ref.SJ0 > 0), ref.SJ0 = pt.SJ; end
    end
    f = {'S0', 'K0', 'Qq0', 'Qqd0'};
    if prob.wE > 0, f{end+1} = 'E0'; end
    if prob.wT > 0, f{end+1} = 'T0'; end
    if prob.wGeo > 0, f{end+1} = 'G0'; end
    if prob.wVz > 0, f{end+1} = 'Z0'; end
    if prob.wTiltJerk > 0, f{end+1} = 'TJ0'; end
    if prob.wSpdAcc > 0, f{end+1} = 'SA0'; end
    if prob.wSpdJerk > 0, f{end+1} = 'SJ0'; end
    for k = 1:numel(f)
        if ~isfield(ref, f{k}) || ~(isscalar(ref.(f{k})) && isfinite(ref.(f{k})) && ref.(f{k}) > 0)
            error([nm ':objRef'], 'objRef.%s 는 0 보다 큰 유한한 값이어야 함.', f{k});
        end
    end
    P.prob.objRef = ref;
    P.info.objRef = ref;
end
end

%% ========================================================================
function prob = defaults(prob, p, fwd)
%DEFAULTS  prob 의 빈 칸. 임무 수치 · 판정 허용치 = DESIGNSPECG, 끝 띠 = 판정 허용치의 절반
ds = designSpecG();
d = struct('N', 51, ...
           'elevMax', ds.plan.elevMax, 'elevRate', ds.plan.elevRate, ...
           'tiltRate', ds.plan.tiltRate, 'nMax', ds.plan.nMax, 'hMax', ds.plan.hMax, ...
           'Vmax', ds.Vmax, ...
           'rotorRateAcc', ds.plan.rotorRateAcc, 'rotorRateDec', ds.plan.rotorRateDec, ...
           'rotorRateMode', 'zoh', 'settle', ds.settle, 'checkGrad', false, ...
           'wReg', 1e-3, ...
           'limitMargin', {{}}, 'limitMarginW', [], ...
           'hessApprox', 'bfgs', 'subAlg', 'factorization', ...
           'feasMode', false, ...              % fmincon EnableFeasibilityMode (FMINCON_SOLVER), 막힐 때 subAlg 'cg' 와 같이
           'warmStart', [], 'mesh', [], 'conGrad', true, 'barrier', [], ...
           'maxIter', 400, 'verbose', 'iter', 'useParallel', false, ...
           'replay', true, 'term', [], 'logFile', '', ...
           'guess', 'trim', 'buildOnly', false, 'commandMode', 'continuous', ...
           'wQ', 0, 'qRef', deg2rad(10), 'warmStartMode', 'pchip', 'stallStop', 0, ...
           'wQd', 0, 'qdRef', deg2rad(10), 'wGeo', 0, 'Vfade', 1, ...
           'vGateMax', [], ...                 % 관문 속력 상한 [m/s], [] = 끔
           'objRef', [], 'wM', 0.1, ...        % 첫 목적함수 : [] = 옛 목적, 'start' = 출발값 기준
           'wBand', 1, 'bandStart', 0.9, 'bandStartRotor', [], ...   % 한계 띠 벌점 (objRef 모드만), 로터 시작 [] = bandStart
           'bandRotorRate', true, 'bandJ', true, ...   % 띠 벌점에 로터 변화율 · 앞 로터 전진비 J (LIMITBANDG)
           'bandElev', true, ...               % 띠 벌점에 엘리베이터 각 (LIMITBANDG)
           'bandCorridor', false, ...          % 띠 벌점에 코리도어 사용률 (LIMITBANDG), 기본 끔
           'wDev', 0, ...                      % 위치 - 곡선 거리 제곱 평균 / 통로^2 무게 (TUBEDEVCOSTG, objRef 모드), 0 = 끔
           'wVz', 0, ...                       % 상하 가속도^2 무게 (VERTACCCOSTG, 출발 해 기준 Z0 로 나눔), 0 = 끔
           'wTiltJerk', 0, ...                 % 틸트 명령 저크^2 무게 (TILTJERKCOSTG, 출발 해 기준 TJ0 로 나눔), 0 = 끔
           'wSlopeBand', 0, ...                % 틸트/속력 기울기 근접 벌점 무게 (TILTSLOPEBANDG, 상한의 bandStart 넘는 만큼 [deg^2]), 0 = 끔
           'speedMono', false, 'speedMonoTol', 0, ...   % 대기속력 단조 (SPEEDSHAPECONSTRAINT) : 천이 관문 뒤 안 줄어듦 · 역천이 관문 앞 안 늘어남, false = 끔
           'speedJerkMax', [], ...             % 대기속력 저크 상한 [m/s^3] (SPEEDSHAPECONSTRAINT, 천이 관문 ~ 끝 · 역천이 처음 ~ 관문), [] = 끔
           'wSpdAcc', 0, 'wSpdJerk', 0, ...    % 대기속력 가속^2 · 저크^2 벌점 무게 (SPEEDSHAPECOSTG, 출발 해 기준 SA0 · SJ0 로 나눔), 0 = 끔
           'wDecel', 0, ...                    % 대기속력 감속^2 벌점 무게 (SPEEDSHAPECOSTG, 천이 관문 뒤 감속 · 역천이 관문 앞 재가속, 절대값), 0 = 끔
           'curveFollowMid', false, ...        % 곡선 따라가기 가운데 점에도 (false = 노드만, 과구속 방지)
           'curveBand', 0, 'curveBandVert', 0, ...   % 곡선 따라가기 띠 [m/s] (시험 옵션, 0 = 등식)
           'curveTube', 0, ...                 % 위치 통로 [m], 0 = 끔 (POSITIONTUBEG)
           'curveRmin', [], ...                % 곡선 곡률 반경 하한 [m], [] = 끔 (CURVATURERowsG)
           'tiltTabMode', 'free', ...          % 'free' = 표 없이 노드마다 틸트 자유 (TILTFREECONSTRAINT, 천이 · 역천이 기본) / 'table' = 틸트 = 표(속력) 줄
           'tiltZeroTime', [], ...             % 'free' : 이 시각 [s] 부터 틸트 명령 0 고정, [] = 고정 없음
           'tiltTabBand', 0, ...               % 표 띠 [rad], 0 = 등식
           'tiltTabMid', true, ...             % 틸트 = 표 줄을 구간 가운데 점에도 (TILTSCHEDULECONSTRAINT)
           'tiltTabMidTol', deg2rad(0.05), ... % 가운데 점 허용 [rad] = 실행 오차 틸트 허용 (PLANEXECUTIONERRORG)
           'tiltTabFreeStart', false, ...      % 표 첫 값 자유 (true) · 0 고정 (false)
           'pitchMinTrans', 0, ...             % 천이 구간 피치 하한 [rad], -Inf = 끔
           'pitchMaxTrans', [], ...            % 천이 구간 피치 상한 [rad] (기체 상한보다 낮출 때), [] = 기체 상한
           'uMonoV', 17, ...                   % 천이 : 관문 ~ 이 수평 속력 [m/s] 까지 앞방향 대기속도 단조 (배포 틸트 표), [] = 끔
           'startOffBound', true, ...
           'tubeVar', false, 'wTube', 1, 'tubeMin', 0.01, ...
           'curveSeg', [1 1 1], ...            % 곡선 구간마다 조각 수 (기본 = 제어점 10)
           'Tfree', false, 'Tbounds', ds.plan.Tbounds, ...   % 자유 T, 천이 구간만
           'wE', 0, 'wT', 0, 'wSmooth', [], ...   % 에너지 + 시간 (objRef 모드), wSmooth [] = 1/3
           'pathShape', '');                   % 'rightAngle' = 곡선 직선 2 개, 모서리 = 순항 고도에서 정지
if fwd
    d.T          = ds.T;
    d.dH         = ds.dH;
    d.Vend       = ds.Vcruise;
    d.takeoff    = ds.takeoff;
    d.xMax       = ds.xMax;
    d.climbMax   = ds.plan.climbMax;          % 수직 이륙 상승률 상한 [m/s], Inf = 끔
    d.takeoffBox = false;
    d.speedRate  = [];                        % 가속 상한 struct('aMax', m/s^2, 'aScale', 1, 'speed', 'horizontal', 'Vlo', 'Vhi'), [] = 끔
    d.tiltTabSlopeMax = ds.plan.corridor.tabSlopeMax;       % 천이 표 기울기 상한 [rad per m/s], Inf = 끔 (TABLEROWS, designSpecG)
else
    sink = ds.back.sink;   sink.factor = ds.plan.sinkFactor;   % 착륙 하강률 : 항상 켜짐
    d.T          = ds.back.T;
    d.dH         = ds.back.dH;
    d.Vcruise    = ds.Vcruise;
    d.hMin       = ds.takeoff.hGate;
    d.hCruise    = ds.dH;
    d.guessShape = [];
    d.landing    = ds.back.landing;
    d.xMax       = ds.back.xMax;              % 역천이 전용
    d.alphaRate  = [];                        % 받음각 변화율 struct('max', deg/s, 'Vg', m/s), [] = 끔
    d.speedRate  = ds.back.speedRate;         % 최소 감속 (designSpecG), [] = 끔
    d.riseMax    = ds.back.riseMax;           % 상승률 상한 [m/s] (designSpecG), [] = 끔
    d.sinkProfile = sink;
    d.touchdown  = [];
    d.landingBox = false;                     % 착륙 위치 상자 (위치 통로일 때만)
    d.tiltTabSlopeMax = ds.plan.corridor.tabSlopeMaxBack;   % 역천이 표 기울기 상한 [rad per m/s] (designSpecG)
end
f = fieldnames(d);
for k = 1:numel(f)
    if ~isfield(prob, f{k}) || isempty(prob.(f{k})), prob.(f{k}) = d.(f{k}); end
end
% false 는 그 구간을 끔 (빈 칸은 기본값)
if islogical(prob.settle) && ~prob.settle, prob.settle = []; end
if fwd
    if islogical(prob.takeoff) && ~prob.takeoff, prob.takeoff = []; end
else
    if ~isempty(prob.touchdown), prob.settle = []; end   % 접지 = 지면에서 끝, 호버 정착 없음
    if islogical(prob.landing) && ~prob.landing, prob.landing = []; end
    if isfield(prob, 'Vend')
        error('back_transition_problem:Vend', ...
              'prob.Vend is the forward file''s name; use prob.Vcruise (start speed).');
    end
end
% 끝 띠 = 판정 허용치의 절반 (나머지 절반은 실행기 몫)
jg = ds.judge;   st = settleTolG();
if elevLockedG(p)
    restE = Inf;
else
    restE = deg2rad(st.elev/2) / pickField(p.act, 'elevTau', p.lag.tau);
end
dt = struct('V',      jg.tolV/2, ...                          % m/s      [0.15]
            'hdot',   jg.tolHdot/2, ...                       % m/s      [0.15]
            'h',      jg.tolH/2, ...                          % m        [1.0]
            'q',      deg2rad(jg.tolQ/2), ...                 % rad/s    [1 deg/s]
            'tilt',   deg2rad(jg.tolTilt/2), ...              % rad      [0.5 deg]
            'acc',    jg.tolAccel/2, ...                      % m/s^2    [0.1]
            'qdot',   deg2rad(jg.tolQdot/2), ...              % rad/s^2  [2.5 deg/s^2]
            'rest_n', (st.rotor/2) / p.lag.tau, ...           % rev/s^2  [5 = 0.5 rev/s to go]
            'rest_e', restE, ...                              % rad/s^2  [2 deg/s^2 = 0.2 deg to go]
            'nRear',  (jg.nRearEnd/2) / 60);                  % rev/s    [50 RPM, 뒤 로터 정지 (천이 끝)]
if isempty(prob.term), prob.term = dt; else
    g = fieldnames(dt);
    for k = 1:numel(g)
        if ~isfield(prob.term, g{k}) || isempty(prob.term.(g{k}))
            prob.term.(g{k}) = dt.(g{k});
        end
    end
end
end

function v = pickField(s, f, d)
if isfield(s, f) && ~isempty(s.(f)), v = s.(f); else, v = d; end
end

%% ------------------------------------------------------------------------
function T = tableSetup(prob, Vref, nm, fwd)
%TABLESETUP  속력 - 틸트 표 : 속력 격자, 끝 고정 칸 수, 코리도어 경계 (TILTCORRIDOR 저장 파일), 출발 표.
%   보간 = 3 차 B-스플라인 (표 값 = 제어점), 입력 = 수평 속력
%   격자 = V0 ~ Vref (순항 속력), dV 간격 (designSpecG s.plan.corridor).  코리도어는 촘촘한 속력 T.Vs 에서 검사
%   끝 90 deg 고정 = 끝 값 1 칸 + 줄 하나 T.endRow : 표(endRow.V) >= 90 deg - term.tilt (TABLEROWS).
%     endRow.V = 천이 min(V90, Vref - term.V) (V90 = 1.2 x 실속, designSpecG), 역천이 Vref - term.V
%     제어점은 왼쪽 4 구간까지 곡선을 끌어서, 끝 4 개를 고정하면 약 16.4 m/s 부터 곡선이 90 deg 쪽으로 끌려 올라감
%   출발 표 (천이) = STARTTABLEFWD : 코리도어 가운데, endRow.V 부터 90 deg
%   출발 표 (역천이) = STARTTABLEBACK : 날개로 먼저 감속 (고정익 순서)
cs = designSpecG().plan.corridor;
fn = cs.file;   if ~fwd, fn = cs.fileBack; end     % 역천이 = 감속만 요구하는 코리도어 (TILTCORRIDOR)
f  = fullfile(fileparts(which('designSpecG')), fn);
if ~isfile(f)
    error([nm ':corridor'], '코리도어 파일 없음 : %s (TILTCORRIDOR 로 계산)', f);
end
S  = load(f, 'C');   C = S.C;
if Vref > max(C.V) || cs.V0 < min(C.V)
    error([nm ':corridorRange'], '표 속력 %.2f ~ %.2f m/s 가 코리도어 계산 범위 %.2f ~ %.2f m/s 밖 (TILTCORRIDOR 다시 계산).', ...
          cs.V0, Vref, min(C.V), max(C.V));
end
dV = cs.dV;   if ~fwd && isfield(cs, 'dVBack'), dV = cs.dVBack; end      % 역천이 표 간격 따로
V  = linspace(cs.V0, Vref, max(1, round((Vref - cs.V0) / dV)) + 1).';      % 고른 간격 (dV 에 가장 가깝게), 끝 = Vref
Vs = (V(1) : 0.05 : V(end)).';
if Vs(end) < V(end) - 1e-9, Vs = [Vs; V(end)]; end
lo = interp1(C.V, C.tiltLo, Vs);   hi = interp1(C.V, C.tiltHi, Vs);
kind   = 'bspline';
nEnd   = 1;
endRow = struct('V', Vref - prob.term.V, 'tilt', pi/2 - prob.term.tilt);
if fwd, endRow.V = min(cs.V90, endRow.V); end
T = struct('V', V, 'Vs', Vs, 'lo', lo, 'hi', hi, 'c0', [], 'aPre', C.aPre, 'dp', C.dp, ...
           'kind', kind, 'nEnd', nEnd, 'endRow', endRow, 'speed', 'horizontal', ...
           'freeStart', logical(prob.tiltTabFreeStart), 'slopeMax', prob.tiltTabSlopeMax);
% 0 만 되는 표 칸 (T.zeroFix) : 위 경계 0 인 확인 속력 (역천이 4 m/s 이하 틸트 0) 의 줄 "표 <= 0" 에 걸린 칸.
%   표 칸 하한이 0 이고 그 줄의 무게가 모두 0 이상이면 걸린 칸은 0 말고는 못 가짐 -> 처음부터 lb = ub = 0 (TABLEFIXED).
%   줄 두 개 (<= 0, >= 0) 로만 두면 내부점법이 설 안쪽이 없고, 출발값을 범위 끝에서 띄우는 처리가 이미 맞춘 줄을 깸
[~, ~, Wt] = TiltSchedule(Vs, V, zeros(numel(V), 1), kind);
r0 = hi <= 1e-12 & full(all(Wt >= 0, 2));
T.zeroFix = full(any(Wt(r0, :) > 0, 1)).';
if any(T.zeroFix), T.zeroFix(1:find(T.zeroFix, 1, 'last')) = true; end   % 단조 줄 (TABLEROWS) : 그 앞 칸도 0 만 됨
% 90 deg 만 되는 표 칸 (T.fullFix) : 위와 같은 것의 반대쪽. 아래 경계 90 인 확인 속력의 줄 "표 >= 90",
%   끝 줄 (endRow) 이 90 이면 그 줄.  표 칸 상한이 90 이고 무게가 모두 0 이상 · 합 1 (B-스플라인) 이면 걸린 칸은 90 만 됨
r9 = lo >= pi/2 - 1e-12 & full(all(Wt >= 0, 2)) & full(abs(sum(Wt, 2) - 1) < 1e-9);
f9 = full(any(Wt(r9, :) > 0, 1)).';
if endRow.tilt >= pi/2 - 1e-12
    [~, ~, We] = TiltSchedule(endRow.V, V, zeros(numel(V), 1), kind);
    if all(We(:) >= 0) && abs(sum(We(:)) - 1) < 1e-9, f9 = f9 | full(We(:) > 0); end
end
if any(f9), f9(find(f9, 1):end) = true; end                              % 단조 줄 : 그 뒤 칸도 90 만 됨
if any(f9 & T.zeroFix)
    error([nm ':tableZeroFull'], '0 과 90 deg 를 함께 요구받는 표 칸 : %s', mat2str(find(f9 & T.zeroFix).'));
end
T.fullFix = f9;
if fwd
    T.c0 = startTableFwd(T, nm);
else
    T.c0 = startTableBack(T, nm);
end
end

function c = startTableFwd(T, nm)
%STARTTABLEFWD  천이 출발 표 : 목표 = 코리도어 가운데 (아래 + 위) / 2, endRow.V 부터 90 deg, 속력 따라 안 줄어듦.
%   TABLEROWS 와 같은 줄 (단조 · 코리도어 · 끝 줄) 안에서 최소제곱 (LSQLIN)
n   = numel(T.V);
y   = 0.5*(T.lo + T.hi);   y(T.Vs >= T.endRow.V) = pi/2;
y   = cummax(y);
[~, ~, B] = TiltSchedule(T.Vs, T.V, zeros(n, 1), T.kind);
Lc  = struct('nTab', n, 'tab', (1:n).', 'nTot', n);
[Ain, bin] = tableRows(Lc, T);
[fx, cFx] = tableFixed(T);
lbc = zeros(n, 1);   ubc = (pi/2)*ones(n, 1);
lbc(fx) = cFx;   ubc(fx) = cFx;
[c, ~, ~, flag] = lsqlin(full(B), y, full(Ain), bin, [], [], lbc, ubc, [], optimoptions('lsqlin', 'Display', 'off'));
if flag <= 0
    error([nm ':startTableFwd'], '천이 출발 표 (LSQLIN) 실패, exitflag %d.', flag);
end
c = min(max(cummax(c), 0), pi/2);   c(fx) = cFx;
end

function c = startTableBack(T, nm)
%STARTTABLEBACK  역천이 출발 표 : 고정익 순서 (날개로 먼저 감속, 그 다음 틸트).
%   목표 = 코리도어 위 경계가 90 deg 인 속력 이상은 90 deg, 그 아래는 위 경계의 0.9 배 (속력이 내려가면
%   틸트도 내려가게 단조로 깎음). TABLEROWS 와 같은 줄 (단조 · 코리도어 · 끝 줄) 안에서 최소제곱 (LSQLIN)
n   = numel(T.V);
y   = 0.9*T.hi;   y(T.hi >= pi/2 - 1e-9) = pi/2;
y   = flipud(cummin(flipud(y)));
[~, ~, B] = TiltSchedule(T.Vs, T.V, zeros(n, 1), T.kind);
Lc  = struct('nTab', n, 'tab', (1:n).', 'nTot', n);
[Ain, bin] = tableRows(Lc, T);
[fx, cFx] = tableFixed(T);
lbc = zeros(n, 1);   ubc = (pi/2)*ones(n, 1);
lbc(fx) = cFx;   ubc(fx) = cFx;
[c, ~, ~, flag] = lsqlin(full(B), y, full(Ain), bin, [], [], lbc, ubc, [], optimoptions('lsqlin', 'Display', 'off'));
if flag <= 0
    error([nm ':startTableBack'], '역천이 출발 표 (LSQLIN) 실패, exitflag %d.', flag);
end
c = min(max(cummax(c), 0), pi/2);   c(fx) = cFx;
end

function cT = warmTable(W, T, Va, tc, nm)
%WARMTABLE  출발 해의 틸트 표를 이 문제의 표 (격자 · 보간) 로 옮김. 출발 해에 표가 없으면 T.c0.
%   Va, tc : 출발값 노드의 표 입력 속력 (T.speed) [m/s] · 틸트 명령 [rad]
%   보간 · 격자 · 입력 속력이 같으면 그대로.  다르면 조건 붙은 최소제곱 (LSQLIN) :
%     min |표(Va) - tc|^2 + 0.01 |표(Vs) - 옛 표(Vs)|^2
%     조건 = TABLEROWS 와 같은 줄 (늘기만 · 코리도어 · 끝 줄) · 첫 칸 0 (T.freeStart 면 자유) · 끝 nEnd 칸 90 deg
%   보간 정보가 없는 출발 해 = 'linear', 입력 속력 정보가 없으면 = 'airspeed'
cT = T.c0;
if ~(isstruct(W) && isfield(W, 'tiltTabC') && ~isempty(W.tiltTabC)), return, end
kW = 'linear';
if isfield(W, 'tiltTabKind') && ~isempty(W.tiltTabKind), kW = W.tiltTabKind; end
sW = 'airspeed';
if isfield(W, 'tiltTabSpeed') && ~isempty(W.tiltTabSpeed), sW = W.tiltTabSpeed; end
n   = numel(T.V);
[fx, cFx] = tableFixed(T);
if strcmpi(kW, T.kind) && strcmpi(sW, T.speed) && numel(W.tiltTabV) == n && max(abs(W.tiltTabV(:) - T.V)) < 1e-9
    cT = W.tiltTabC(:);
    cT = min(max(cummax(cT), 0), pi/2);   cT(fx) = cFx;
    return
end
[~, ~, An] = TiltSchedule(Va(:), T.V, zeros(n, 1), T.kind);
[~, ~, As] = TiltSchedule(T.Vs,  T.V, zeros(n, 1), T.kind);
y   = TiltSchedule(T.Vs, W.tiltTabV, W.tiltTabC, kW);
wS  = 0.1;
C   = full([An; wS*As]);   d = [tc(:); wS*y(:)];
Lc  = struct('nTab', n, 'tab', (1:n).', 'nTot', n);          % 표 칸만 있는 배치 -> TABLEROWS 줄 그대로
[Ain, bin] = tableRows(Lc, T);   Ain = full(Ain);
lbc = zeros(n, 1);   ubc = (pi/2)*ones(n, 1);
lbc(fx) = cFx;   ubc(fx) = cFx;
opt = optimoptions('lsqlin', 'Display', 'off');
[cT, ~, ~, flag] = lsqlin(C, d, Ain, bin, [], [], lbc, ubc, [], opt);
if flag <= 0
    error([nm ':warmTable'], '틸트 표 옮기기 (LSQLIN) 실패, exitflag %d.', flag);
end
cT = min(max(cummax(cT), 0), pi/2);   cT(fx) = cFx;
end

function [fx, cFx] = tableFixed(T)
%TABLEFIXED  값이 정해진 표 칸 fx 와 그 값 cFx [rad] : 끝 nEnd 칸 90 deg, 첫 칸 0 (T.freeStart 면 자유),
%   0 만 되는 칸 0 (T.zeroFix), 90 deg 만 되는 칸 90 (T.fullFix) (TABLESETUP).
%   범위 (lb = ub) · 출발 표 · 옮긴 표가 모두 이것을 씀
n   = numel(T.V);
fx  = (n-T.nEnd+1 : n).';   cFx = (pi/2)*ones(T.nEnd, 1);
if ~T.freeStart, fx = [1; fx];   cFx = [0; cFx]; end
if isfield(T, 'zeroFix') && any(T.zeroFix)
    z   = setdiff(find(T.zeroFix), fx);
    fx  = [fx; z];   cFx = [cFx; zeros(numel(z), 1)];
end
if isfield(T, 'fullFix') && any(T.fullFix)
    f   = setdiff(find(T.fullFix), fx);
    fx  = [fx; f];   cFx = [cFx; (pi/2)*ones(numel(f), 1)];
end
end

function [A, b] = tableRows(L, T)
%TABLEROWS  표 직선 줄 A*V <= b : 단조 c(j) <= c(j+1), 코리도어 lo <= 표(Vs) <= hi (TILTSCHEDULE 와 같은 보간),
%   끝 줄 (T.endRow 있을 때) 표(endRow.V) >= endRow.tilt
n = L.nTab;   m = numel(T.Vs);
r = (1:n-1).';
Am = sparse([r; r], [L.tab(1:n-1); L.tab(2:n)], [ones(n-1, 1); -ones(n-1, 1)], n-1, L.nTot);
[~, ~, Wt] = TiltSchedule(T.Vs, T.V, zeros(n, 1), T.kind);
[ir, jc, wv] = find(Wt);
B  = sparse(ir, L.tab(jc(:)), wv, m, L.nTot);
A  = [Am; B; -B];
b  = [zeros(n-1, 1); T.hi; -T.lo];
% 기울기 상한 (T.slopeMax [rad per m/s]) : 표 기울기의 계수 (B-스플라인 미분 = 2 차 B-스플라인) 가 모두 상한 이하면
%   표 전체 기울기가 상한 이하 (볼록 껍질).  bspline : 3 (c(j+1) - c(j)) / (t(j+4) - t(j+1)), linear : 칸 사이 기울기
if isfield(T, 'slopeMax') && ~isempty(T.slopeMax) && isfinite(T.slopeMax)
    if strcmpi(T.kind, 'bspline')
        kn  = bspline_knots([T.V(1) T.V(end)], n - 3, 3);
        den = (kn(5:n+3) - kn(2:n)).' / 3;            % j = 1 .. n-1
    else
        den = diff(T.V(:));
    end
    As = sparse([r; r], [L.tab(1:n-1); L.tab(2:n)], [-1./den; 1./den], n-1, L.nTot);
    A  = [A; As];
    b  = [b; repmat(T.slopeMax, n-1, 1)];
end
if isfield(T, 'endRow') && ~isempty(T.endRow)
    [~, ~, We] = TiltSchedule(T.endRow.V, T.V, zeros(n, 1), T.kind);
    [~, je, ve] = find(We);
    A = [A; sparse(1, L.tab(je(:)), -ve, 1, L.nTot)];
    b = [b; -T.endRow.tilt];
end
end
