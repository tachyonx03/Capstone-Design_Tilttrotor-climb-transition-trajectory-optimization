function [R, fb, pass, report] = replayTrackedG(sol, p, prob, w, judge)
%REPLAYTRACKEDG  계획 명령 + LQR 보정으로 처음부터 끝까지 한 번에 날려 보기 (2026-11-07).
%   Test/analysis_20261008/replayTrackedCap.m 를 G 함수로 옮긴 것. 계산 방식은 같음.
%
%   [R, fb, pass, report] = REPLAYTRACKEDG(sol, p, prob)
%       uCmd = uPlan(t) + K(t) (xPlan(t) - x),      x = [ub wb q theta h]
%   를 RUNSIM3DOFG 로 날리고 CHECKTRAJECTORYG 로 채점. 보정량도 채점함
%   ('계획 추적 보정' : 최대 보정 · 최대 추적 오차 / 가중치 허용치 <= 1).
%
%   옛 코드와 다른 점 (함수 이름 말고)
%     RUNSIM3DOFG 는 틸트 구동기 상태가 2 개 (변화율 제한 명령 deltaRL, 실제 틸트)
%       -> 출발 조건에 deltaRL = 계획 틸트 명령 (PLANEXECUTIONERRORG 와 같음)
%     비행 시간 = sol.t(end) (옛 코드는 prob.Tplan)
%     fb.tDuMax · fb.tExMax : 최대 보정 · 최대 오차가 난 시각 (추가)
%
%   K(t)   노드마다 선형화 (구동기 지연 뺌) 한 LQR, 노드 사이 선형 보간.
%          관문 (sol.Ttakeoff) 까지 틸트는 보정 없음 (계획이 0 으로 고정).
%          합은 구동기 범위 안으로 자름 (틸트 90 deg · 뒤 로터 정지처럼 끝에 붙은 곳은 한쪽만 보정)
%   xPlan  노드 + 중점 pchip
%   w      허용치 (가중치 = 1/허용치²)
%            w.x  [ub wb q theta h]     기본 [0.5 0.5 5deg/s 1deg 0.3]
%            w.u  [nF nR tilt de]       기본 [3 3 3deg 3deg]   (로터 rev/s)
%            w.delay [nF nR tilt de]    구동기 순수 지연 [s], 기본 0 (시험 옵션, 2026-11-07).
%                   명령을 그만큼 늦게 넣음. 보정량은 같은 만큼 늦춘 계획과 비교, 범위 제한 시간은 안 잼
%            w.alphaPhase  'fwd' (기본) | 'back' : RUNSIM3DOFG 받음각 여유 줄 규칙.
%                   역천이는 'back' (후류 부분 포함, 역천이 열린 고리 재생과 같음)
%   judge  [pass, report] = judge(R, p), 기본 CHECKTRAJECTORYG (prob.Vend, prob.dH)
%
%   수평 위치 xe 는 되먹임에 없음 (옛 코드와 같음) -> 수평 어긋남은 그대로 쌓임

if nargin < 4 || isempty(w), w = struct(); end
wx = [0.5 0.5 deg2rad(5) deg2rad(1) 0.3];
wu = [3 3 deg2rad(3) deg2rad(3)];
if isfield(w, 'x'), wx = w.x; end
if isfield(w, 'u'), wu = w.u; end
ph = 'fwd';   if isfield(w, 'alphaPhase') && ~isempty(w.alphaPhase), ph = w.alphaPhase; end
Q  = diag(1 ./ wx.^2);
Ru = diag(1 ./ wu.^2);

tn = sol.t;   N = numel(tn);
tGate = 0;
if isfield(sol, 'Ttakeoff') && ~isempty(sol.Ttakeoff), tGate = sol.Ttakeoff; end

%% ---- 노드 이득 ----------------------------------------------------------
K = zeros(4, 5, N);   growth = 0;
for k = 1:N
    [A, B] = linearise(sol.x(:,k), sol.z([2 3 1 4], k), p);
    if tn(k) <= tGate + 1e-9, B(:,3) = 0; end
    K(:,:,k) = lqr(A, B, Q, Ru);
    if k > 1
        growth = growth + max(max(real(eig(A(1:4,1:4)))), 0) * (tn(k) - tn(k-1));
    end
end

%% ---- 재생 ---------------------------------------------------------------
[tAll, iAll] = sort([tn, sol.tm]);
xAll = [sol.x(1:5,:), sol.xm(1:5,:)];
ppX  = pchip(tAll, xAll(:, iAll));

lim = [0, p.rotor.nMax; 0, p.rotor.nMax; 0, p.sched.tiltFinal; -p.act.elevMax, p.act.elevMax];
dly = zeros(4, 1);
if isfield(w, 'delay'), dly = w.delay(:); end
nD = round(dly / p.ctrl.Ts);                   % 지연 틱 수
inputFcn = @(t, x, z, pp, s) delayed(command(t, x, sol, ppX, K, lim), s, nD);
ic = struct('u', sol.x(1,1), 'w', sol.x(2,1), 'q', sol.x(3,1), ...
            'theta', sol.x(4,1), 'h', sol.x(5,1), 'xe', sol.x(6,1), ...
            'delta', sol.z(1,1), 'deltaRL', sol.u(3,1), ...
            'nFront', sol.z(2,1), 'nRear', sol.z(3,1), 'de', sol.z(4,1));
R = runSim3DOFG(inputFcn, p, tn(end), ic, ph);

tc = min(max(R.t, tn(1)), tn(end));
du = zeros(size(R.uCmd));
for i = 1:4                                    % 지연이 있으면 같은 만큼 늦춘 계획과 비교
    du(i,:) = abs(R.uCmd(i,:) - interp1(tn, sol.u(i,:), max(tc - nD(i)*p.ctrl.Ts, tn(1))));
end
ex = abs(R.x(1:5,:) - ppval(ppX, tc));
[fb.duMax, iDu] = max(du, [], 2);
[fb.exMax, iEx] = max(ex, [], 2);
fb.tDuMax = R.t(iDu).';
fb.tExMax = R.t(iEx).';
fb.K      = K;
nSub = max(1, round(p.ctrl.Ts / p.opt.dt));    % 명령은 nSub 샘플마다 갱신
free = [-Inf(4,1), Inf(4,1)];
fb.clipTime = zeros(4, 1);
if any(nD > 0)
    fb.clipTime = nan(4, 1);                   % 늦춘 명령과는 틱끼리 비교가 안 됨
else
    for k = 1:nSub:numel(R.t)
        fb.clipTime = fb.clipTime + (abs(command(R.t(k), R.x(:,k), sol, ppX, K, free) - R.uCmd(:,k)) > 1e-12) * p.ctrl.Ts;
    end
end
fb.growth = growth;
fb.w      = struct('x', wx, 'u', wu);
fb.ratio  = [fb.duMax ./ wu(:); fb.exMax ./ wx(:)];
[fb.usage, fb.iWorst] = max(fb.ratio);

if nargout > 2
    if nargin < 5 || isempty(judge)
        judge = @(R, p) checkTrajectoryG(R, p, struct('Vend', prob.Vend, 'dH', prob.dH));
    end
    [~, report] = judge(R, p);
    names = {'앞로터 명령', '뒤로터 명령', '틸트 명령', '엘리베이터 명령', 'ub', 'wb', 'q', 'theta', 'h'};
    report.items(end+1) = struct('name', '계획 추적 보정', 'value', fb.usage, 'limit', 1, ...
        'pass', fb.usage <= 1, ...
        'note', sprintf('최대 항목 %s, 범위 제한 시간 로터 %.2f / %.2f, 틸트 %.2f, 엘베 %.2f s', ...
                        names{fb.iWorst}, fb.clipTime));
    pass = all([report.items.pass]);
    report.pass = pass;
    report.replay = 'tracked';
    it = report.items(end);   tag = 'FAIL';   if it.pass, tag = 'PASS'; end
    fprintf('%-26s %12.4g %12.4g %6s  %s\n', it.name, it.value, it.limit, tag, it.note);
end
end

%% ------------------------------------------------------------------------
function u = command(t, x, sol, ppX, K, lim)
%COMMAND  시각 t 의 계획 명령 + 보정, 구동기 범위 안.
tn = sol.t;
t  = min(max(t, tn(1)), tn(end));
k  = min(max(find(tn <= t, 1, 'last'), 1), numel(tn) - 1);
r  = (t - tn(k)) / (tn(k+1) - tn(k));
u  = sol.u(:,k) + r*(sol.u(:,k+1) - sol.u(:,k)) ...
   + ((1-r)*K(:,:,k) + r*K(:,:,k+1)) * (ppval(ppX, t) - x(1:5));
u  = min(max(u, lim(:,1)), lim(:,2));
end

function [u, s] = delayed(u0, s, nD)
%DELAYED  구동기별 순수 지연 : 틱마다 명령을 밀어 넣고 nD 틱 전 값을 냄. s = 지난 명령 (4 x 최대 지연 + 1).
if ~any(nD > 0), u = u0;   return, end
if isempty(s), s = repmat(u0, 1, max(nD) + 1); end
s = [u0, s(:, 1:end-1)];
u = s(sub2ind(size(s), (1:4).', nD(:) + 1));
end

function [A, B] = linearise(x, uAct, p)
%LINEARISE  [ub wb q theta h] 와 구동기 출력 [nF nR tilt de] 에 대한 중심차분.
dx = [1e-4 1e-4 1e-5 1e-5 1e-3];
du = [1e-3 1e-3 1e-5 1e-5];
A = zeros(5);   B = zeros(5, 4);
for j = 1:5
    e = zeros(6,1);   e(j) = dx(j);
    fp = vtolPlant3DOFG(x + e, uAct, p);   fm = vtolPlant3DOFG(x - e, uAct, p);
    A(:,j) = (fp(1:5) - fm(1:5)) / (2*dx(j));
end
for j = 1:4
    e = zeros(4,1);   e(j) = du(j);
    fp = vtolPlant3DOFG(x, uAct + e, p);   fm = vtolPlant3DOFG(x, uAct - e, p);
    B(:,j) = (fp(1:5) - fm(1:5)) / (2*du(j));
end
end
