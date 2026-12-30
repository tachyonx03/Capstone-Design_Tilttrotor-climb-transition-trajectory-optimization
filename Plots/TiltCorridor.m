function C = TiltCorridor(mode)
%TILTCORRIDOR  대기속력 - 틸트 코리도어 계산 · 저장 · 그림.
%   TiltCorridor()        계산 + Params\tiltCorridorG.mat (천이) · tiltCorridorBackG.mat (역천이) 저장 + 그림
%   TiltCorridor('plot')  저장된 파일로 그림만 (천이),  TiltCorridor('plotBack') 역천이
%   TiltCorridor('bounds') 저장된 칸 (가속 능력) 은 그대로, 경계만 지금 설정으로 다시 계산 + 두 파일 저장
%
%   칸 = 수평 비행에서 낼 수 있는 전방 가속 범위 amin ~ amax (대기속력, 틸트마다).
%   천이 코리도어 = 가속 aPre 만 요구 (감속 요구 aDecFwd = -Inf : 앞으로만 감).
%   역천이 코리도어 = 감속 aDecBack 만 요구 (가속 요구 aAccBack = -Inf : 재가속 구간 없음),
%     대기속력 tiltZeroBack 이하는 틸트 0 만 (회전익 구간, 위 경계 0).
%     수평 비행 (수직 가속 0 · 피치 각가속도 0) 이 안 되는 칸은 그대로 빠짐
%   칸마다 미지수 = 피치, 앞 · 뒤 로터, 엘리베이터.  등식 = 수직 가속 0, 피치 각가속도 0.
%   한계 = 천이 계획과 같은 함수 (ALPHACONSTRAINT, PITCHLIMG, POINTCONSTRAINT), 후류 켬.
%   견고 코리도어 = 센서값 V 일 때 실제 속력 sqrt(V^2 -+ 2 dp/rho) 전부에서 허용되는 틸트 (dp = 0 이면 공칭).
%   C.tiltLo · C.tiltHi [rad] = 견고 코리도어에서 틸트 낮은 쪽부터 이어진 첫 구간 (C.V 마다)
%   설정 = designSpecG s.plan.corridor
cap  = fileparts(fileparts(mfilename('fullpath')));
addpath(cap);   path_bridge();
ds   = designSpecG();   cs = ds.plan.corridor;
file  = fullfile(cap, 'Params', cs.file);
fileB = fullfile(cap, 'Params', cs.fileBack);
if nargin > 0 && strcmpi(mode, 'plot')
    S = load(file, 'C');   C = S.C;
elseif nargin > 0 && strcmpi(mode, 'plotBack')
    S = load(fileB, 'C');   C = S.C;
elseif nargin > 0 && strcmpi(mode, 'bounds')
    S = load(file, 'C');   C = saveBoth(S.C, cs, file, fileB);
    fprintf('경계만 다시 계산, 저장 : %s, %s\n', file, fileB);
else
    Vg = unique([0:0.5:3, 4:12, 12.25:0.25:15, 15.5:0.5:19, ds.Vcruise]);   % 실속 근처 촘촘히, 순항 속력 포함
    C = corridorSolve(Vg, 0:5:90);
    C = saveBoth(C, cs, file, fileB);
    fprintf('저장 : %s, %s\n', file, fileB);
end
corridorPlot(C, ds);
if nargout == 0, clear C, end
end

%% ------------------------------------------------------------------------
function C = corridorSolve(Vs, tilts)
P   = transition_problem(vtolParamsGravityG(), struct('buildOnly', true));
p   = P.p;
tp  = trimPointsG(p);
[pUp, pDn] = pitchLimG(p);
nV  = numel(Vs);   nT = numel(tilts);
A   = nan(nV, nT, 2);   W = nan(nV, nT, 4, 2);   F = false(nV, nT, 14, 2);
w0  = [0, tp.cruise.x(4); tp.hover.u(1), tp.cruise.u(1); tp.hover.u(2), tp.cruise.u(2); 0, tp.cruise.u(4)];
ctx = struct('p', p, 'cst', P.cst, 'nX', P.L.nX, 'grav', p.aero.g, 'Vs', Vs, 'tilts', tilts, ...
             'pUp', pUp, 'pDn', pDn, 'nMax', P.prob.nMax, 'nMin', p.rotor.nMin, 'eMax', P.prob.elevMax, ...
             'opt', optimoptions('fmincon', 'Display', 'off', 'Algorithm', 'sqp', 'MaxIterations', 300, ...
                                 'MaxFunctionEvaluations', 3000, 'OptimalityTolerance', 1e-7, ...
                                 'StepTolerance', 1e-10, 'ConstraintTolerance', 1e-7));
ws  = warning('off', 'all');   restore = onCleanup(@() warning(ws));
t0  = tic;
% 훑기 : 출발점 = 트림 (첫 훑기) + 이미 푼 이웃 칸의 답
for sweep = 1:2
    if sweep == 1, iList = 1:nV;      jList = 1:nT;      nb = -1;
    else,          iList = nV:-1:1;   jList = nT:-1:1;   nb = +1;
    end
    for i = iList
        for j = jList
            for s = 1:2                                   % 1 = 최소 가속, 2 = 최대 가속
                st = [nbStart(W, i, j + nb, s), nbStart(W, i + nb, j, s)];
                if sweep == 1, st = [w0, st]; end %#ok<AGROW>
                [A, W, F] = improveCell(ctx, A, W, F, i, j, s, st);
            end
        end
        fprintf('훑기 %d  %5.2f m/s  (%.0f s)\n', sweep, Vs(i), toc(t0));
    end
end
% 다듬기 : 모든 칸을 이웃 4 칸의 답에서 다시 풀기. 나아진 칸이 없을 때까지, 최대 3 번 · 420 s
for pass = 1:3
    nBetter = 0;
    for i = 1:nV
        for j = 1:nT
            for s = 1:2
                st = [nbStart(W, i-1, j, s), nbStart(W, i+1, j, s), nbStart(W, i, j-1, s), nbStart(W, i, j+1, s)];
                [A, W, F, better] = improveCell(ctx, A, W, F, i, j, s, st);
                nBetter = nBetter + better;
            end
        end
    end
    fprintf('다듬기 %d : 나아진 칸 %d  (%.0f s)\n', pass, nBetter, toc(t0));
    if nBetter == 0 || toc(t0) > 420, break, end
end
C = struct('Vs', Vs, 'tilts', tilts, 'amin', A(:,:,1), 'amax', A(:,:,2), 'W', W, 'F', F, ...
           'flagNames', {{'alpha+', 'alpha-', 'theta+', 'theta-', 'nF min', 'nF max', 'nR 0', 'nR max', ...
                          'elev+', 'elev-', 'J front', 'J rear', 'VRS front', 'VRS rear'}}, ...
           'mass', p.geom.mass, 'washOn', p.opt.washOn);
end

%% ------------------------------------------------------------------------
function [A, W, F, better] = improveCell(ctx, A, W, F, i, j, s, st)
% 칸 (i, j) 의 최소 (s = 1) · 최대 (s = 2) 가속을 출발점 st 에서 풀어 더 나으면 바꿈.
% 채택 = 직접 검사 (등식 · 부등식 오차 <= 1e-6).  덜 끝난 답은 진짜 능력보다 작게 나옴 -> 안전한 쪽
better = false;
st = st(:, ~any(isnan(st), 1));
if isempty(st), return, end
V   = ctx.Vs(i);   tilt = deg2rad(ctx.tilts(j));   sgn = 3 - 2*s;
[aUp, aDn] = AlphaConstraint(V, ctx.p);
lb  = [-min(ctx.pDn, aDn); ctx.nMin; 0;        -ctx.eMax];
ub  = [ min(ctx.pUp, aUp); ctx.nMax; ctx.nMax;  ctx.eMax];
pt  = @(w) PointConstraint(nodeOf(V, tilt, w), ctx.p, ctx.cst, ctx.nX);
con = @(w) levelRows(pt(w), w(1), ctx.nX, ctx.grav);
obj = @(w) sgn * forwardAccel(pt(w), w(1));
for k = 1:size(st, 2)
    try
        w = fmincon(obj, min(max(st(:, k), lb), ub), [], [], [], [], lb, ub, con, ctx.opt);
        [c, ceq] = con(w);
    catch
        continue
    end
    if max(abs(ceq)) > 1e-6 || max(c) > 1e-6, continue, end
    a   = forwardAccel(pt(w), w(1));
    old = A(i, j, s);
    if isnan(old) || sgn*a < sgn*old - 1e-9
        better = better || isnan(old) || sgn*(old - a) > 1e-3;
        A(i, j, s) = a;   W(i, j, :, s) = w;
        F(i, j, :, s) = activeLimits(w, c, lb, ub, ctx.pUp, ctx.pDn, ctx.nMax, ctx.nMin);
    end
end
end

function w = nbStart(W, i, j, s)
% 이웃 칸 (i, j) 의 답 (없거나 격자 밖이면 빈 값)
w = zeros(4, 0);
if i >= 1 && i <= size(W, 1) && j >= 1 && j <= size(W, 2) && ~any(isnan(W(i, j, :, s)))
    w = squeeze(W(i, j, :, s));
end
end

function v = nodeOf(V, tilt, w)
% 노드 15 칸 (VAR_INDEX). 구동기 상태 = 명령, 진행 변수 0
v = [V*cos(w(1)); V*sin(w(1)); 0; w(1); 0; 0; tilt; w(2); w(3); w(4); w(2); w(3); tilt; w(4); 0];
end

function a = forwardAccel(g, th)
a = cos(th)*g(1) + sin(th)*g(2);
end

function [c, ceq] = levelRows(g, th, nX, grav)
c   = g(nX+1:end);                                   % 전진비 · VRS
ceq = [(sin(th)*g(1) - cos(th)*g(2)) / grav; g(3)];  % 수직 가속, 피치 각가속도
end

function f = activeLimits(w, c, lb, ub, pUp, pDn, nMax, nMin)
tol = 1e-4;
f = [abs(w(1) - ub(1)) < tol, abs(w(1) - lb(1)) < tol, abs(w(1) - pUp) < tol, abs(w(1) + pDn) < tol, ...
     w(2) <= nMin*(1 + tol), w(2) >= nMax*(1 - tol), w(3) <= 1e-3*nMax, w(3) >= nMax*(1 - tol), ...
     abs(w(4) - ub(4)) < tol, abs(w(4) - lb(4)) < tol, c(1:4).' > -tol];
end

%% ------------------------------------------------------------------------
function C = saveBoth(C, cs, file, fileB)
% 같은 칸 (가속 능력) 으로 천이 (가속 aPre 만) · 역천이 (감속 aDecBack 만) 경계를 만들어 둘 다 저장.
% 돌려주는 C = 천이 것
Vz = 0;   if isfield(cs, 'tiltZeroBack'), Vz = cs.tiltZeroBack; end
Cb = corridorBounds(C, cs, cs.aAccBack, cs.aDecBack, Vz);   C = Cb;   %#ok<NASGU>
save(fileB, 'C');
C = corridorBounds(Cb, cs, cs.aPre, cs.aDecFwd, 0);
save(file, 'C');
end

function C = corridorBounds(C, cs, aAcc, aDec, Vz)
% 공칭 여유 M (>= 0 = 허용), 견고 여유 Mr, 아래쪽 띠 경계.  aAcc = 요구 가속, aDec = 요구 감속 [m/s^2]
% aAcc = -Inf : 가속 요구 없음 (수평 비행이 되는 칸이면 감속 조건만).  aDec = -Inf : 감속 요구 없음
% Vz > 0 : 대기속력 Vz 이하는 틸트 0 만 허용 (위 경계 0, 역천이 회전익 구간). 칸 (M, Mr) 은 그대로
rho = 1.225;
M   = min(-aDec - C.amin, C.amax - aAcc);   M(isnan(M)) = -1.5;
if aAcc == -Inf, M(isnan(C.amin)) = -1.5; end          % 역천이 : 감속 능력을 못 구한 칸은 뺌
if aDec == -Inf, M(isnan(C.amax)) = -1.5; end          % 천이 : 가속 능력을 못 구한 칸은 뺌
GI  = griddedInterpolant({C.Vs, C.tilts}, M, 'linear');
Vf  = C.Vs(1):0.05:C.Vs(end);   tf = C.tilts(1):0.5:C.tilts(end);
Mf  = GI({Vf, tf});
Mr  = nan(size(Mf));
for k = 1:numel(Vf)
    lo = sqrt(max(0, Vf(k)^2 - 2*cs.dp/rho));   hi = sqrt(Vf(k)^2 + 2*cs.dp/rho);
    in = Vf >= max(lo, Vf(1)) - 1e-9 & Vf <= min(hi, Vf(end)) + 1e-9;
    Mr(k, :) = min(Mf(in, :), [], 1);
end
tLo = nan(size(Vf));   tHi = tLo;
for k = 1:numel(Vf)
    j = find(Mr(k, :) >= 0, 1);
    if isempty(j), continue, end
    e = find(Mr(k, j:end) < 0, 1);
    if isempty(e), e = numel(tf); else, e = j + e - 2; end
    tLo(k) = tf(j);   tHi(k) = tf(e);
end
if any(isnan(tLo))
    error('TiltCorridor:empty', '허용 틸트가 없는 속력 : %s m/s', mat2str(Vf(isnan(tLo))));
end
if Vz > 0
    iz = Vf <= Vz + 1e-9;
    if any(tLo(iz) > 0)
        error('TiltCorridor:zeroTilt', '틸트 0 이 코리도어 밖인 속력 (Vz = %g 이하) : %s m/s', Vz, mat2str(Vf(iz & tLo > 0)));
    end
    tHi(iz) = 0;
end
C.M = M;   C.Vf = Vf;   C.tf = tf;   C.Mr = Mr;
C.V = Vf;   C.tiltLo = deg2rad(tLo);   C.tiltHi = deg2rad(tHi);
C.aPre = aDec;   C.aAcc = aAcc;   C.aDec = aDec;   C.dp = cs.dp;   % aPre = 옛 이름 (감속 쪽), 읽는 쪽 호환
C.tiltZero = Vz;                                                   % [m/s] 이 속력 이하 틸트 0 (0 = 없음)
end

%% ------------------------------------------------------------------------
function corridorPlot(C, ds)
font = {'FontName', 'Times New Roman'};
gray = [0.27 0.27 0.27];
fig  = figure('Color', 'k', 'Name', 'Tilt corridor', 'NumberTitle', 'off', 'Position', [80 70 1280 700]);
ax   = axes(fig);   hold(ax, 'on');
contourf(ax, C.Vf, C.tf, C.Mr.', [0 0], 'LineStyle', 'none');   colormap(ax, gray);
[~, hN] = contour(ax, C.Vs, C.tilts, C.M.', [0 0], 'y--', 'LineWidth', 1.0);
hA   = patch(ax, NaN, NaN, gray, 'EdgeColor', 'none');
hLeg = [hA, hN];
sLeg = {sprintf('Robust corridor (pitot error \\Deltap = %.1f Pa)', C.dp), 'Nominal boundary (no sensor error)'};

% 견고 코리도어 경계 : 걸린 한계별 색
[seg, lab] = boundarySegments(C);
col = [1 0.35 0.35; 1 0.65 0.15; 0.45 0.9 0.45; 0.35 0.75 1; 0.85 0.55 1; 0.75 0.75 0.75];
for k = 1:numel(lab)
    c = col(mod(k - 1, size(col, 1)) + 1, :);
    for m = find([seg.k] == k)
        h = plot(ax, seg(m).V, seg(m).t, '-', 'Color', c, 'LineWidth', 2.6);
    end
    hLeg(end+1) = h; %#ok<AGROW>
    sLeg{end+1} = lab{k}; %#ok<AGROW>
end

Vref = [ds.plan.corridor.V0, ds.Vstall, ds.Vcruise];
lab  = {sprintf('V_0 = %g', Vref(1)), sprintf('V_s = %g', Vref(2)), sprintf('V_c = %g', Vref(3))};
for k = 1:numel(Vref)
    plot(ax, Vref(k)*[1 1], [0 90], 'w:', 'LineWidth', 0.9);
    text(ax, Vref(k) - 0.08, 89, lab{k}, 'Rotation', 90, 'HorizontalAlignment', 'right', ...
         'VerticalAlignment', 'bottom', font{:}, 'FontSize', 10);
end
legend(ax, hLeg, sLeg, 'Location', 'eastoutside', font{:}, 'FontSize', 10);
xlabel(ax, 'Indicated airspeed  V_a  [m/s]', font{:}, 'FontSize', 13);
ylabel(ax, 'Tilt angle  \delta_t  [deg]   (0 = hover, 90 = cruise)', font{:}, 'FontSize', 13);
if isfield(C, 'aAcc') && C.aAcc == -Inf
    sA = sprintf('back transition, level flight, decel %.1f m/s^2, no accel requirement', C.aDec);
elseif isfield(C, 'aDec') && C.aDec == -Inf
    sA = sprintf('transition, level flight, accel %.1f m/s^2, no decel requirement', C.aAcc);
else
    sA = sprintf('level flight, |a_x| \\leq %.1f m/s^2', C.aPre);
end
title(ax, sprintf('Tilt corridor, Gravity V1  (m = %.1f kg, %s)', C.mass, sA), ...
      font{:}, 'FontSize', 13, 'FontWeight', 'normal');
xlim(ax, [C.Vs(1) - 0.5, ds.Vcruise + 0.5]);   ylim(ax, [0 90]);
set(ax, 'YTick', 0:10:90, font{:}, 'FontSize', 11, 'Layer', 'top', 'Box', 'on', 'TickDir', 'out');   grid(ax, 'on');
set(findobj(fig, 'Type', 'axes'), 'Color', 'k', 'XColor', 'w', 'YColor', 'w', 'ZColor', 'w', ...
    'GridColor', [.8 .8 .8], 'GridAlpha', .3);
set(findall(fig, 'Type', 'text'), 'Color', 'w');
set(findobj(fig, 'Type', 'legend'), 'TextColor', 'w', 'Color', 'k', 'EdgeColor', 'w');
end

%% ------------------------------------------------------------------------
function [seg, lab] = boundarySegments(C)
% 견고 코리도어 경계 점마다 걸린 한계 : 센서 오차 범위에서 여유를 가장 작게 만든 속력의
% 바로 바깥 칸 (공칭) -> 그 칸의 해에서 한계에 붙은 항목.  같은 한계끼리 이어 조각으로
tex = {'\alpha^{max}', '\alpha^{min}', '\theta^{max}', '\theta^{min}', 'n_F^{min}', 'n_F^{max}', ...
       'n_R = 0', 'n_R^{max}', '\delta_e^{max}', '\delta_e^{min}', 'J_F^{max}', 'J_R^{max}', 'VRS_F', 'VRS_R'};
rho = 1.225;
Mf  = griddedInterpolant({C.Vs, C.tilts}, C.M, 'linear');
Mf  = Mf({C.Vf, C.tf});
[VV, TT] = ndgrid(C.Vs, C.tilts);
out = C.M < 0;
cm  = contourc(C.Vf, C.tf, C.Mr.', [0 0]);
seg = struct('V', {}, 't', {}, 'k', {});   lab = {};
q = 1;
while q < size(cm, 2)
    n = cm(2, q);   P = cm(:, q+1:q+n);   q = q + n + 1;
    key = cell(1, n);
    for m = 1:n
        v = P(1, m);   t = P(2, m);
        lo = sqrt(max(0, v^2 - 2*C.dp/rho));   hi = sqrt(v^2 + 2*C.dp/rho);
        in = find(C.Vf >= max(lo, C.Vf(1)) - 1e-9 & C.Vf <= min(hi, C.Vf(end)) + 1e-9);
        if isempty(in), [~, in] = min(abs(C.Vf - v)); end   % dp = 0 : 격자 사이 점 -> 가장 가까운 속력
        [~, jt] = min(abs(C.tf - t));
        [~, r]  = min(Mf(in, jt));   vS = C.Vf(in(r));
        d = ((VV - vS)/1).^2 + ((TT - t)/5).^2;   d(~out) = Inf;
        [~, c] = min(d(:));
        [i, j] = ind2sub(size(VV), c);
        if isnan(C.amin(i, j)) || isnan(C.amax(i, j))
            key{m} = 'no level-flight trim';
        else
            s = 1 + (C.amin(i, j) <= -C.aPre);           % 모자란 쪽 : 1 = 감속, 2 = 가속 (aPre = 감속 요구, -Inf 면 가속 쪽)
            f = squeeze(C.F(i, j, :, s));
            if any(f), key{m} = ['limited by ' strjoin(tex(f), ', ')]; else, key{m} = 'limited by (none at bound)'; end
        end
    end
    a = 1;
    for m = 2:n+1
        if m == n+1 || ~strcmp(key{m}, key{a})
            k = find(strcmp(lab, key{a}), 1);
            if isempty(k), lab{end+1} = key{a}; k = numel(lab); end %#ok<AGROW>
            e = min(m, n);
            seg(end+1) = struct('V', P(1, a:e), 't', P(2, a:e), 'k', k); %#ok<AGROW>
            a = m;
        end
    end
end
end
