function Solution_log(file)
%SOLUTION_LOG  천이 · 역천이 해 하나를 그림으로 띄우고 기록 요약을 출력 (2026-11-08). 저장 안 함.
%   Solution_log('3Seg_Final_Solution.mat')   이름만 주면 Transition\Results, BackTransition\Results 에서 찾음
%   Solution_log                              파일 고르는 창
%   Solution_log('C:\...\어떤해.mat')          전체 경로도 됨
%   천이 / 역천이 는 해 안의 정보로 고름 (Tlanding 있으면 역천이)
%   명령 창 : 기록 파일 (_log.txt) 끝 요약 + 조각별 곡선 + 제약 최대값
%   그림 1  기하 경로 (지도 곡선 조각 · 매듭 · 제어점 · 경로각 · 곡률)
%   그림 1b 위치 오차 (계획 위치 - 지도 곡선 : 거리 · 법선 · 접선 · 수평/수직 성분 · 경로 위치별) · 이륙/착륙 구간 수평 위치
%   그림 1c 비행기 자세 (축 비율 1:1, 경로를 따라 기체 옆모습 : 피치 · 앞 로터 틸트 · 추력 화살표)
%   그림 2  속도 · 가속도 (대기 속력 · 고도 · 수평/수직 속도 · 수평/수직 가속도 · 기체축 속도)
%   그림 3  자세 · 받음각 (피치 · 경로각 · 각속도 · 각가속도 · 받음각 · 사용률)
%   그림 4  명령 vs 구동기 (틸트 · 앞/뒤 로터 · 엘리베이터, 각 변화율과 한계)
%   그림 5  로터 · 기류 제약 (전진비 · VRS · 하강률 또는 가속도 크기 · 추력 · 동력)
%   그림 6  틸트 vs 수평 속력 (노드 틸트 명령 · 실제 틸트), 회색 면 = 견고 코리도어
%   흰 선 = 계획 (명령), 하늘색 = 실제 구동기, 노란 점선 = 제약 한계, 회색 세로선 = 관문 · 구간 끝
here = fileparts(mfilename('fullpath'));
cap  = fileparts(here);
addpath(cap);   path_bridge();
resDirs = {fullfile(cap, 'Transition', 'Results'), fullfile(cap, 'BackTransition', 'Results')};
if nargin < 1 || isempty(file)
    [fn, fd] = uigetfile('*.mat', '해 파일 고르기', [resDirs{1} filesep]);
    if isequal(fn, 0), return, end
    file = fullfile(fd, fn);
end
file = findSolution(char(file), resDirs);
S  = load(file, 'sol', 'info');
so = S.sol;   p = S.info.p;   pr = S.info.prob;
[fd, nm] = fileparts(file);
ttl = strrep(nm, '_', ' ');
printLog(fd, nm);

%% ---- 천이 / 역천이 구분 ----------------------------------------------------
isBack = isfield(so, 'Tlanding');
if isBack
    phase = 'back';   tV = [so.Ttrans, so.Ttrans + so.Tlanding];
    hOff  = pr.hCruise;   hCr = pr.hCruise;   Vcr = pr.Vcruise;   hGateAG = pr.landing.hGate;
    vName = '관문 · 착륙 끝';
else
    phase = 'fwd';   tV = [so.Ttakeoff, so.Ttakeoff + so.Ttrans];
    hOff  = 0;   hCr = pr.dH;   Vcr = pr.Vend;   hGateAG = pr.takeoff.hGate;
    vName = '관문 · 천이 끝';
end
tG = tV(1);   iG = so.iGate;
if isempty(iG), iG = 1; end

%% ---- 공통 값 --------------------------------------------------------------
tt = so.t;   N = numel(tt);   dtk = diff(tt);   tmd = (tt(1:end-1) + tt(2:end))/2;   tEnd = tt(end);
[pUp, pDn] = pitchLimG(p);
u = so.x(1,:);   w = so.x(2,:);   q = so.x(3,:);   th = so.x(4,:);   hh = so.x(5,:);   xe = so.x(6,:);
hA = hh + hOff;                                % 지면 위 고도
Vs = hypot(u, w);   hd = u.*sin(th) - w.*cos(th);   xd = u.*cos(th) + w.*sin(th);
[tq, iq] = sort([tt, so.tm]);
qa = rad2deg([q, so.xm(3,:)]);   qa = qa(iq);
qd = diff(qa) ./ diff(tq);   tqm = (tq(1:end-1) + tq(2:end))/2;
rate = @(y) diff(y) ./ dtk;
cA = [.4 .85 1];   cP = [1 .55 .55];   cG = [.6 .6 .6];
ttlT = sprintf('%s   (회색 세로선 = %s)', ttl, vName);

%% ---- 노드마다 동역학 · 제약 줄 (가속도, 추력, 전진비, VRS, 하강률) ------------------
if isBack
    cst = pointConstG(p, pr.Vcruise, pr.sinkProfile, false, 'back');
else
    cst = pointConstG(p, pr.Vend, [], true, 'fwd');
end
cst.cp = so.cp;   cst.knots = so.knots;   cst.splineP = so.splineP;
nX = 10;
F  = zeros(4, N);   Tf = zeros(1, N);   Tr = zeros(1, N);   Jf = zeros(1, N);   Jr = zeros(1, N);   GG = [];
for k = 1:N
    v  = [u(k); w(k); q(k); th(k); so.s(k); so.sd(k); so.z(:,k); so.u(:,k); so.as(k)];
    ck = cst;
    if isBack, ck.hAct = hh(k); end
    GG(:,k) = PointConstraint(v, p, ck, nX); %#ok<AGROW>
    [fk, ax4] = planDynamic([u(k); w(k); q(k); th(k); hh(k); xe(k); so.z(:,k)], so.u(:,k), p);
    F(:,k) = fk(1:4);
    Tf(k) = ax4.Tf;   Tr(k) = ax4.Tr;
    Jf(k) = sqrt(ax4.vAxFront^2 + cst.vAxEps^2) / max(so.z(2,k), 1e-6);
    Jr(k) = sqrt(ax4.vAxRear^2  + cst.vAxEps^2) / max(so.z(3,k), 1e-6);
end
ud  = F(1,:);   wd = F(2,:);
xdd = ud.*cos(th) + wd.*sin(th) + q.*(-u.*sin(th) + w.*cos(th));   % 수평 가속도 (지면)
hdd = ud.*sin(th) - wd.*cos(th) + q.*( u.*cos(th) + w.*sin(th));   % 수직 가속도 (위 +)
aG  = hypot(xdd, hdd) / p.aero.g;
nG  = size(GG, 1);   iAdv = nX + [1 2];   iVrs = nG - [1 0];   iSink = nG - 2;   % 하강률 줄 = 역천이만

%% ---- 그림 1 : 기하 경로 -----------------------------------------------------
uk  = unique(so.knots);   sKn = uk(2:end-1);   % 안쪽 매듭 = 조각 경계
sB  = [0, sKn(:).', 1];   nSeg = numel(sB) - 1;
[segName, cS] = segInfo(isBack, nSeg);
sD  = linspace(0, 1, 4001);
Pd  = s_to_position(sD(:), so.cp, so.knots, so.splineP);   % 4001 x 2 [xe h]
Pd(:,2) = Pd(:,2) + hOff;   cp = so.cp;   cp(:,2) = cp(:,2) + hOff;
[dP, ~] = gradient(Pd.', sD, 1);   [ddP, ~] = gradient(dP, sD, 1);
spd = vecnorm(dP, 2, 1);
gam = rad2deg(atan2(dP(2,:), dP(1,:)));
kap = (dP(1,:).*ddP(2,:) - dP(2,:).*ddP(1,:)) ./ max(spd, 1e-9).^3;
arc = [0, cumsum(vecnorm(diff(Pd, 1, 1).', 2, 1))];
fprintf('\n지도 곡선 : %d 차 B-스플라인, 제어점 %d 개, 조각 %d 개 (고도 = 지면 위)\n', so.splineP, size(cp,1), nSeg);
for k = 1:nSeg
    i0 = find(sD >= sB(k), 1);   i1 = find(sD <= sB(k+1), 1, 'last');
    t0 = interp1(so.s, tt, sB(k), 'linear', 'extrap');   t1 = interp1(so.s, tt, sB(k+1), 'linear', 'extrap');
    fprintf('  %-16s s %.4f ~ %.4f, 시간 %5.2f ~ %5.2f s, 길이 %6.1f m, [xe h] (%6.1f, %5.1f) -> (%6.1f, %5.1f)\n', ...
            segName{k}, sB(k), sB(k+1), t0, t1, arc(i1) - arc(i0), Pd(i0,1), Pd(i0,2), Pd(i1,1), Pd(i1,2));
end

f1 = blackFig([nm ' | 1 기하 경로'], [20 380 1500 640]);
tl = tiledlayout(f1, 3, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
ax = nexttile(tl, [3 2]);   styl(ax);   hold(ax, 'on');
hL = gobjects(1, nSeg);
for k = 1:nSeg
    ii = sD >= sB(k) & sD <= sB(k+1);
    hL(k) = plot(ax, Pd(ii,1), Pd(ii,2), '-', 'Color', cS(k,:), 'LineWidth', 2.4);
end
plot(ax, xe, hA, '.', 'Color', [.85 .85 .85], 'MarkerSize', 5);
plot(ax, cp(:,1), cp(:,2), 'o--', 'Color', cG, 'MarkerSize', 6);
for k = 1:size(cp,1)
    text(ax, cp(k,1) + 2, cp(k,2) + 1.4, sprintf('C%d', k), 'Color', [.7 .7 .7], 'FontName', 'Malgun Gothic', 'FontSize', 8);
end
for k = 1:numel(sKn)
    Pk = s_to_position(sKn(k), so.cp, so.knots, so.splineP);
    plot(ax, Pk(1), Pk(2) + hOff, 'd', 'Color', 'w', 'MarkerFaceColor', cS(k+1,:), 'MarkerSize', 9);
end
plot(ax, xe(iG), hA(iG), 's', 'Color', 'w', 'MarkerFaceColor', 'w', 'MarkerSize', 8);
gTxt = sprintf('관문 (%.1f s, 고도 %.1f m, 수직 속도 %.2f m/s)', tG, hA(iG), hd(iG));
if isBack
    text(ax, xe(iG) - 4, hA(iG), gTxt, 'Color', 'w', 'HorizontalAlignment', 'right', 'FontName', 'Malgun Gothic');
else
    text(ax, xe(iG) + 4, hA(iG), gTxt, 'Color', 'w', 'FontName', 'Malgun Gothic');
end
for tk = 5:5:floor(tEnd)
    [~, k] = min(abs(tt - tk));
    plot(ax, xe(k), hA(k), '.', 'Color', 'w', 'MarkerSize', 14);
    text(ax, xe(k) + 2.5, hA(k) - 2, sprintf('%d s', tk), 'Color', [.85 .85 .85], 'FontName', 'Malgun Gothic', 'FontSize', 8);
end
xline(ax, pr.xMax, '--y');   yline(ax, 0, '-', 'Color', [.6 .4 .2], 'LineWidth', 1.5);   yline(ax, hCr, ':', 'Color', cG);
text(ax, pr.xMax - 2, 3, sprintf('수평 상한 %.0f m', pr.xMax), 'Color', 'y', 'HorizontalAlignment', 'right', 'FontName', 'Malgun Gothic');
if isBack, loc = 'southwest'; else, loc = 'southeast'; end
legend(ax, hL, segName, 'TextColor', 'w', 'Color', [.15 .15 .15], 'Location', loc, 'FontName', 'Malgun Gothic');
xlabel(ax, '수평 거리 [m]');   ylabel(ax, '지면 위 고도 [m] (회색 점선 = 순항 고도)');
xlim(ax, [-10 pr.xMax + 10]);   ylim(ax, [-4, hCr + 10]);
title(ax, '기하 경로 (색 = 조각, 마름모 = 매듭, 회색 원 = 제어점, 흰 점 = 계획 위치, 숫자 = 시각)', 'Color', 'w');
YY = {gam, kap, spd};   YL = {'[deg]', '[1/m]', '[m]'};
TT = {'곡선 기울기 (경로각) vs s', '곡률 vs s', '|dP/ds| (곡선 속력 배율)'};
for j = 1:3
    a = nexttile(tl);   styl(a);   hold(a, 'on');
    for k = 1:nSeg
        ii = sD >= sB(k) & sD <= sB(k+1);
        plot(a, sD(ii), YY{j}(ii), '-', 'Color', cS(k,:), 'LineWidth', 1.6);
    end
    if ~isempty(sKn), xline(a, sKn, ':', 'Color', cG); end
    xlim(a, [0 1]);   ylabel(a, YL{j});   title(a, TT{j}, 'Color', 'w');
end
xlabel(a, '진행 변수 s');
title(tl, ttl, 'Color', 'w');

%% ---- 그림 1b : 위치 오차 (계획 위치 - 지도 곡선) ---------------------------------
%   법선 = 곡선 옆으로 벗어난 거리 (+ = 진행 방향 왼쪽), 접선 = 곡선을 따라 앞 (+) / 뒤 거리. 노드 + 가운데 점
f1b = blackFig([nm ' | 1b 위치 오차'], [40 60 1500 620]);
tl = tiledlayout(f1b, 2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
if isfield(so, 'curvePos') && isfield(so, 'curvePosM') && isfield(so, 'sm')
    sA = [so.s, so.sm];   sA = min(max(sA(iq), 0), 1);
    E  = [[xe; hh] - so.curvePos, [so.xm(6,:); so.xm(5,:)] - so.curvePosM];   E = E(:, iq);
    xA = [xe, so.xm(6,:)];   xA = xA(iq);
    Tg = full(bspline_path(so.knots, so.splineP, sA(:), 1)) * so.cp;
    Tg = (Tg ./ max(vecnorm(Tg, 2, 2), 1e-9)).';
    eN = 100*(-Tg(2,:).*E(1,:) + Tg(1,:).*E(2,:));   eT = 100*sum(Tg .* E, 1);   eA = 100*vecnorm(E, 2, 1);
    tb = 100*so.curveTube;
    [mA, kA] = max(eA);   [mN, kN] = max(abs(eN));   [mT, kT] = max(abs(eT));
    fprintf('\n위치 오차 (계획 - 지도 곡선, 노드 + 가운데 점, 통로 %.0f cm)\n', tb);
    fprintf('  거리 최대 %.1f cm (t %.2f s), 법선 최대 %.1f cm (t %.2f s, rms %.1f cm), 접선 최대 %.1f cm (t %.2f s)\n', ...
            mA, tq(kA), mN, tq(kN), rms(eN), mT, tq(kT));
    a = nextAx(tl, tV, tEnd);   plot(a, tq, eA, 'w');   yline(a, tb, '--y');   ylim(a, [0 1.2*tb]);
    ylabel(a, '[cm]');   title(a, sprintf('곡선과의 거리 (점선 = 통로 %.0f cm)', tb), 'Color', 'w');
    a = nextAx(tl, tV, tEnd);   plot(a, tq, eN, 'w');   yline(a, [-tb tb], '--y');   yline(a, 0, ':', 'Color', cG);
    ylabel(a, '[cm]');   title(a, sprintf('법선 오차 : 곡선 옆 (+ = 왼쪽), 최대 %.1f cm', mN), 'Color', 'w');
    a = nextAx(tl, tV, tEnd);   plot(a, tq, eT, 'w');   yline(a, [-tb tb], '--y');   yline(a, 0, ':', 'Color', cG);
    ylabel(a, '[cm]');   title(a, sprintf('접선 오차 : 곡선 따라 앞 (+) / 뒤, 최대 %.1f cm', mT), 'Color', 'w');
    a = nextAx(tl, tV, tEnd);   plot(a, tq, 100*E(1,:), 'w');   plot(a, tq, 100*E(2,:), '-', 'Color', cA);
    yline(a, 0, ':', 'Color', cG);   ylabel(a, '[cm]');   xlabel(a, '시간 [s]');
    title(a, '수평 (흰) · 수직 (하늘색) 성분', 'Color', 'w');
    a = nexttile(tl);   styl(a);   hold(a, 'on');
    plot(a, xA, eN, 'w');   yline(a, [-tb tb], '--y');   yline(a, 0, ':', 'Color', cG);
    ylabel(a, '[cm]');   xlabel(a, '수평 거리 [m]');   title(a, '법선 오차 vs 수평 거리 (경로 위 어디서)', 'Color', 'w');
else
    for j = 1:5
        a = nexttile(tl);   styl(a);
        if j == 1, title(a, '이 해에는 지도 곡선 위치 (curvePos · sm) 가 없음', 'Color', 'w'); end
    end
end
a = nextAx(tl, tV, tEnd);
xm2 = [xe, so.xm(6,:)];   xm2 = xm2(iq);
if isBack
    inT = tq >= tG - 1e-9;   x0 = xe(end);   bnd = fieldOr(pr.landing, 'xBand');   lim2 = [tG tEnd];   nmB = '착륙';
else
    inT = tq <= tG + 1e-9;   x0 = xe(1);     bnd = fieldOr(pr.takeoff, 'xBand');   lim2 = [0 tG];      nmB = '이륙';
end
plot(a, tq(inT), 100*(xm2(inT) - x0), 'w');
if ~isempty(bnd), yline(a, 100*bnd*[-1 1], '--y'); end
if lim2(2) > lim2(1), xlim(a, lim2); end
ylabel(a, '[cm]');   xlabel(a, '시간 [s]');
title(a, sprintf('%s 구간 수평 위치 (%s 기준, 점선 = 곡선 수직 폭)', nmB, ifElse(isBack, '끝점', '출발점')), 'Color', 'w');
title(tl, ttlT, 'Color', 'w');

%% ---- 그림 1c : 비행기 자세 (축 비율 1:1, 기체 크기만 확대) ---------------------------
%   경로를 따라 기체 길이의 1.25 배 간격 + 관문 + 끝에 기체 옆모습. 피치 · 틸트 각도는 실제 그대로
Lb = 1.4;                                      % 대략 기체 길이 [m] (코 ~ 꼬리)
kS = max(0.06*(max(xe) - min(xe)), 4) / Lb;    % 그림 속 기체 길이 = 수평 범위의 약 6 %
f1c = blackFig([nm ' | 1c 비행기 자세'], [80 120 1500 560]);
ax = axes(f1c);   styl(ax);   hold(ax, 'on');
plot(ax, Pd(:,1), Pd(:,2), '-', 'Color', cG, 'LineWidth', 1);
plot(ax, xe, hA, '-', 'Color', [.8 .8 .8], 'LineWidth', 0.8);
arcT = [0, cumsum(hypot(diff(xe), diff(hA)))];
pick = 1;   last = 0;
for k = 2:N
    far = arcT(k) - last >= 1.3*Lb*kS;
    if far || k == iG || k == N
        if ~far && numel(pick) > 1 && arcT(k) - arcT(pick(end)) < 0.8*Lb*kS
            pick(end) = k;                     % 관문 · 끝이 바로 앞 기체와 겹치면 그 자리를 대신함
        else
            pick(end+1) = k; %#ok<AGROW>
        end
        last = arcT(k);
    end
end
for k = unique(pick)
    drawPlane(ax, xe(k), hA(k), th(k), so.z(1,k), so.z(2,k)/p.rotor.nMax, so.z(3,k)/p.rotor.nMax, kS, p);
    text(ax, xe(k), hA(k) - 0.45*Lb*kS, sprintf('%.1f s\n\\theta %.1f°\n틸트 %.0f°', tt(k), rad2deg(th(k)), rad2deg(so.z(1,k))), ...
         'Color', [.75 .75 .75], 'FontName', 'Malgun Gothic', 'FontSize', 7, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top');
end
yline(ax, 0, '-', 'Color', [.6 .4 .2], 'LineWidth', 1.5);
axis(ax, 'equal');   xlim(ax, [min(xe) - 1.2*Lb*kS, max(xe) + 1.2*Lb*kS]);   ylim(ax, [min(min(hA), 0) - 1.3*Lb*kS, max(hA) + 0.9*Lb*kS]);
xlabel(ax, '수평 거리 [m]');   ylabel(ax, '지면 위 고도 [m]');
title(ax, {sprintf('%s : 비행기 자세 (축 비율 1:1 → 피치 · 틸트 각도 그대로, 기체 크기 × %.0f)', ttl, kS), ...
           '흰 = 동체 · 꼬리, 노랑 = 날개, 하늘색 = 앞 틸트 로터 · 추력 (길이 ∝ 회전수²), 분홍 = 뒤 로터 · 추력, 회색 선 = 지도 곡선'}, 'Color', 'w');

%% ---- 그림 2 : 속도 · 가속도 ------------------------------------------------------
f2 = blackFig([nm ' | 2 속도 · 가속도'], [60 40 1500 900]);
tl = tiledlayout(f2, 4, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
a = nextAx(tl, tV, tEnd);   plot(a, tt, Vs, 'w');   yline(a, pr.Vmax, '--y');   yline(a, Vcr, ':', 'Color', cG);
ylabel(a, '[m/s]');   title(a, sprintf('대기 속력 (상한 %.0f, 회색 점선 = 순항 %.0f)', pr.Vmax, Vcr), 'Color', 'w');
a = nextAx(tl, tV, tEnd);   plot(a, tt, hA, 'w');   yline(a, hGateAG, ':', 'Color', cG);
ylabel(a, '[m]');   title(a, sprintf('지면 위 고도 (점선 = 관문 %.0f m)', hGateAG), 'Color', 'w');
a = nextAx(tl, tV, tEnd);   plot(a, tt, xd, 'w');   ylabel(a, '[m/s]');   title(a, '수평 속도 (지면)', 'Color', 'w');
a = nextAx(tl, tV, tEnd);   plot(a, tt, hd, 'w');
if isBack
    sp = pr.sinkProfile;   limS = nan(1, N);
    for k = 1:N
        [vc, gs] = sinkAllowG(hh(k) - sp.hGround, Vs(k), sp);
        if gs > 0.99, limS(k) = -sp.factor * vc; end
    end
    plot(a, tt, limS, '--y');
    title(a, '수직 속도 (노란 점선 = 착륙 하강률 한계, 저속에서 켜짐)', 'Color', 'w');
else
    plot(a, [0 tG], pr.climbMax*[1 1], '--y');
    vGate = fieldOr(pr.takeoff, 'vGate');
    if ~isempty(vGate)
        plot(a, tG, hd(iG), 'oy');   plot(a, [tG-1 tG+1], vGate*[1 1], ':y');
    end
    title(a, sprintf('수직 속도 (이륙 상승률 상한 %.0f, 관문 통과 >= %.1f)', pr.climbMax, vGate), 'Color', 'w');
end
ylabel(a, '[m/s]');
a = nextAx(tl, tV, tEnd);   plot(a, tt, xdd, 'w');   ylabel(a, '[m/s^2]');   title(a, '수평 가속도', 'Color', 'w');
a = nextAx(tl, tV, tEnd);   plot(a, tt, hdd, 'w');   ylabel(a, '[m/s^2]');   title(a, '수직 가속도 (위 +)', 'Color', 'w');
a = nextAx(tl, tV, tEnd);   plot(a, tt, u, 'w');   ylabel(a, '[m/s]');   xlabel(a, '시간 [s]');   title(a, '기체축 앞 속도 u_b', 'Color', 'w');
a = nextAx(tl, tV, tEnd);   plot(a, tt, w, 'w');   ylabel(a, '[m/s]');   xlabel(a, '시간 [s]');   title(a, '기체축 아래 속도 w_b', 'Color', 'w');
title(tl, ttlT, 'Color', 'w');

%% ---- 그림 3 : 자세 · 받음각 --------------------------------------------------------
ua = [u, so.xm(1,:)];   wa = [w, so.xm(2,:)];   ua = ua(iq);   wa = wa(iq);
Va = hypot(ua, wa);   al = atan2(wa, ua);
[aP, aN] = AlphaConstraint(Va, p, '', phase);
use = arrayfun(@(x, vv) alphaUsageG(x, vv, p, '', phase), al, Va);
f3 = blackFig([nm ' | 3 자세 · 받음각'], [80 40 1500 800]);
tl = tiledlayout(f3, 3, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
a = nextAx(tl, tV, tEnd);   plot(a, tt, rad2deg(th), 'w');   yline(a, [rad2deg(pUp) -rad2deg(pDn)], '--y');
ylabel(a, '[deg]');   title(a, sprintf('피치 (한계 +%.0f / -%.0f)', rad2deg(pUp), rad2deg(pDn)), 'Color', 'w');
a = nextAx(tl, tV, tEnd);   plot(a, tt, rad2deg(atan2(hd, xd)), 'w');
if isBack, ylim(a, [-95 10]); else, ylim(a, [-10 95]); end
ylabel(a, '[deg]');   title(a, '비행 경로각 (지면 속도 기준)', 'Color', 'w');
a = nextAx(tl, tV, tEnd);   plot(a, tq, qa, 'w');   ylabel(a, '[deg/s]');   title(a, '피치 각속도', 'Color', 'w');
a = nextAx(tl, tV, tEnd);   plot(a, tqm, qd, 'w');   ylabel(a, '[deg/s^2]');   title(a, '피치 각가속도', 'Color', 'w');
a = nextAx(tl, tV, tEnd);   plot(a, tq, rad2deg(al), 'w');   plot(a, tq, rad2deg(aP), '--y');   plot(a, tq, -rad2deg(aN), '--y');
ylim(a, [-25 25]);   ylabel(a, '[deg]');   xlabel(a, '시간 [s]');   title(a, '받음각 (노란 점선 = 속력별 허용각, 저속에서 열림)', 'Color', 'w');
a = nextAx(tl, tV, tEnd);   plot(a, tq, use, 'w');   yline(a, 1, '--y');   yline(a, pr.bandStart, ':y');
ylim(a, [0 1.1]);   ylabel(a, '사용률');   xlabel(a, '시간 [s]');
title(a, sprintf('받음각 사용률 (1 = 한계, 점선 %.1f = 벌점 시작)', pr.bandStart), 'Color', 'w');
title(tl, ttlT, 'Color', 'w');

%% ---- 그림 4 : 명령 vs 구동기 ---------------------------------------------------------
tau = lagTauG(p);                              % [틸트; 앞; 뒤; 엘리베이터]
zR  = (so.u([3 1 2 4],:) - so.z) ./ tau(:);    % 실제 구동기 변화율 = (명령 - 상태) / tau
f4 = blackFig([nm ' | 4 명령 vs 구동기'], [100 40 1500 900]);
tl = tiledlayout(f4, 4, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
a = nextAx(tl, tV, tEnd);   plot(a, tt, rad2deg(so.u(3,:)), 'w');   plot(a, tt, rad2deg(so.z(1,:)), '-.', 'Color', cA);
yline(a, [0 90], '--y');   ylabel(a, '[deg]');   title(a, '틸트 (0 ~ 90)', 'Color', 'w');
a = nextAx(tl, tV, tEnd);   plot(a, tmd, rate(rad2deg(so.u(3,:))), 'w');   plot(a, tt, rad2deg(zR(1,:)), '-.', 'Color', cA);
yline(a, rad2deg(pr.tiltRate)*[-1 1], '--y');
ylabel(a, '[deg/s]');   title(a, sprintf('틸트 변화율 (+-%.0f)', rad2deg(pr.tiltRate)), 'Color', 'w');
a = nextAx(tl, tV, tEnd);   plot(a, tt, 60*so.u(1,:), 'w');   plot(a, tt, 60*so.z(2,:), '-.', 'Color', cA);
yline(a, 60*pr.nMax, '--y');   yline(a, 60*p.rotor.nMax, ':y');
ylabel(a, '[RPM]');   title(a, sprintf('앞 로터 (계획 상한 %.0f, 하드웨어 %.0f)', 60*pr.nMax, 60*p.rotor.nMax), 'Color', 'w');
a = nextAx(tl, tV, tEnd);   plot(a, tmd, rate(60*so.u(1,:)), 'w');   plot(a, tt, 60*zR(2,:), '-.', 'Color', cA);
yline(a, [60*pr.rotorRateAcc, -60*pr.rotorRateDec], '--y');
ylabel(a, '[RPM/s]');   title(a, sprintf('앞 로터 변화율 (+%.0f / -%.0f)', 60*pr.rotorRateAcc, 60*pr.rotorRateDec), 'Color', 'w');
a = nextAx(tl, tV, tEnd);   plot(a, tt, 60*so.u(2,:), 'w');   plot(a, tt, 60*so.z(3,:), '-.', 'Color', cA);
yline(a, 60*pr.nMax, '--y');   yline(a, 60*p.rotor.nMax, ':y');
ylabel(a, '[RPM]');   title(a, '뒤 로터', 'Color', 'w');
a = nextAx(tl, tV, tEnd);   plot(a, tmd, rate(60*so.u(2,:)), 'w');   plot(a, tt, 60*zR(3,:), '-.', 'Color', cA);
yline(a, [60*pr.rotorRateAcc, -60*pr.rotorRateDec], '--y');
ylabel(a, '[RPM/s]');   title(a, '뒤 로터 변화율', 'Color', 'w');
a = nextAx(tl, tV, tEnd);   plot(a, tt, rad2deg(so.u(4,:)), 'w');   plot(a, tt, rad2deg(so.z(4,:)), '-.', 'Color', cA);
yline(a, rad2deg(pr.elevMax)*[-1 1], '--y');
ylabel(a, '[deg]');   xlabel(a, '시간 [s]');   title(a, sprintf('엘리베이터 (+-%.0f)', rad2deg(pr.elevMax)), 'Color', 'w');
a = nextAx(tl, tV, tEnd);   plot(a, tmd, rate(rad2deg(so.u(4,:))), 'w');   plot(a, tt, rad2deg(zR(4,:)), '-.', 'Color', cA);
yline(a, rad2deg(pr.elevRate)*[-1 1], '--y');
ylabel(a, '[deg/s]');   xlabel(a, '시간 [s]');   title(a, sprintf('엘리베이터 변화율 (+-%.0f)', rad2deg(pr.elevRate)), 'Color', 'w');
title(tl, [ttlT '   흰 = 명령, 하늘색 점쇄선 = 실제 구동기'], 'Color', 'w');

%% ---- 그림 5 : 로터 · 기류 제약 -------------------------------------------------------
[PF, PR] = rotorPowerG(u, w, q, so.z(1,:), so.z(2,:), so.z(3,:), p);
f5 = blackFig([nm ' | 5 로터 · 기류 제약'], [120 40 1500 900]);
tl = tiledlayout(f5, 3, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
a = nextAx(tl, tV, tEnd);   plot(a, tt, Jf, 'w');   plot(a, tt, Jr, '-.', 'Color', cP);   yline(a, cst.JD, '--y');
ylim(a, [0, 1.3*cst.JD]);   ylabel(a, '[m/rev]');
title(a, sprintf('전진비 (흰 앞, 분홍 뒤, 한계 %.3f, 뒤는 %.0f RPM 아래에서 풀림)', cst.JD, 60*cst.nGate), 'Color', 'w');
a = nextAx(tl, tV, tEnd);   plot(a, tt, GG(iAdv(1),:), 'w');   plot(a, tt, GG(iAdv(2),:), '-.', 'Color', cP);   yline(a, 0, '--y');
ylabel(a, '제약 값');   title(a, '전진비 제약 값 (0 이하 = 만족, 흰 앞, 분홍 뒤)', 'Color', 'w');
a = nextAx(tl, tV, tEnd);   plot(a, tt, GG(iVrs(1),:), 'w');   plot(a, tt, GG(iVrs(2),:), '-.', 'Color', cP);   yline(a, 0, '--y');
ylabel(a, '제약 값');   title(a, sprintf('VRS 제약 값 (하강 <= %.2f v_h, 0 이하 = 만족)', cst.vrsDescent), 'Color', 'w');
a = nextAx(tl, tV, tEnd);
if isBack
    plot(a, tt, GG(iSink,:), 'w');   yline(a, 0, '--y');
    ylabel(a, '제약 값');   title(a, '착륙 하강률 제약 값 (0 이하 = 만족)', 'Color', 'w');
else
    plot(a, tt, aG, 'w');   ylabel(a, '[g]');   title(a, '가속도 크기 (중력 배수)', 'Color', 'w');
end
a = nextAx(tl, tV, tEnd);   plot(a, tt, Tf, 'w');   plot(a, tt, Tr, '-.', 'Color', cP);   yline(a, p.geom.mass*p.aero.g, ':', 'Color', cG);
ylabel(a, '[N]');   xlabel(a, '시간 [s]');   title(a, '추력 (흰 앞 쌍, 분홍 뒤 쌍, 점선 = 무게)', 'Color', 'w');
a = nextAx(tl, tV, tEnd);   plot(a, tt, PF, 'w');   plot(a, tt, PR, '-.', 'Color', cP);   plot(a, tt, PF + PR, 'Color', cA);
ylabel(a, '[W]');   xlabel(a, '시간 [s]');   title(a, '축 동력 (흰 앞, 분홍 뒤, 하늘색 합)', 'Color', 'w');
title(tl, ttlT, 'Color', 'w');

%% ---- 그림 6 : 틸트 vs 속력 -----------------------------------------------------------
ds  = designSpecG();
Cf  = fullfile(cap, 'Params', ds.plan.corridor.file);
if isBack, Cf = fullfile(cap, 'Params', ds.plan.corridor.fileBack); end   % 역천이 = 감속만 요구하는 코리도어
sT  = fieldOr(so, 'tiltTabSpeed');
if isempty(sT), sT = 'horizontal'; end
vTab = TiltScheduleSpeed(u, w, th, sT);
f6 = blackFig([nm ' | 6 틸트 vs 속력'], [140 40 1000 640]);
a  = axes(f6);   styl(a);   hold(a, 'on');
hh6 = gobjects(0);   ll6 = {};
if isfile(Cf)
    Cc = load(Cf, 'C');   Cc = Cc.C;
    hh6(end+1) = fill(a, [Cc.V, fliplr(Cc.V)], rad2deg([Cc.tiltLo, fliplr(Cc.tiltHi)]), [.3 .3 .3], 'EdgeColor', 'none');
    ll6{end+1} = '견고 코리도어 (수평 비행 기준)';
end
hh6(end+1) = plot(a, vTab, rad2deg(so.z(1,:)), '-', 'Color', cA, 'LineWidth', 1.2);
hh6(end+1) = plot(a, vTab, rad2deg(so.u(3,:)), '.-w', 'MarkerSize', 10);
hh6(end+1) = plot(a, vTab(iG), rad2deg(so.u(3,iG)), 's', 'Color', 'w', 'MarkerFaceColor', 'w', 'MarkerSize', 8);
ll6 = [ll6, {'실제 틸트', '틸트 명령 (노드)', '관문 노드'}];
for tk = 5*ceil(tG/5):5:floor(tEnd)
    [~, k] = min(abs(tt - tk));
    text(a, vTab(k) + 0.25, rad2deg(so.u(3,k)) - 2.5, sprintf('%d s', tk), 'Color', [.85 .85 .85], ...
         'FontName', 'Malgun Gothic', 'FontSize', 8);
end
xlim(a, [min(0, min(vTab)) - 0.5, max(Vcr, max(vTab)) + 0.5]);   ylim(a, [-2 95]);
xlabel(a, [ifElse(strcmp(sT, 'horizontal'), '수평 속력', '대기속력 크기'), ' [m/s]']);
ylabel(a, '틸트 [deg]');
title(a, {ttl, '틸트 vs 속력 (흰 점 = 노드 틸트 명령, 하늘색 = 실제 틸트, 회색 면 = 코리도어)'}, 'Color', 'w');
legend(a, hh6, ll6, 'TextColor', 'w', 'Color', [.15 .15 .15], 'Location', 'southeast', 'FontName', 'Malgun Gothic');

%% ---- 명령 창 요약 -----------------------------------------------------------------
[um, ku] = max(use);
fprintf('\n제약 최대값 (0 이하 = 만족) : 전진비 앞 %.3g 뒤 %.3g, VRS 앞 %.3g 뒤 %.3g', ...
        max(GG(iAdv(1),:)), max(GG(iAdv(2),:)), max(GG(iVrs(1),:)), max(GG(iVrs(2),:)));
if isBack, fprintf(', 하강률 %.3g', max(GG(iSink,:))); end
fprintf('\n받음각 사용률 최대 %.3f (t %.2f s, 속력 %.2f m/s, 받음각 %.2f deg)\n', um, tq(ku), Va(ku), rad2deg(al(ku)));
fprintf('대기 속력 최대 %.2f m/s, 수직 속도 %.2f ~ %.2f m/s, 관문 수직 속도 %.2f m/s\n', max(Vs), min(hd), max(hd), hd(iG));
fprintf('수평 가속도 %.2f ~ %.2f, 수직 가속도 %.2f ~ %.2f m/s^2, 가속도 크기 최대 %.2f g\n', min(xdd), max(xdd), min(hdd), max(hdd), max(aG));
fprintf('계획 에너지 (축 동력 적분) %.0f J\n', trapz(tt, max(PF, 0) + max(PR, 0)));
end

%% ======================================================================
function f = findSolution(f, dirs)
[~, ~, ex] = fileparts(f);
if isempty(ex), f = [f '.mat']; end
if isfile(f), return, end
for k = 1:numel(dirs)
    c = fullfile(dirs{k}, f);
    if isfile(c), f = c;   return, end
end
error('Solution_log:file', '해 파일 없음 : %s (찾은 곳 : Transition\\Results, BackTransition\\Results)', f);
end

function printLog(fd, nm)
logF = fullfile(fd, [nm '_log.txt']);
if ~isfile(logF), logF = fullfile(fd, [nm '.txt']); end
fprintf('\n===== %s =====\n', nm);
if ~isfile(logF), fprintf('기록 파일 없음\n');   return, end
L  = readlines(logF, 'Encoding', 'UTF-8');
iS = find(startsWith(L, 'summary'), 1, 'last');
if isempty(iS), iS = max(numel(L) - 12, 1); else, iS = max(iS - 1, 1); end
fprintf('기록 요약 (%s)\n', logF);
fprintf('  %s\n', L(iS:end));
end

function [nmS, cS] = segInfo(isBack, nSeg)
cS  = lines(max(nSeg, 1));   nmS = compose('조각 %d', 1:nSeg);
if isBack && nSeg == 3
    nmS = {'천이 조각 1', '천이 조각 2', '착륙 수직 조각'};    cS = [1 .85 .2; .3 .8 1; .75 .75 .75];
elseif isBack && nSeg == 2
    nmS = {'조각 1', '조각 2 (착륙 포함)'};                  cS = [1 .85 .2; .3 .8 1];
elseif nSeg == 3
    nmS = {'이륙 수직 조각', '천이 조각 1', '천이 조각 2'};    cS = [.75 .75 .75; 1 .85 .2; .3 .8 1];
elseif nSeg == 2
    nmS = {'조각 1 (이륙 포함)', '조각 2'};                  cS = [1 .85 .2; .3 .8 1];
end
nmS = cellstr(nmS);
end

function v = fieldOr(s, name)
v = [];
if isfield(s, name), v = s.(name); end
end

function out = ifElse(c, a, b)
if c, out = a; else, out = b; end
end

function drawPlane(ax, X0, H0, th, tau, rF, rR, k, p)
%DRAWPLANE  기체 옆모습 (대략). 기체 축 = 앞 x · 위 z, 피치 th 만큼 돌려 (X0, H0) 에 k 배로 그림
%   tau = 앞 로터 틸트 (0 = 위, pi/2 = 앞), rF · rR = 회전수 / 최대 회전수 (추력 화살표 길이 ∝ 제곱)
gm = p.geom;   D = p.rotor.D;
R  = [cos(th) -sin(th); sin(th) cos(th)];
tr = @(P) [X0; H0] + k*R*P;
cF = [.4 .85 1];   cR = [1 .55 .75];
P = tr([0.55 -0.80; 0 0]);                       plot(ax, P(1,:), P(2,:), 'w-', 'LineWidth', 2);     % 동체
P = tr([-0.80 -0.72 -0.60; 0 0.20 0]);           plot(ax, P(1,:), P(2,:), 'w-', 'LineWidth', 1.5);   % 수직 꼬리
wx = gm.wingLE(1);   wz = -gm.wingLE(2);
P = tr([wx wx - gm.c; wz wz - 0.01]);            plot(ax, P(1,:), P(2,:), '-', 'Color', [1 .85 .2], 'LineWidth', 3);   % 날개
hF = [gm.hubF(1); -gm.hubF(2)];   dF = [sin(tau); cos(tau)];   nF = [cos(tau); -sin(tau)];   cF0 = hF + 0.06*dF;
P = tr([hF, cF0]);                               plot(ax, P(1,:), P(2,:), '-', 'Color', cF, 'LineWidth', 1.5);   % 앞 로터 기둥
P = tr([cF0 + D/2*nF, cF0 - D/2*nF]);            plot(ax, P(1,:), P(2,:), '-', 'Color', cF, 'LineWidth', 2.5);   % 앞 로터 원판
P = tr([cF0, cF0 + 1.0*rF^2*dF]);                plot(ax, P(1,:), P(2,:), '-', 'Color', cF, 'LineWidth', 1);     % 앞 추력
hR = [gm.hubR(1); -gm.hubR(2)];   cR0 = hR + [0; 0.06];
if rR < 0.05, cR = [.45 .45 .45]; end
P = tr([hR, cR0]);                               plot(ax, P(1,:), P(2,:), '-', 'Color', cR, 'LineWidth', 1.5);   % 뒤 로터 기둥
P = tr([cR0 + [D/2; 0], cR0 - [D/2; 0]]);        plot(ax, P(1,:), P(2,:), '-', 'Color', cR, 'LineWidth', 2.5);   % 뒤 로터 원판
P = tr([cR0, cR0 + [0; 1.0*rR^2]]);              plot(ax, P(1,:), P(2,:), '-', 'Color', cR, 'LineWidth', 1);     % 뒤 추력
end

function f = blackFig(name, pos)
f = figure('Name', name, 'NumberTitle', 'off', 'Color', 'k', 'Position', pos);
end

function a = nextAx(tl, tV, tEnd)
a = nexttile(tl);   styl(a);   hold(a, 'on');
xline(a, tV, 'Color', [.45 .45 .45]);
xlim(a, [0 tEnd]);
end

function styl(a)
set(a, 'Color', 'k', 'XColor', 'w', 'YColor', 'w', 'GridColor', [.5 .5 .5], 'FontName', 'Malgun Gothic');
grid(a, 'on');
end
