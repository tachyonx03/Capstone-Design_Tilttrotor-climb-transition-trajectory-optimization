function run_energyTime(k, tag)
%RUN_ENERGYTIME  에너지 + 시간 풀이 1개와 요약.  k = 나머지 벌점 배수 (원래 값 1/3 · 1 에 곱함), tag = 결과 이름 꼬리
cap = fileparts(fileparts(fileparts(mfilename('fullpath'))));   warning('off', 'all');
addpath(fullfile(cap, 'Transition', 'Optimization'), fullfile(cap, 'Transition', 'Runner'));
w = k/3;   src = 'Gravity_original_v4_ipopt_fromProfile';
f = run_ipopt(src, 'sol', tag, struct('wE', 1, 'wT', 0.2, 'wSmooth', w, 'wGeo', w, 'wVz', w, 'wTiltJerk', w, ...
    'wSlopeBand', w, 'wBand', k, 'wDev', k, 'Tfree', true, 'startOffBound', 0, 'ipopt', struct('max_wall_time', 400, 'mu_init', 1e-7)));
S = load(f, 'sol', 'info');   s = S.sol;   p = S.info.p;   x = s.x;   t = s.t;   g = s.iGate;
[PF, PR] = rotorPowerG(x(1,:), x(2,:), x(3,:), s.z(1,:), s.z(2,:), s.z(3,:), p);   P = max(PF, 0) + max(PR, 0);
vx = x(1,:).*cos(x(4,:)) + x(2,:).*sin(x(4,:));   vz = x(1,:).*sin(x(4,:)) - x(2,:).*cos(x(4,:));
c = cumtrapz(t, P);   [vu, iu] = unique(cummax(vx(g:end)));   tt = t(g:end);   cc = c(g:end) - c(g);
fprintf('\n@@ T %.3f, 이륙 %.0f, 계획 %.0f J, 최대 동력 %.0f W, 끝 x %.1f h %.2f\n', s.Ttrans, c(g), c(end), max(P), x(6,end), x(5,end));
fprintf('@@ 관문부터 Vx 4/8/12/16 도달 %s s, 에너지 %s J\n', mat2str(interp1(vu, tt(iu), [4 8 12 16]) - tt(1), 4), mat2str(round(interp1(vu, cc(iu), [4 8 12 16]))));
fprintf('@@ 피치 %.2f~%.2f, 로터 %.0f/%.0f rpm, 엘리베이터 %.2f~%.2f, ax 최대 %.2f, Vz 최대 %.2f, 틸트 속도 %.1f deg/s\n', rad2deg(min(x(4,:))), rad2deg(max(x(4,:))), ...
        60*max(s.u(1,:)), 60*max(s.u(2,:)), rad2deg(min(s.u(4,:))), rad2deg(max(s.u(4,:))), max(diff(vx)./diff(t)), max(vz), rad2deg(max(abs(diff(s.u(3,:))./diff(t)))));
[~, ~, ~, ok, r] = evalc('replayTrackedG(s, p, S.info.prob)');   fprintf('@@ LQR 재생 %d :', ok);
for i = r.items, if ~i.pass || contains(i.name, {'허용각', '제어 여유'}), fprintf(' [%s %.4g / %.4g %d]', i.name, i.value(1), i.limit(1), i.pass); end, end
fprintf('\n');
end
