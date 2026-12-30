function file = run_ipoptFixT(name, T, tag)
%RUN_IPOPTFIXT  자유 T 해 -> 천이 시간 T [s] 고정, 노드를 명령 시계에 맞추고 명령 유지 (held) 로 다시 풂. 천이용.
%   file = RUN_IPOPTFIXT(name, T, tag)   name = Transition\Results 의 해 또는 파일 경로, tag = 결과 이름 꼬리
cap = fileparts(fileparts(fileparts(mfilename('fullpath'))));   addpath(cap);   path_bridge();
if ~isfile(name), name = fullfile(cap, 'Transition', 'Results', [name '.mat']); end
W  = load(name, 'sol', 'info');
s  = W.sol;   q = W.info.prob;   Ts = W.info.p.ctrl.Ts;   T0 = s.Ttrans;   to = s.Ttakeoff;
snap = @(t) unique(round(t(:)/Ts))*Ts;
m  = snap(q.mesh(:)*(T/q.mesh(end)));   m(end) = T;
ex = struct('mesh', m, 'T', T, 'N', numel(m), 'Tfree', false, 'commandMode', 'held', 'rotorRateMode', 'gap');
for f = {'takeoff', 'settle'}
    a = q.(f{1});   if ~isfield(a, 'mesh') || isempty(a.mesh), a.mesh = linspace(0, a.T, a.n + 1); end
    a.mesh = snap(a.mesh);   a.n = numel(a.mesh) - 1;   ex.(f{1}) = a;
end
map = @(t) (t <= to).*t + (t > to & t <= to + T0).*(to + (t - to)*(T/T0)) + (t > to + T0).*(t + T - T0);
s.t = map(s.t);   s.tm = map(s.tm);   s.t(end) = to + T + ex.settle.mesh(end);
s.Ttrans = T;   s.Tplan = s.t(end);   ex.warmStart = s;
ex.startOffBound = 0;   ex.ipopt = struct('max_wall_time', 400, 'mu_init', 1e-7);
file = run_ipopt(name, 'sol', tag, ex);
end
