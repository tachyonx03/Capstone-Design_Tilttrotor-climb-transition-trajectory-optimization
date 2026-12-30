function [X, Z, U, S] = Node_StateNCmd(sol, t, p, mode)
%NODE_STATENCMD  The plan's state and commands at any times t (TrajOpt).
%   [X, Z, U] = NODE_STATENCMD(sol, t, p)
%   [X, Z, U, S] = NODE_STATENCMD(sol, t, p, mode)
%     sol   a plan (t, x, z, u; commandMode if saved; s, sd, as, cp, knots,
%           splineP for a map-curve plan)
%     t     times [s] on the plan's clock; outside the plan they are clamped
%     mode  command convention for the actuator lag, 'held' or 'continuous';
%           default sol.commandMode, else 'continuous'.  A warm start passes
%           the NEW problem's mode.
%   X  airframe states (nx x numel(t)): the cubic Hermite on each interval
%      through the node values and node rates f (PLANDYNAMIC) - the
%      Hermite-Simpson state cubic.  sol.s 가 있으면 5 · 6 줄 = 곡선 P(s)
%   Z  actuator states: the exact first-order lag from the interval's first
%      node under the command convention (COMMANDLAGCOEFG)
%   U  commands: PLANCMDG
%   S  [s; s_d] on the same cubic (rates s_d, a_s); [] without sol.s
%
%   THE ONE PLACE that knows how the plan runs between its nodes.  When the
%   representation changes (12: B-spline path), this file changes and its
%   users do not.  The arithmetic of X and Z is WARMSTARTHSG's (2026-10-09),
%   which it replaces; U is PLANCMDG, the replays' schedule (at the nodes
%   both give the node values exactly).
if nargin < 4 || isempty(mode)
    mode = 'continuous';
    if isfield(sol, 'commandMode') && ~isempty(sol.commandMode), mode = sol.commandMode; end
end
isMap = isfield(sol, 's') && ~isempty(sol.s);
nx  = size(sol.x, 1);   nz = size(sol.z, 1);
tw  = sol.t(:).';   Nw = numel(tw);
tq  = min(max(t(:).', tw(1)), tw(end));
Fw  = zeros(nx, Nw);
for i = 1:Nw
    f = planDynamic([sol.x(:,i); sol.z(:,i)], sol.u(:,i), p);
    Fw(:,i) = f(1:nx);
end
tau  = lagTauG(p);
cIdx = [3 1 2 4];                      % command driving each actuator state [tilt nF nR de]
X = zeros(nx, numel(tq));   Z = zeros(nz, numel(tq));   S = zeros(2, numel(tq));
if isMap
    sw = sol.s(:).';   sdw = sol.sd(:).';   asw = sol.as(:).';
end
for j = 1:numel(tq)
    i = find(tw <= tq(j) + 1e-12, 1, 'last');
    i = min(max(i, 1), Nw - 1);
    h = tw(i+1) - tw(i);
    s = min(max((tq(j) - tw(i)) / h, 0), 1);
    h00 = 2*s^3 - 3*s^2 + 1;   h10 = s^3 - 2*s^2 + s;
    h01 = -2*s^3 + 3*s^2;      h11 = s^3 - s^2;
    X(:,j) = h00*sol.x(:,i) + h10*h*Fw(:,i) + h01*sol.x(:,i+1) + h11*h*Fw(:,i+1);
    if isMap
        S(1,j) = h00*sw(i)  + h10*h*sdw(i) + h01*sw(i+1)  + h11*h*sdw(i+1);
        S(2,j) = h00*sdw(i) + h10*h*asw(i) + h01*sdw(i+1) + h11*h*asw(i+1);
    end
    [a, b] = commandLagCoefG(h, tau, p.ctrl.Ts, mode, s);
    Z(:,j) = a.*sol.z(:,i) + (1 - a - b).*sol.u(cIdx,i) + b.*sol.u(cIdx,i+1);
end
if isMap
    S(1,:) = min(max(S(1,:), 0), 1);   % S_TO_POSITION needs 0 <= s <= 1
    if ~(isfield(sol, 'posState') && sol.posState)
        % 위치 통로 해 (2026-11-07, sol.posState) 는 위치가 실제 상태 -> 위 에르미트 그대로
        Pq = s_to_position(S(1,:), sol.cp, sol.knots, sol.splineP);   % [xe h]
        X(5,:) = Pq(:,2).';   X(6,:) = Pq(:,1).';
    end
else
    S = [];
end
U = planCmdG(sol, tq);
end
