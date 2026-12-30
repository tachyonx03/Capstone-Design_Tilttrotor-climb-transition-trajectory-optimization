function A = gradientAuditG(fun, x0, err, isConstraint, nTop, lb, ub)
%GRADIENTAUDITG  Where the gradient check disagreed, and whether it is the code.
%
%   A = GRADIENTAUDITG(fun, x0, err, isConstraint, nTop, lb, ub)
%
%   WHY (2026-10-08).  CHECKGRADIENTS returns pass / fail at a 1e-6 relative
%   tolerance with ONE default step.  The optimisers kept only that verdict,
%   so a failed check could not be traced to a row or a variable, and the
%   two possible causes could not be told apart (MathWorks lists both):
%     a wrong analytic derivative   - the difference quotient converges to a
%                                     DIFFERENT number as the step shrinks
%     a finite-difference error     - it converges to the analytic number
%   Measured on the back transition (2026-10-08): the five worst entries
%   (5.9e-4 at a hovering u of 0.003 m/s, 8.9e-5 at 3.9 m/s) all converged to
%   1e-8 .. 1e-10 at steps 1e-7 .. 1e-6 - the default step was too coarse.
%
%   BOUNDS (2026-11-07, BOUNDEDGRADCHECK 와 같은 규칙).  lb / ub 를 주면 칸마다
%   움직일 공간을 보고 차분을 고름 : 양쪽 공간 = 중앙, 한쪽만 2e 이상 = 안쪽 2 차
%   한쪽 차분, 공간 없음 = 그 간격은 건너뜀.  안 주면 범위 없음 (옛 동작 = 중앙).
%
%   Inputs
%     fun           the handle the check was given (nonlinear constraint
%                   [c,ceq,GC,GCeq] or objective [f,g])
%     x0            the point (same scaling as fun)
%     err           second output of BOUNDEDGRADCHECK / CHECKGRADIENTS
%     isConstraint  true for the constraint handle
%     nTop          entries per block to audit (default 5)
%     lb, ub        bounds in the same scaling (default -Inf / Inf)
%
%   Output  A  struct array, one per audited entry, worst first per block:
%     block 'Inequality' / 'Equality' / 'Objective', relDiff (the check),
%     var, row, analytic, fd (at the best step), minRelDiff, bestStep,
%     method (0 central, 1 forward, -1 backward at the best step; a one-sided best
%     where the central one did not converge = the function's second derivative
%     breaks there, e.g. a node s exactly on a curve knot - not a code error),
%     converged = minRelDiff < 1e-5 over steps 1e-5, 1e-6, 1e-7 (x max(1,|x|)).
%   An entry that does NOT converge is a suspect derivative, not noise.
if nargin < 5 || isempty(nTop), nTop = 5; end
if nargin < 6 || isempty(lb), lb = -Inf(size(x0)); end
if nargin < 7 || isempty(ub), ub =  Inf(size(x0)); end
A = struct('block',{},'relDiff',{},'var',{},'row',{},'analytic',{},'fd',{}, ...
           'minRelDiff',{},'bestStep',{},'method',{},'converged',{});
if isConstraint, blocks = {'Inequality','Equality'}; else, blocks = {'Objective'}; end
steps = [1e-5 1e-6 1e-7];
for b = 1:numel(blocks)
    name = blocks{b};
    if ~isfield(err, name) || isempty(err.(name)), continue, end
    E = abs(full(err.(name)));   E(~isfinite(E)) = 0;
    E = reshape(E, numel(x0), []);            % variables x rows (rows = 1 for the objective)
    [v, idx] = sort(E(:), 'descend');
    for k = 1:min(nTop, nnz(v))
        [j, r] = ind2sub(size(E), idx(k));
        a  = analyticEntry(fun, x0, j, r, name, isConstraint);
        v0 = [];
        best = Inf;   fdBest = NaN;   hBest = NaN;   mBest = NaN;
        for h = steps
            e  = h * max(1, abs(x0(j)));
            up = ub(j) - x0(j);   dn = x0(j) - lb(j);
            if up >= e && dn >= e
                m  = 0;
                fd = (valueEntry(fun, shift(x0, j, e), r, name, isConstraint) - ...
                      valueEntry(fun, shift(x0, j, -e), r, name, isConstraint)) / (2*e);
            elseif up >= 2*e || dn >= 2*e
                if isempty(v0), v0 = valueEntry(fun, x0, r, name, isConstraint); end
                m  = 1;   if up < 2*e, m = -1; end            % 안쪽 방향
                s  = m * e;
                fd = m * (-3*v0 + 4*valueEntry(fun, shift(x0, j, s), r, name, isConstraint) ...
                          - valueEntry(fun, shift(x0, j, 2*s), r, name, isConstraint)) / (2*e);
            else
                continue                                   % 이 간격으로는 움직일 공간 없음
            end
            d  = abs(fd - a) / max(1, abs(a));
            if d < best, best = d;  fdBest = fd;  hBest = h;  mBest = m; end
        end
        % 중앙 차분이 안 맞으면 양쪽 한쪽 차분도 (2026-11-07) : 곡선 매듭처럼 그 점에서
        % 2 차 미분이 끊기는 곳은 중앙 차분 오차가 간격에 비례해서만 줄어듦 (관문 매듭
        % kappa 에 노드 s 가 딱 붙은 출발값에서 확인). 한쪽이 맞으면 코드 오류 아님 -> method ±1
        if best >= 1e-5
            if isempty(v0), v0 = valueEntry(fun, x0, r, name, isConstraint); end
            for h = steps
                e = h * max(1, abs(x0(j)));
                for m = [1 -1]
                    room = ub(j) - x0(j);   if m < 0, room = x0(j) - lb(j); end
                    if room < 2*e, continue, end
                    s  = m * e;
                    fd = m * (-3*v0 + 4*valueEntry(fun, shift(x0, j, s), r, name, isConstraint) ...
                              - valueEntry(fun, shift(x0, j, 2*s), r, name, isConstraint)) / (2*e);
                    d  = abs(fd - a) / max(1, abs(a));
                    if d < best, best = d;  fdBest = fd;  hBest = h;  mBest = m; end
                end
            end
        end
        A(end+1) = struct('block', name, 'relDiff', v(k), 'var', j, 'row', r, ...
            'analytic', a, 'fd', fdBest, 'minRelDiff', best, 'bestStep', hBest, ...
            'method', mBest, 'converged', best < 1e-5); %#ok<AGROW>
    end
end
end

function x = shift(x, j, dx)
x(j) = x(j) + dx;
end

function a = analyticEntry(fun, x, j, r, name, isConstraint)
if isConstraint
    [~, ~, GC, GCeq] = fun(x);
    if strcmp(name, 'Inequality'), a = full(GC(j, r)); else, a = full(GCeq(j, r)); end
else
    [~, g] = fun(x);   a = g(j);
end
end

function v = valueEntry(fun, x, r, name, isConstraint)
if isConstraint
    [c, ceq] = fun(x);
    if strcmp(name, 'Inequality'), v = c(r); else, v = ceq(r); end
else
    v = fun(x);
end
end
