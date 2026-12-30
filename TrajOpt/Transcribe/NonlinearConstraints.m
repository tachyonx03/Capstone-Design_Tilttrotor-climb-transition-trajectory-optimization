function [c, ceq, GC, GCeq] = NonlinearConstraints(V, P)
%NONLINEARCONSTRAINTS  FMINCON 의 비선형 제약 (nonlcon) : 계획의 비선형 줄 전부와 기울기.
%   [c, ceq, GC, GCeq] = NONLINEARCONSTRAINTS(V, P)
%     V  decision vector, PHYSICAL units
%     P  problem; P.terminalRows = @(E, P, wantJac) the problem's own
%        terminal rows (they differ between forward and back)
%   ceq  equations of motion (HSDEFECTSG), then the curve-follow rows
%        (CURVEFOLLOWCONSTRAINT : P'(s) s_d = ground velocity, 2026-11-06),
%        (P.curveSkip 의 줄 = 고정 노드의 상수 줄은 뺌),
%        then 틸트 = 표(대기속력) 줄 (TILTSCHEDULECONSTRAINT, P.L.nTab > 0 일 때, 띠면 부등식으로)
%   c    in this order (the 2026-10-07 optimisers' order):
%          advance ratio at the nodes, angle-of-attack hull, terminal rows,
%          extra point rows at the nodes, the same at the midpoints,
%          수직 이륙 상승률 상한 (PATHROWSG 'climb', 2026-11-07),
%          곡선 따라가기 띠 줄 (아래, 옵션일 때만),
%          표 띠 줄 (prob.tiltTabBand > 0 일 때) · 틸트 0 고정 노드의 속력 상한
%          (TILTSCHEDULECONSTRAINT, 표 있을 때만),
%          곡선 곡률 반경 하한 (CURVATURERowsG, prob.curveRmin 있을 때만 맨 끝)
%   곡선 따라가기 띠 (2026-11-07, 시험 옵션, 기본 꺼짐) :
%     prob.curveBand     [m/s] > 0 : 모든 곡선 따라가기 줄을 |오차| <= 띠 로
%     prob.curveBandVert [m/s] > 0 : 수직 구간 노드 (P.vertNodes) 의 전방 줄만 띠로
%     띠로 바뀐 줄은 등식에서 빠지고 [r - b; -r - b] <= 0 두 줄로 부등식 끝에 붙음
%   위치 통로 (2026-11-07, prob.curveTube > 0 -> P.L.nPos > 0) : 곡선 따라가기 속도 줄을 빼고
%     POSITIONTUBEG 의 위치 적분 등식 (운동방정식 뒤) + 통로 부등식 (맨 끝) 으로 바꿈
%   GC, GCeq are nTot x rows, physical variables.
%   자유 T (2026-11-07, P.L.T > 0) : 구간 시간 = TIMEGRIDG.  T 는 한 칸이라 T 열은 손 미분 대신
%     T +- dT 로 줄 전체를 두 번 더 계산한 중앙 차분 (노드 야코비안 비용의 몇 % 수준)
wantJac = nargout > 2;
iT = P.L.T;
if iT == 0
    if wantJac
        [c, ceq, GC, GCeq] = rowsAt(V, P, true);
    else
        [c, ceq] = rowsAt(V, P, false);
    end
    return
end
if ~wantJac
    [c, ceq] = rowsAt(V, timeGridG(V, P), false);
    return
end
[c, ceq, GC, GCeq] = rowsAt(V, timeGridG(V, P), true);
dT = 1e-4;                                       % [s]
Vp = V;   Vp(iT) = V(iT) + dT;
Vm = V;   Vm(iT) = V(iT) - dT;
[cp, ep] = rowsAt(Vp, timeGridG(Vp, P), false);
[cm, em] = rowsAt(Vm, timeGridG(Vm, P), false);
nT = size(GC, 1);
GC   = GC   + sparse(iT, 1:numel(c),   (cp - cm).'/(2*dT), nT, numel(c));
GCeq = GCeq + sparse(iT, 1:numel(ceq), (ep - em).'/(2*dT), nT, numel(ceq));
end

%% ------------------------------------------------------------------------
function [c, ceq, GC, GCeq] = rowsAt(V, P, wantJac)
%ROWSAT  주어진 구간 시간 P.dtk 에서 모든 줄 (T 열 없음).
GC = [];   GCeq = [];
E = evalPointsG(V, P, wantJac);
[ceq1, GE1] = hsDefectsG(E, P, wantJac);
if isfield(P.L, 'nPos') && P.L.nPos > 0
    % 위치 통로 (2026-11-07) : 곡선 따라가기 속도 줄 대신 위치 적분 등식 + 통로 부등식 (맨 끝)
    [ceq2, cB, GE2, GB] = positionTubeG(E, P, wantJac);
    ceq = [ceq1; ceq2];
    if wantJac, GCeq = [GE1, GE2]; end
    iW = 0;   if isfield(P.L, 'tubeW'), iW = P.L.tubeW; end
    if iW > 0                                    % 통로 폭 변수 (2026-11-08) : (d^2 - b^2)/(2b) -> (d^2 - w^2)/(2b)
        b = P.prob.curveTube;   w = V(iW);
        cB = cB + (b^2 - w^2)/(2*b);
        if wantJac, GB(iW, :) = GB(iW, :) - w/b; end
    end
else
    [ceq2, GE2] = CurveFollowConstraint(E, P, wantJac);
    bnd = curveBandRows(P, numel(ceq2));
    isB = bnd > 0;
    isE = ~isB;                                  % 등식으로 남는 줄. P.curveSkip = 상수 줄 (고정 노드), 뺌
    if isfield(P, 'curveSkip'), isE(P.curveSkip) = false; end
    ceq = [ceq1; ceq2(isE)];
    cB  = [ceq2(isB) - bnd(isB); -ceq2(isB) - bnd(isB)];
    if wantJac
        GCeq = [GE1, GE2(:, isE)];
        GB   = [GE2(:, isB), -GE2(:, isB)];
    end
end
cT = zeros(0, 1);   GT = sparse(P.L.nTot, 0);
if isfield(P.tiltTab, 'mode') && strcmpi(P.tiltTab.mode, 'free')   % 표 없이 : 코리도어 봉투 · 기울기 (부등식만)
    [cT, GT] = TiltFreeConstraint(V, P, wantJac);
    if ~wantJac, GT = sparse(P.L.nTot, 0); end
elseif isfield(P.L, 'nTab') && P.L.nTab > 0            % 틸트 = 표(대기속력), 등식 맨 끝 · 부등식 맨 끝
    [ceq3, GE3, cT, GT] = TiltScheduleConstraint(V, P, wantJac);
    ceq = [ceq; ceq3];
    if wantJac, GCeq = [GCeq, GE3]; end
end
[c1, G1] = pathRowsG(E, P, 'nodePath', wantJac);
[c2, G2] = pathRowsG(E, P, 'hull', wantJac);
[c3, G3] = P.terminalRows(E, P, wantJac);
[c4, G4] = pathRowsG(E, P, 'washNode', wantJac);
[c5, G5] = pathRowsG(E, P, 'washMid', wantJac);
[c6, G6] = pathRowsG(E, P, 'climb', wantJac);
[c7, G7] = curvatureRowsG(E, P, wantJac);
[c8, G8] = SpeedShapeConstraint(E, P, wantJac);   % 대기속력 단조 · 저크 (2026-11-26, 옵션일 때만, 맨 끝)
c = [c1; c2; c3; c4; c5; c6; cB; cT; c7; c8];
if wantJac
    GC = [G1, G2, G3, G4, G5, G6, GB, GT, G7, G8];
end
end

%% ------------------------------------------------------------------------
function b = curveBandRows(P, nRow)
%CURVEBANDROWS  곡선 따라가기 줄마다 띠 폭 [줄 단위 = m/s ÷ 순항 속도], 0 = 등식 그대로.
%   줄 순서 = CURVEFOLLOWCONSTRAINT : 점마다 [전방; 고도], 노드 1 ~ N 먼저
b = zeros(nRow, 1);
prob = P.prob;   sc = P.cst.sInflow;
if isfield(prob, 'curveBand') && ~isempty(prob.curveBand) && prob.curveBand > 0
    b(:) = prob.curveBand / sc;
end
if isfield(prob, 'curveBandVert') && ~isempty(prob.curveBandVert) && prob.curveBandVert > 0 ...
        && isfield(P, 'vertNodes') && ~isempty(P.vertNodes)
    r = 2*(P.vertNodes(:) - 1) + 1;                    % 수직 구간 노드의 전방 줄
    r = r(r <= nRow);
    b(r) = max(b(r), prob.curveBandVert / sc);
end
end
