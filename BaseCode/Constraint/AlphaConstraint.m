function [aAllow, aAllowNeg] = AlphaConstraint(V, p, part, phase)
%ALPHACONSTRAINT  속도에 따른 받음각 허용값.  [rad]
%
%   [aAllow, aAllowNeg] = AlphaConstraint(V, p)                 천이, 날개 전체
%   [aAllow, aAllowNeg] = AlphaConstraint(V, p, part)           part = '' | 'wash'
%   [aAllow, aAllowNeg] = AlphaConstraint(V, p, part, phase)    phase = 'fwd' (기본) | 'back'
%
%   받음각 <= aAllow (양의 쪽), 받음각 >= -aAllowNeg (음의 쪽). 둘 다 양수 각도로 돌려줌.
%   V 는 스칼라 또는 배열.  받음각 허용값을 정하는 곳은 이 함수 하나뿐 :
%   B 최적화 (pathRowsG · PointConstraint · back_transition_problem), 판정기
%   (checkTrajectoryG · checkBackTrajectoryG, alphaUsageG 경유), 재생 (runSim3DOFG),
%   그림이 전부 이 함수를 부름 -> 계획 · 판정 · 그림이 같은 자로 잼.
%
%   2026-11-06 : alphaAllowG 에서 이름 변경 + 천이 규칙 분리 (원본 = Backup/20261106_AlphaConstraint/).
%
%   규칙 (숫자는 vtolParamsGravityG 의 p.aero)
%
%   1) 날개 전체 (part '', 천이 'fwd' · 역천이 'back' 둘 다)   요구사항 "실속 X"
%        V <= alphaFwdV(1) (3 m/s)       alphaAllowLow (pi) : 제한 없음 (수직 이륙 · 관문 직후)
%        V >= alphaFwdV(2) (4.0 m/s)     +alphaClip (+10 deg, 실속각 12 deg 에서 2 deg 여유)
%                                        -alphaWingNeg (-4 deg, 음의 받음각 공력 자료 범위)
%        그 사이                          smoothstep (한 번 미분 가능 -> 기울기 쓰는 최적화에 그대로 사용)
%      4.0 m/s = 실속 속도 13.5 m/s 에서 날개 최대 양력이 무게의 8.8 % 가 되는 속도.
%      설계 선택이지 검증된 안전 경계가 아님. 그 아래에서 로터가 버티는지는 따로 확인 (추력 · 피치 모멘트 여유).
%      alphaWingNeg 가 없는 p (옛 해) 는 alphaClipNeg 사용.
%
%   2) 후류 부분 (part 'wash') : 2026-10-09 규칙 그대로 (계획 행 · 판정에서는 안 씀)
%      2026-11-06 : 천이 · 역천이 모두 후류 부분 받음각 행 없음 (POINTCONSTG), 판정은 보고만
%      (CHECKTRAJECTORYG · CHECKBACKTRAJECTORYG, WASHRESERVEG).  남은 호출 = 역천이 출발 궤적
%      (BACK_TRANSITION_PROBLEM 의 hinge) 과 옛 분석 스크립트.  값은 이전과 같음.
%        V >= Vg(2)      +alphaClip / -alphaClipNeg
%        V <= Vg(1)      alphaAllowMid (30 deg, 실속 허용) -> alphaAllowVopen 아래에서 alphaAllowLow 로 열림
%        Vg = alphaAllowV ([6 8], 날개 전체) 또는 alphaAllowVwash ([10 14], 후류 부분)
%      alphaAllowMid 가 없는 p 는 두 단계 (Vg 아래 = alphaAllowLow) - 옛 동작.
%      후류 부분은 등가 속도 VeqS 로 판정 (그 부분의 실제 유속이 아님, 면적까지 반영한 하중 비교용).
%      11-06 결정 : 후류 쪽 규칙은 이번에 조이지 않고 비교용으로 유지, 받음각 · 힘 · 모멘트를 따로 기록.
%
%   alphaClip / alphaClipNeg : V1 플랜트는 전범위 공력표 (p.aero.lonTab) 를 써서 이 두 값으로
%   받음각을 자르지 않음 (vtolPlant3DOFG 204 ~ 224 줄) -> V1 에서는 허용값 역할만 함.
%
%   alphaAllowLow 가 90 이 아니라 180 deg 인 이유 : 이륙 직후 u 가 0 인 채로 가라앉으면
%   atan2 가 V = 0.004 m/s 에서 받음각 90 deg 를 냄 -> 90 deg 허용이면 정확히 한계 위.
%
%   See also ALPHAUSAGEG, VTOLPARAMSGRAVITYG, POINTCONSTG.

if nargin < 3 || isempty(part),  part  = '';    end
if nargin < 4 || isempty(phase), phase = 'fwd'; end
isWash = strcmpi(part, 'wash');
if ~any(strcmpi(phase, {'fwd', 'back'}))
    error('AlphaConstraint:phase', 'phase 는 ''fwd'' 또는 ''back'' (받은 값 : %s)', phase);
end

aHi    = p.aero.alphaClip;
aHiNeg = aHi;
if isfield(p.aero, 'alphaClipNeg'), aHiNeg = p.aero.alphaClipNeg; end
aLow   = p.aero.alphaAllowLow;

%% 1) 날개 전체 (천이 · 역천이) : 두 단계 (제한 없음 -> +10 / -4 deg)
if ~isWash
    Vf = fwdBand(p);
    t  = min(max((V - Vf(1)) / (Vf(2) - Vf(1)), 0), 1);
    s  = t.^2 .* (3 - 2*t);
    aAllow = aHi + (aLow - aHi) .* (1 - s);
    if nargout > 1
        aWN = aHiNeg;
        if isfield(p.aero, 'alphaWingNeg'), aWN = p.aero.alphaWingNeg; end
        aAllowNeg = aWN + (aLow - aWN) .* (1 - s);
    end
    return
end

%% 2) 후류 부분 : 2026-10-09 규칙 그대로 (옛 alphaAllowG 와 같은 계산 순서)
Vg = p.aero.alphaAllowV;
if isfield(p.aero, 'alphaAllowVwash')
    Vg = p.aero.alphaAllowVwash;
end

if isfield(p.aero, 'alphaAllowMid')
    Vo   = p.aero.alphaAllowVopen;
    to   = min(max((V - Vo(1)) / (Vo(2) - Vo(1)), 0), 1);
    so   = to.^2 .* (3 - 2*to);
    aBelow = p.aero.alphaAllowMid + (aLow - p.aero.alphaAllowMid) .* (1 - so);
else
    aBelow = aLow;
end

t      = min(max((V - Vg(1)) / (Vg(2) - Vg(1)), 0), 1);
s      = t.^2 .* (3 - 2*t);
aAllow = aHi + (aBelow - aHi) .* (1 - s);

if nargout > 1
    aAllowNeg = aHiNeg + (aBelow - aHiNeg) .* (1 - s);
end
end


function Vf = fwdBand(p)
%FWDBAND  천이 받음각 띠 [제한 시작 속도, 전부 걸리는 속도].
%   p 에 없으면 (옛 해의 p) 기본값 [3 4.0] 을 쓰고 한 번만 알림
%   -> 옛 해도 새 천이 규칙으로 판정됨 (옛 규칙으로 조용히 통과시키지 않음).
persistent warned
if isfield(p.aero, 'alphaFwdV')
    Vf = p.aero.alphaFwdV;
else
    Vf = [3 4.0];
    if isempty(warned)
        warning('AlphaConstraint:noFwdBand', ...
            'p.aero.alphaFwdV 없음 (옛 p) -> 천이 받음각 띠 기본값 [3 4.0] m/s 사용');
        warned = true;
    end
end
end
