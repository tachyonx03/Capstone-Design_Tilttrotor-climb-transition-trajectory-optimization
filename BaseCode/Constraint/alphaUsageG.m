function u = alphaUsageG(alpha, V, p, part, phase)
%ALPHAUSAGEG  받음각 사용률 = 받음각 / 그 속도의 허용값 (1.0 = 한계 위). 0 기준 양쪽을 각자 한계로.
%   part  '' (날개 전체, 기본) | 'wash' (후류 부분)
%   phase 'fwd' (천이, 기본) | 'back' (역천이)  -> ALPHACONSTRAINT 의 규칙 선택 (2026-11-06)
if nargin < 4, part = ''; end
if nargin < 5, phase = 'fwd'; end
[aPos, aNeg] = AlphaConstraint(V, p, part, phase);   % part 'wash': the washed part's band (2026-10-09)
u = alpha ./ aPos;
neg = alpha < 0;
if isscalar(aNeg)
    u(neg) = -alpha(neg) ./ aNeg;
else
    u(neg) = -alpha(neg) ./ aNeg(neg);
end
end
