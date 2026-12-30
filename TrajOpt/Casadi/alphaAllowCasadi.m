function [aPos, aNeg, s] = alphaAllowCasadi(V, p)
%ALPHAALLOWCASADI  받음각 허용값 (ALPHACONSTRAINT 의 날개 전체 규칙) 의 CasADi 판.  [rad]
%   s = 속력 문턱 띠에서 0 -> 1 로 켜지는 정도
Vf = p.aero.alphaFwdV;
t  = fmin(fmax((V - Vf(1))/(Vf(2) - Vf(1)), 0), 1);
s  = t^2*(3 - 2*t);
aPos = p.aero.alphaClip    + (p.aero.alphaAllowLow - p.aero.alphaClip)   *(1 - s);
aNeg = p.aero.alphaWingNeg + (p.aero.alphaAllowLow - p.aero.alphaWingNeg)*(1 - s);
end
