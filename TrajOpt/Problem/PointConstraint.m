function g = PointConstraint(v, p, cst, nX)
%POINTCONSTRAINT  Everything evaluated at one point of the plan (TrajOpt, 0).
%   g = POINTCONSTRAINT(v, p, cst, nX)    (2026-11-06 : pointRowsG 에서 이름 변경)
%     v    one node block [x; z; u; a_s] (VAR_INDEX, 15) (or a midpoint with
%          its z, u and a_s filled in).  x(5) = s, x(6) = s_d (진행 위치 · 속도)
%     cst  POINTCONSTG, with the margins mA / mV set.  With cst.sinkOn also
%          cst.cp (nCp x 2 [x_e h] control points), cst.knots, cst.splineP
%          for the altitude on the map curve (S_TO_POSITION)
%   g = [ f                       nX state rates : PLANDYNAMIC, except
%                                 f(5) = s_d, f(6) = a_s (지도 기준, 2026-11-06)
%         2 advance-ratio rows    front, rear (rear released below nOffGate)
%         2 washed cone rows      only with cst.washOn (off in both transitions
%                                 since 2026-11-06, POINTCONSTG)
%         1 sink row              only with cst.sinkOn (back transition)
%         2 VRS rows ]            front pair, rear pair
%   Rows are <= 0.  The 2026-10-07 optimisers' NODEEVAL; the sink row is the
%   back file's.  PLANDYNAMIC gets x(5:6) = [s; s_d] but its forces never read
%   them (VTOLPLANT3DOFG uses x(1:4) only).
[f, a] = planDynamic(v(1:nX), v(nX+(1:4)), p);   % 명령 4 개만 (a_s = v(nX+5) 는 기체 명령 아님)
hDot   = f(5);                                % 기체 상승률 = u_b sin(theta) - w_b cos(theta)
f(5:6) = [v(6); v(nX+5)];                     % 진행 : ds/dt = s_d, d(s_d)/dt = a_s
sRear = v(9)^4 / (v(9)^4 + cst.nGate^4);
g = [ f
      (sqrt(a.vAxFront^2 + cst.vAxEps^2) - cst.JD * v(8)) / cst.sInflow
      (sqrt(a.vAxRear^2  + cst.vAxEps^2) - cst.JD * v(9)) / cst.sInflow - cst.relax*(1 - sRear) ];
if cst.washOn
    [aSP, aSN] = AlphaConstraint(a.VeqS + cst.washVback, p, 'wash', cst.phase);   % +0.5 m/s: see POINTCONSTG
    gSP = coneGateG(aSP, cst);   gSN = coneGateG(aSN, cst);   % slack only at low speed
    aSP = min((1 - cst.mA)*aSP, pi/2);   aSN = min((1 - cst.mA)*aSN, pi/2);   % alpha margin
    g  = [ g
           ( a.wS*cos(aSP) - a.uS*sin(aSP)) / cst.sInflow - cst.coneEps*gSP
           (-a.wS*cos(aSN) - a.uS*sin(aSN)) / cst.sInflow - cst.coneEps*gSN ];
end
if cst.sinkOn
    sp = cst.sink;
    if isfield(cst, 'hAct') && ~isempty(cst.hAct)
        hNow = cst.hAct;                                         % 실제 고도 (위치 통로의 위치 상태, 2026-11-08, EVALPOINTSG)
    else
        Pk   = s_to_position(v(5), cst.cp, cst.knots, cst.splineP);   % 고도 = 지도 곡선 P(s) 의 둘째 값
        hNow = Pk(2);
    end
    [vCap, gS] = sinkAllowG(hNow - sp.hGround, a.V, sp);
    g = [ g
          gS * (-hDot - sp.factor * vCap) / cst.sInflow - cst.sinkRelax * (1 - gS) ];
end
g = [ g
      vrsRows(a, p, cst) ];
if isfield(cst, 'aRateOn') && cst.aRateOn
    % 받음각 변화율 (2026-11-09, 사용자 결정) : |u dw/dt - w du/dt| / (V^2 + Vg^2) <= aRateMax.
    %   Vg 때문에 속력 0 근처에서 나눗셈이 안전하고 제약이 저절로 풀림. VRS 줄 뒤에 붙임 (앞 줄 번호 안 바뀜)
    rateNow = (v(1)*f(2) - v(2)*f(1)) / (v(1)^2 + v(2)^2 + cst.aRateVg^2);
    g = [ g
          rateNow / cst.aRateMax - 1
         -rateNow / cst.aRateMax - 1 ];
end

if isfield(cst, 'speedRate') && ~isempty(cst.speedRate)
    % 속력 변화율 상한 : dV/dt <= aMax (aMax < 0 = 최소 감속).  속력 Vlo ~ Vhi 에서 켜지고,
    %   Vtop · Voff 가 있으면 Vtop ~ Voff 에서 다시 꺼짐.  speed 'horizontal' = 수평 속력, 없으면 대기속력 크기
    sr = cst.speedRate;
    if isfield(sr, 'speed') && strcmpi(sr.speed, 'horizontal')
        cth = cos(v(4));   sth = sin(v(4));
        Va    = v(1)*cth + v(2)*sth;
        VaDot = f(1)*cth + f(2)*sth + (-v(1)*sth + v(2)*cth)*v(3);
    else
        Va    = hypot(v(1), v(2));
        VaDot = (v(1)*f(1) + v(2)*f(2)) / sqrt(Va^2 + cst.vAxEps^2);   % 무풍
    end
    blend = min(max((Va - sr.Vlo)/(sr.Vhi - sr.Vlo), 0), 1);
    blend = blend^2 * (3 - 2*blend);
    if isfield(sr, 'Voff') && ~isempty(sr.Voff)
        bTop  = min(max((Va - sr.Vtop)/(sr.Voff - sr.Vtop), 0), 1);
        blend = blend * (1 - bTop^2 * (3 - 2*bTop));
    end
    g = [g;
         blend*(VaDot - sr.aMax)/sr.aScale - (1 - blend)];
    if isfield(sr, 'aMin') && ~isempty(sr.aMin)       % dV/dt >= aMin (최대 감속).  VtopMin · VoffMin 이 있으면 그 위에서 꺼짐
        bMin = blend;
        if isfield(sr, 'VoffMin') && ~isempty(sr.VoffMin)
            bMin = min(max((Va - sr.Vlo)/(sr.Vhi - sr.Vlo), 0), 1);   bMin = bMin^2 * (3 - 2*bMin);
            bT   = min(max((Va - sr.VtopMin)/(sr.VoffMin - sr.VtopMin), 0), 1);
            bMin = bMin * (1 - bT^2 * (3 - 2*bT));
        end
        g = [g;
             bMin*(sr.aMin - VaDot)/sr.aScale - (1 - bMin)];
    end
    if isfield(sr, 'aHi') && ~isempty(sr.aHi)         % 고속 최대 감속 : 속력 VfullHi 이상에서 dV/dt (+ 하강 몫) >= aHi, VonHi ~ VfullHi 에서 켜짐
        bH = min(max((Va - sr.VonHi)/(sr.VfullHi - sr.VonHi), 0), 1);   bH = bH^2 * (3 - 2*bH);
        aNow = VaDot;
        if isfield(sr, 'hiDescent') && sr.hiDescent, aNow = VaDot + p.aero.g*hDot/max(Va, 1); end   % 하강 몫 = g x 상승률 / 속력
        g = [g;
             bH*(sr.aHi - aNow)/sr.aScale - (1 - bH)];
    end
end
if isfield(cst, 'riseMax') && ~isempty(cst.riseMax)   % 상승률 상한 [m/s] : 역천이 상승 금지
    g = [g; (hDot - cst.riseMax) / cst.sInflow];
end

end

%% ------------------------------------------------------------------------
function r = vrsRows(a, p, cst)
%VRSROWS  sink - 0.28 (1 - mV) v_h <= 0 per rotor pair, gated by thrust
%   share and edgewise ratio; relaxed by vrsRelax where the gate is off.
Teach = [a.Tf; a.Tr] ./ cst.vrsCnt;
vh    = sqrt(max(Teach, 1e-6*cst.vrsShare) / (2 * p.aero.rho * cst.vrsArea));
sink  = -[a.vAxFront; a.vAxRear];
eR    = sqrt([a.vInFront; a.vInRear].^2 + cst.vAxEps^2) ./ vh;
sm    = @(x) min(max(x, 0), 1).^2 .* (3 - 2*min(max(x, 0), 1));
gT    = sm((Teach ./ cst.vrsShare - cst.vrsThrustLo*cst.vrsThrust) / ((1 - cst.vrsThrustLo)*cst.vrsThrust));
gE    = 1 - sm((eR - cst.vrsEdge - cst.vrsEdgeOff) / cst.vrsEdgeWidth);   % numbers: OPTIMIZATION_PARAM
gg    = gT .* gE;
r     = gg .* (sink - cst.vrsDescent * (1 - cst.mV) * vh) / cst.sInflow ...   % (1 - mV): vrs margin
        - cst.vrsRelax * (1 - gg);
end
