function [PF, PR, vAxF, vAxR] = rotorPowerG(ub, wb, q, delta, nF, nR, p)
%ROTORPOWERG  앞 · 뒤 로터 쌍의 축 기계 동력 [W], 부호 그대로 (2026-11-07, objective.md 2-1).
%   [PF, PR] = ROTORPOWERG(ub, wb, q, delta, nF, nR, p)
%     ub wb q delta nF nR  같은 크기의 배열 (노드별 계산). delta · nF · nR = 지연 뒤 실제 값
%     PF, PR  앞 쌍 · 뒤 쌍 전체 동력 = 개수 x 2 pi n Q(n, 축 바람)
%     vAxF, vAxR  축 방향 바람 [m/s] (VTOLPLANT3DOFG 와 같은 식)
%   토크 Q = ROTORTHRUSTG 그대로 (계획 모델 = quadratic). 축 기계 에너지 추정치이고 배터리 소비량 아님
%   (모터 · ESC 효율 없음). 음의 동력을 자르는 건 부르는 쪽 몫 (ENERGYCOSTG).
%   허브 팔 · 개수 규칙 = VTOLPLANT3DOFG 와 같음. 한쪽을 고치면 같이 고칠 것.
if isfield(p.geom, 'hubF')
    lxF = p.geom.hubF(1);   lzF = p.geom.hubF(2);   lxR = -p.geom.hubR(1);
else
    lxF = p.geom.lx;   lzF = p.geom.lz;   lxR = lxF;
end
if isfield(p.rotor, 'nFront')
    cntF = p.rotor.nFront;   cntR = p.rotor.nRear;
else
    cntF = 2;   cntR = 2;
end
uFront = ub + q*lzF;
wFront = wb - q*lxF;
wRear  = wb + q*lxR;
vAxF = uFront.*sin(delta) - wFront.*cos(delta);
vAxR = -wRear;
[~, QF] = rotorThrustG(nF, vAxF, p);
[~, QR] = rotorThrustG(nR, vAxR, p);
PF = cntF * 2*pi * nF .* QF;
PR = cntR * 2*pi * nR .* QR;
end
