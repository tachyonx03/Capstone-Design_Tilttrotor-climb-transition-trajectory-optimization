function W = washReserveG(x, u, p, capFrac)
%WASHRESERVEG  후류 눌림을 로터가 얼마나 더 버티나 (2026-11-06).
%
%   W = WASHRESERVEG(x, u, p)            회전수 상한 = p.rotor.nMax (하드웨어)
%   W = WASHRESERVEG(x, u, p, capFrac)   상한 = capFrac x p.rotor.nMax (계획 0.9 등)
%     x  6 x n  상태 [ub wb q theta h xe]
%     u  4 x n  실제 구동기 [nFront nRear delta de]  (VTOLPLANT3DOFG 입력과 같음)
%
%   W 필드 (모두 1 x n)
%     dn     후류 때문에 늘어난 하향력 / 무게 (아래 +, 플랜트 aux.Fz_wash)
%     eF eR  앞 · 뒤 로터가 버틸 수 있는 하향력 오차 (0.28 = 하향력이 28 % 더 세도 상한 안)
%     e      min(eF, eR).  하향력이 0 이하인 곳 = Inf
%
%   계산 (시점마다)
%     하향력 dF 는 날개 1/4 시위 (ROTORWASHG 의 rAC) 에 걸림 -> 지렛대로 앞 · 뒤가 나눠 받음
%       fF = (xA - xR) / (xF - xR),   fR = (xF - xA) / (xF - xR)   (위아래 힘 + 피치 모멘트)
%     오차 e 일 때 로터 1 개가 더 내야 할 힘
%       앞 = e dF fF / cos(틸트) / nFront,   뒤 = e dF fR / nRear
%     로터 1 개가 더 낼 수 있는 힘 = 추력(상한 회전수, 지금 유입) - 추력(지금)
%     e = 더 낼 수 있는 힘 / (e = 1 일 때 더 내야 할 힘)
%   가정 : 틸트 고정 (앞 추력이 늘면 앞으로 미는 힘도 느는 것 무시), 엘리베이터 안 씀
%   (보수적), 모터 동력 · 전류 한계 안 봄.  후류 모델 (ROTORWASHG) 은 있는 그대로.
%
%   쓰는 곳 : CHECKTRAJECTORYG '후류 눌림 버팀 (보고만)'.
%   이유 · 경위 : Backup/20261106_천이후류받음각제거/내용.txt
%
%   See also ROTORWASHG, VTOLPLANT3DOFG, ROTORTHRUSTG.

if nargin < 4 || isempty(capFrac), capFrac = 1; end
n = size(x, 2);
W = struct('dn', zeros(1, n), 'eF', Inf(1, n), 'eR', Inf(1, n), 'e', Inf(1, n));
washOn = isfield(p, 'opt') && isfield(p.opt, 'washOn') && p.opt.washOn;
if ~washOn || ~isfield(p.geom, 'hubF')          % 후류 없음 (스톡 기체 등) : 하향력 0
    return
end

% 하향력 작용점 : ROTORWASHG 와 같은 단면 (p.wash 가 있으면 그 값)
c  = p.geom.c;   LE = p.geom.wingLE(:);
if isfield(p, 'wash') && isfield(p.wash, 'chord'),  c  = p.wash.chord;      end
if isfield(p, 'wash') && isfield(p.wash, 'wingLE'), LE = p.wash.wingLE(:);  end
xA = LE(1) - c/4;   xF = p.geom.hubF(1);   xR = p.geom.hubR(1);
fF = (xA - xR) / (xF - xR);   fR = (xF - xA) / (xF - xR);
cntF = 2;   cntR = 2;
if isfield(p.rotor, 'nFront'), cntF = p.rotor.nFront;   cntR = p.rotor.nRear;   end
nCap = capFrac * p.rotor.nMax;
Wt   = p.geom.mass * p.aero.g;

for k = 1:n
    [~, a] = vtolPlant3DOFG(x(:, k), u(:, k), p);
    dF = a.Fz_wash;
    W.dn(k) = dF / Wt;
    if dF <= 0, continue, end
    needF = fF * dF / max(cos(u(3, k)), 1e-3) / cntF;
    needR = fR * dF / cntR;
    hF = rotorThrustG(nCap, a.vAxFront, p) - a.Tf / cntF;
    hR = rotorThrustG(nCap, a.vAxRear,  p) - a.Tr / cntR;
    W.eF(k) = hF / needF;
    W.eR(k) = hR / needR;
end
W.e = min(W.eF, W.eR);
end
