function T = aeroLonG(lon)
%AEROLONG  The team plant's whole-range longitudinal coefficients, smoothed.
%
%   T = AEROLONG(lon) builds the static CL, CD and Cm of the Gravity V1 over
%   the whole circle of body-axis angle of attack, elevator 0, exactly as the
%   team's Simulink plant does, and returns them as C1 cubic pieces that
%   VTOLPLANT3DOFG evaluates.  lon = the team's struct, same field names
%   (team git simulink/sim/aerodynamics/gravity_v1_aero_parameters.m, values
%   from plane/테스트기체 V1 공력 데이터.md 4.1 - 4.3).
%
%   THE TEAM'S MODEL (LONGITUDINAL_TABLE / TABLE_RANGE below are copied from
%   that file, unchanged)
%       0 .. 30 deg      Fluent 20 m/s (0 4 8 10 12 14 20 30 deg) and the
%                        2nd-order fit through 0 / 4 / 8 deg at 1 2 3 5 6 7 deg,
%                        straight lines between the points.  Stall: CL peaks at
%                        12 deg (1.2568) and falls to 1.084 at 14 deg; Cm turns
%                        sharply nose-down past 12 deg
%       below 0 deg      straight lines with the slopes at 0 (CL 5.4615, Cm
%                        -0.5243 /rad), CD from the drag polar, down to the
%                        ESTIMATED negative stall -12 deg (team: unverified)
%       past 30 / -12    Viterna-Corrigan to 90 deg (CDmax 1.813 and Cm90
%                        -1.213 from Fluent at 90 deg)
%       |alpha| > 90     mirrored: CL(a) = -CL(180 deg - a), CD and Cm kept
%   Elevator and pitch-rate terms are NOT in here: the plant adds them as the
%   team plant does (CL + CLde de, Cm + Cmde de, CD from the table alone).
%
%   WHY SMOOTHED.  The team table is joined by straight lines - a kink at every
%   point - and the trajectory optimiser differentiates the model.  PCHIP
%   through the team curve's own points (the table's, and the Viterna and
%   negative-side curves every 1 - 5 deg) passes through every one of them with
%   a continuous slope and no overshoot (shape-preserving: CL still peaks at
%   12 deg, 1.2568).  Between the points it differs from the straight lines by
%   the rounding of each corner only.
%
%   OUTPUT  T.brk  breaks [rad], all on whole degrees from -180 to 180
%           T.cCL, T.cCD, T.cCm   n x 4 cubic coefficients per piece, in the
%                  form c1 t^3 + c2 t^2 + c3 t + c4, t = alpha - brk(i)
%           T.a0, T.h, T.map  1-deg bins -> piece index, so the plant finds the
%                  piece with one floor() instead of a search
%
%   See also VTOLPLANT3DOFG, VTOLPARAMSGRAVITYG.

kDeg = [-180:5:-95, -90:5:-15, -12:1:-1, 0:1:8, 10, 12, 14, 20, 30:5:90, 95:5:180];
kRad = deg2rad(kDeg);
[CL, CD, Cm] = longitudinal_table(kRad, lon);
if any(~isfinite([CL CD Cm]))
    error('aeroLonG:table', 'team table returned a non-finite value at a knot.');
end
ppL = pchip(kRad, CL);   ppD = pchip(kRad, CD);   ppM = pchip(kRad, Cm);
T.brk = ppL.breaks(:);
T.cCL = ppL.coefs;   T.cCD = ppD.coefs;   T.cCm = ppM.coefs;
T.a0  = -pi;   T.h = pi/180;   nb = 360;
binStart = T.a0 + (0:nb-1).' * T.h;
T.map = zeros(nb, 1);
for i = 1:nb
    T.map(i) = find(T.brk <= binStart(i) + 1e-12, 1, 'last');
end
T.map = min(T.map, numel(T.brk) - 1);
T.knotsDeg = kDeg;
T.source = 'team simulink/sim/aerodynamics/gravity_v1_aero_parameters.m (2026-10-07 copy), PCHIP';
end

%% ---- copied from the team file, unchanged --------------------------------
%% 전 받음각 표: 표 구간, Viterna-Corrigan, 90 deg 이후 대칭 확장
% 대칭 확장: CL(a) = -CL(180 deg - a), CD와 Cm은 부호 유지
function [CL, CD, Cm] = longitudinal_table(alpha, lon)
a = alpha;
fold = abs(a) > pi/2;
a(fold) = sign(a(fold)).*(pi - abs(a(fold)));
[CL, CD, Cm] = table_range(a, lon);
A1 = lon.CD_max/2;
for sgn = [-1 1]
    if sgn > 0, as = lon.alpha(end); else, as = -lon.alpha_stall_neg; end
    [CLs, CDs, Cms] = table_range(sgn*as, lon);
    A2 = (abs(CLs) - lon.CD_max*sin(as)*cos(as))*sin(as)/cos(as)^2;
    B2 = (CDs - lon.CD_max*sin(as)^2)/cos(as);
    k = sgn*a > as;
    x = abs(a(k));
    CL(k) = sgn*(A1*sin(2*x) + A2*cos(x).^2./sin(x));
    CD(k) = lon.CD_max*sin(x).^2 + B2*cos(x);
    Cm(k) = Cms + (sgn*lon.Cm_90 - Cms)*(sin(x) - sin(as))/(1 - sin(as));
end
CL(fold) = -CL(fold);
end

%% 표 구간 계수: 표 보간 (alpha >= 0), 선형 연장 (alpha < 0)
function [CL, CD, Cm] = table_range(a, lon)
CL = interp1(lon.alpha, lon.CL, a);
CD = interp1(lon.alpha, lon.CD, a);
Cm = interp1(lon.alpha, lon.Cm, a);
n = a < 0;
CL(n) = lon.CL(1) + lon.CLa_neg*a(n);
Cm(n) = lon.Cm(1) + lon.Cma_neg*a(n);
CD(n) = lon.CD_min + lon.CD_K*max(CL(n) - lon.CL_CDmin, 0).^2;
end
