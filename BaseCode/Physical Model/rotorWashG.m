function [uS, wS, Ss, rAC, info] = rotorWashG(ub, wb, uHub, wHub, delta, Teach, p)
%ROTORWASHG  Front-rotor wash over the wing: what the washed part of the wing
%   sees, and how much of the wing that is.
%
%   [uS, wS, Ss, rAC] = ROTORWASHG(ub, wb, uHub, wHub, delta, Teach, p)
%
%   ub, wb      body velocity at the CG                                 [m/s]
%   uHub, wHub  body velocity at the front hub, CG velocity + q x r
%               (the plant's uFront, wFront)                            [m/s]
%   delta       front tilt, 0 = shaft up, pi/2 = forward                [rad]
%   Teach       thrust of ONE front rotor                               [N]
%
%   uS, wS      body velocity the WASHED part of the wing sees: the wing aero
%               is evaluated there with these instead of ub, wb        [m/s]
%   Ss          washed wing area, both front rotors                     [m^2]
%   rAC         wing aerodynamic centre [x; z] from the CG (z down): where
%               the extra force of the washed part acts                 [m]
%
%   Called by VTOLPLANT3DOFG when p.opt.washOn is true.  Every input it
%   reads from p is geometry or rotor data; k_w and Ss are computed, never set.
%   p.wash.kwScale and p.wash.SsScale only scale them, for sweeps.
%
%   ONLY THE FRONT PAIR.  The rear rotors sit behind the trailing edge and blow
%   downward, so their wake never crosses the wing.  The checks below stop with
%   an error when a layout breaks that picture, instead of running on it.
%
%   MODEL, in order (momentum theory, as in Chauhan & Martins 2020, eq. 20)
%     1. induced speed at the disc
%          vi = -vAx/2 + sqrt((vAx/2)^2 + T/(2 rho A))
%     2. the wake leaves the disc along the flow there - the air velocity plus
%        vi along the shaft - so the freestream skews it
%          a = unit(-[uHub; wHub] + vi e),   e = [-sin(delta); cos(delta)]
%     3. how far down the wake the aerodynamic centre sits, and the wash
%        speed there
%          s   = (rAC - hub) . a
%          k_w = 1 + s / sqrt(s^2 + R^2)        (1 at the disc, 2 far behind)
%     4. the tube narrows as the wake speeds up (continuity)
%          Rt = R sqrt((vAx + vi) / (vAx + k_w vi))
%     5. washed area = where the wing plane cuts the tube, over the chord.  At
%        chord station x the cut is 2 sqrt(Rt^2 - t^2) wide, t = signed
%        distance of (x, zWing) from the wake axis, so the area is analytic:
%          area = | F(t_LE) - F(t_TE) | / |a_z|
%          F(t) = t sqrt(Rt^2 - t^2) + Rt^2 asin(t/Rt),   t clipped to +-Rt
%        Shaft up (hover): the axis is vertical and only the part of the disc
%        that overhangs the leading edge counts (2 % of the stock wing).
%        Tilt 90 deg with the rotor in the wing plane: a strip 2 Rt wide over
%        the whole chord.  F is C1 at the clip, so the area has no kink.
%     6. the washed part sees the aircraft's velocity plus the wash
%          [uS; wS] = [ub; wb] - k_w vi e
%
%   WHAT IT LEAVES OUT
%     - swirl, the wake's own spreading, the fuselage, the wing's upwash on
%       the rotor
%     - the wing is taken to be downstream of the front rotor, i.e. forward
%       flight.  Flying backwards the formula would still wash the wing.
%     - the washed part uses the whole-aircraft CL / CD of p.aero (tail,
%       fuselage and the elevator term included, not a wing-only strip),
%       clipped at p.aero.alphaClip.  Past that the aero is not a model, which
%       is why the washed part is given its own angle-of-attack limit
%       (vtolPlant3DOFG aux.alphaS, aux.VeqS).
%     - the wing is a flat plate at the leading-edge height (no incidence
%       across the chord) and the section at the rotor's span station stands
%       for the whole washed strip.
%     - the tail is taken to be outside the wash.
%
%   See also VTOLPLANT3DOFG, VTOLPARAMSCAP, ROTORTHRUSTG.

R    = p.rotor.D / 2;
hub  = p.geom.hubF(1:2);                 % [x; z]
% The wing section the wash crosses: the one at the front rotors' span station
% when the aircraft gives it (p.wash.chord, p.wash.wingLE - a swept, tapered
% wing differs there from its root and its reference chord), otherwise the
% reference chord and the root leading edge (stock).
c    = p.geom.c;
LE   = p.geom.wingLE(:);
if isfield(p, 'wash') && isfield(p.wash, 'chord'),  c  = p.wash.chord;      end
if isfield(p, 'wash') && isfield(p.wash, 'wingLE'), LE = p.wash.wingLE(:);  end
rAC  = [LE(1) - c/4; LE(2)];             % quarter chord

%% ---- The picture this model assumes -----------------------------------
yHub = p.geom.hubF(3);
if any(isnan([hub; yHub; LE]))
    error('rotorWashG:geometry', 'p.geom.hubF or p.geom.wingLE is NaN: measure them first.');
end
if yHub < R || yHub + R > p.geom.b/2
    error('rotorWashG:span', ['front disc not inside the wing span ' ...
          '(|y| %.3f m, R %.3f m, b/2 %.3f m): spanwise clipping is not modelled.'], ...
          yHub, R, p.geom.b/2);
end
if hub(1) < LE(1)
    error('rotorWashG:front', 'front hub (x %.3f m) is behind the wing leading edge (x %.3f m).', ...
          hub(1), LE(1));
end
if p.geom.hubR(1) > LE(1) - c
    error('rotorWashG:rear', ['rear hub (x %.3f m) is not behind the trailing edge ' ...
          '(x %.3f m): its wake would reach the wing and is not modelled.'], p.geom.hubR(1), LE(1) - c);
end

%% ---- 1. induced speed -------------------------------------------------
sd  = sin(delta);   cd = cos(delta);
vAx = uHub*sd - wHub*cd;                 % same projection as the plant's vAxFront
vi  = -vAx/2 + sqrt((vAx/2)^2 + max(Teach, 0)/(2*p.aero.rho*pi*R^2));

%% ---- 2. wake direction --------------------------------------------------
ax  = -uHub - vi*sd;
az  = -wHub + vi*cd;
nrm = hypot(ax, az);
if nrm > 1e-9
    ax = ax/nrm;   az = az/nrm;
else                                     % no flow at all: along the shaft
    ax = -sd;      az = cd;
end

%% ---- 3. wash speed at the aerodynamic centre ----------------------------
s   = (rAC(1) - hub(1))*ax + (rAC(2) - hub(2))*az;
kw0 = 1 + s/sqrt(s^2 + R^2);             % momentum theory
kw  = p.wash.kwScale * kw0;              % what the wing is given
dV  = kw * vi;

%% ---- 4. tube radius -----------------------------------------------------
% From the UNSCALED k_w: the tube is geometry, and its uncertainty is
% p.wash.SsScale's job.  The floor only matters for a wing upstream of the disc.
Rt = R * sqrt((vAx + vi + 1e-9) / max(vAx + kw0*vi + 1e-9, 1e-9));
Rt = min(Rt, 2*R);

%% ---- 5. washed area -----------------------------------------------------
xLE = LE(1);   xTE = LE(1) - c;   zW = LE(2);
tLE = (xLE - hub(1))*az - (zW - hub(2))*ax;
tTE = (xTE - hub(1))*az - (zW - hub(2))*ax;
if abs(az) > 1e-6
    area = abs(cutF(tLE, Rt) - cutF(tTE, Rt)) / abs(az);
else                                     % axis parallel to the wing: its limit
    tM   = -(zW - hub(2))*ax;
    area = 2*sqrt(max(Rt^2 - tM^2, 0)) * c;
end
Ss = min(p.rotor.nFront * area * p.wash.SsScale, p.geom.S);

%% ---- 6. what the washed part sees ---------------------------------------
uS = ub + dV*sd;
wS = wb - dV*cd;

if nargout > 4
    info = struct('vi', vi, 'vAx', vAx, 'kw', kw, 'kw0', kw0, 's', s, ...
                  'Rt', Rt, 'axis', [ax; az], 'areaEach', area);
end
end

function F = cutF(t, Rt)
%CUTF  Integral of the cut width 2 sqrt(Rt^2 - t^2), with t clipped to the tube.
t = min(max(t, -Rt), Rt);
F = t*sqrt(Rt^2 - t^2) + Rt^2*asin(t/Rt);
end
