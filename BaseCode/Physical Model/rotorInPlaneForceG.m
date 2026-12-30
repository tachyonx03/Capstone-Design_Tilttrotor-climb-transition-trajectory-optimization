function [H, info] = rotorInPlaneForceG(vPerp, n, p)
%ROTORINPLANEFORCEG  In-plane (edgewise) force on ONE rotor.
%
%   H = ROTORINPLANEFORCEG(vPerp, n, p) returns the force that a rotor feels
%   IN ITS OWN DISC PLANE when air flows across the disc instead of through it.
%   rotorThrustG only sees the component along the shaft, so without this the
%   rear rotors do not know the aircraft is moving forward at all.
%
%   vPerp  component of the local air velocity in the disc plane   [m/s]
%          signed along the caller's chosen in-plane unit vector
%   n      rotor speed                                             [rev/s]
%   H      force along that same unit vector                       [N]
%          POSITIVE H OPPOSES vPerp, so the caller applies  F = -H * e_inplane
%
%   Model: the two community-standard terms added together.
%
%       H = kInPlane * n * vPerp          + 0.5 * rho * fInPlane * vPerp*|vPerp|
%           \_______________________/       \______________________________/
%            rotating rotor, linear          blade / disc bluff-body drag,
%            in speed AND rotor speed        quadratic, survives n = 0
%
%   Term 1 is the linear rotor-drag model used throughout the multirotor
%   trajectory literature (Faessler, Franchi & Scaramuzza, RA-L 2018).  Written
%   out of the classical blade-element profile H-force it is exactly linear in
%   n and in vPerp, which is where kInPlane comes from in vtolParamsCap:
%
%       H_profile = (sigma*Cd0/4) * rho * A * (Omega R)^2 * mu ,  mu = vPerp/(Omega R)
%                 = (sigma*Cd0/4) * rho * A * 2*pi*R * n * vPerp
%
%   Term 2 is the equivalent flat-plate drag area f = D/q used for rotor hubs
%   and stopped rotors in conceptual design (NASA NDARC), with the blade drag
%   coefficient range from ESDU PERF ED1/1 for windmilling propellers.
%
%   WHY BOTH.  Setting n = 0 kills term 1 and leaves a stopped propeller with
%   its blade drag, so the "hold the rear rotors at idle" versus "stop them"
%   comparison finally has something to compare.  Term 2 also keeps the model
%   quadratic at speed: the linear-only form is reported to break down around
%   8-10 m/s airspeed (Hattenberger, Bronz & Condomines, 2023) and the arrival
%   condition of this study is 13 m/s.
%
%   VALIDITY.  At the arrival point the rear rotors sit at an advance ratio of
%   mu ~ 0.8, outside the range where any of these standards were fitted: half
%   the disc is in reverse flow.  kInPlane and fInPlane are PLACEHOLDERS until
%   the real propeller is known.  They carry the whole uncertainty of this term
%   and are meant to be swept, not trusted.
%
%   vPerp*|vPerp| rather than vPerp^2 keeps the force odd in vPerp, so the sign
%   is right in reverse flow and the derivative stays continuous at vPerp = 0.
%   The optimiser differentiates this, so no branches and no abs() on the force.
%
%   See also VTOLPLANT3DOFG, ROTORTHRUSTG, VTOLPARAMSCAP.

rho = p.aero.rho;

Hrotating = p.rotor.kInPlane * n * vPerp;
Hplate    = 0.5 * rho * p.rotor.fInPlane * vPerp * abs(vPerp);

H = Hrotating + Hplate;

if nargout > 1
    info = struct('Hrotating', Hrotating, 'Hplate', Hplate, ...
                  'vPerp', vPerp, 'n', n);
end
end
