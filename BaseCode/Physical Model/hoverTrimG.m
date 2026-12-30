function [nF, nR] = hoverTrimG(p)
%HOVERTRIMG  Rotor speeds that hold the aircraft still in hover, shafts vertical.
%
%   [nF, nR] = HOVERTRIMG(p) returns the speed of EACH front rotor and EACH
%   rear rotor [rev/s].  Two conditions, both needed:
%
%       countF*T(nF) + countR*T(nR) = W                 thrust carries the weight
%       lxF * countF*T(nF) = lxR * countR*T(nR)         pitching moments cancel
%
%   so the front pair carries W*lxR/(lxF + lxR) and the rear pair W*lxF/(lxF + lxR).
%   At zero airspeed the wing makes no force, and lz does not enter because the
%   thrust is vertical.
%
%   WHY THIS FILE (2026-09-27)
%   Three places solved "4 rotors x T(n) = W" with ONE speed for every rotor.
%   That is a trim only while the CG sits exactly halfway between the rotors.
%   On the real aircraft it will not, and the old answer would start every run
%   with an unbalanced pitching moment and no error to say so.
%   Stock (both arms 0.375 m): each pair carries W/2, nF = nR = 110.39 rev/s,
%   bit-identical to the old solve.
%
%   WITH THE WASH ON (p.opt.washOn) the wing is no longer silent at zero
%   airspeed: the part of the front discs that overhangs the leading edge
%   blows down on it (2 % of the stock wing, a download of about 0.07 N).  The
%   two speeds above are then only the start: they are corrected on the plant
%   itself so that the vertical and pitch accelerations are zero again.  The
%   small forward push of the same wash (about 0.1 N) cannot be trimmed with
%   two rotor speeds and is left, 0.02 m/s^2.  Off, nothing below runs.
%
%   See also ROTORGEOMG, TRIMPOINTSG, RUNSIM3DOFG, OPTTRANSITIONG.

G      = rotorGeomG(p);
shareF = G.lxR / (G.lxF + G.lxR);          % fraction of the weight on the front pair
shareR = G.lxF / (G.lxF + G.lxR);
band   = [p.rotor.nMin, p.rotor.nMax];

nF = fzero(@(nn) G.countF*rotorThrustG(nn, 0, p) - shareF*p.geom.W, band);
nR = fzero(@(nn) G.countR*rotorThrustG(nn, 0, p) - shareR*p.geom.W, band);

if isfield(p.opt, 'washOn') && p.opt.washOn
    opt = optimoptions('fsolve', 'Display', 'off', 'FunctionTolerance', 1e-14, ...
                       'StepTolerance', 1e-12);
    [n2, ~, flag] = fsolve(@(n) plantRes(n, p), [nF; nR], opt);
    if flag <= 0
        error('hoverTrimG:wash', 'hover trim with the wash on did not converge (flag %d).', flag);
    end
    nF = n2(1);  nR = n2(2);
end
end

function r = plantRes(n, p)
xd = vtolPlant3DOFG(zeros(6,1), [n(1); n(2); 0; 0], p);
r  = xd(2:3);                               % vertical and pitch acceleration
end
