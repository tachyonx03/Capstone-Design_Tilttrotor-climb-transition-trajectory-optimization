function G = rotorGeomG(p)
%ROTORGEOMG  Rotor lever arms and rotor counts - the one place that reads them.
%
%   G = ROTORGEOMG(p) returns
%       G.lxF    front pair hub, distance AHEAD of the CG     [m]
%       G.lzF    front pair hub, distance BELOW the CG        [m]
%       G.lxR    rear pair hub,  distance BEHIND the CG       [m]
%       G.lzR    rear pair hub,  distance BELOW the CG        [m]
%       G.countF number of rotors in the front (tilting) pair
%       G.countR number of rotors in the rear (fixed) pair
%
%   The numbers live in VTOLPARAMSCAP (p.geom.hubF, p.geom.hubR, p.rotor.nFront,
%   p.rotor.nRear).  Everything that needs an arm or a rotor count asks here, so
%   a new airframe is one edit in VTOLPARAMSCAP.
%
%   ONE EXCEPTION: VTOLPLANT3DOFG writes the same rule out inline, because it
%   is the optimiser's inner loop and this call costs 12.5 us of its 66 us.
%   Change one, change the other; V2_signCheckG S6/S7 compare the two.
%
%   OLD RESULT FILES.  Plans saved before 2026-09-27 carry their own copy of p
%   with ONE arm for every rotor (p.geom.lx, p.geom.lz) and no rotor counts.
%   Those are read here as the stock layout - 2 + 2 rotors, both pairs at lx -
%   which is exactly what the model did when they were made, so they still
%   replay unchanged.
%
%   See also VTOLPARAMSCAP, VTOLPLANT3DOFG.

if isfield(p.geom, 'hubF')
    G.lxF =  p.geom.hubF(1);   G.lzF = p.geom.hubF(2);
    G.lxR = -p.geom.hubR(1);   G.lzR = p.geom.hubR(2);
else
    G.lxF = p.geom.lx;         G.lzF = p.geom.lz;
    G.lxR = p.geom.lx;         G.lzR = p.geom.lz;
end

if isfield(p.rotor, 'nFront')
    G.countF = p.rotor.nFront;  G.countR = p.rotor.nRear;
else
    G.countF = 2;               G.countR = 2;
end
end
