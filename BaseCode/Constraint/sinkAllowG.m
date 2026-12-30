function [vCap, gate] = sinkAllowG(hAGL, V, sp)
%SINKALLOWG  Allowed sink speed against height above the ground.  [m/s]
%
%   [vCap, gate] = SINKALLOWG(hAGL, V, sp)
%       hAGL   height above the landing ground [m]   (scalar or array)
%       V      airspeed [m/s], same size
%       sp     profile, DESIGNSPECG s.back.sink:
%                .h      knot heights [m], increasing
%                .v      allowed sink at each knot [m/s]
%                .Vgate  [V1 V2] airspeed band: the limit applies fully at
%                        V <= V1 and not at all at V >= V2
%       vCap   allowed sink [m/s] (positive = going down)
%       gate   1 where the limit applies, 0 where it does not
%
%   THE ONE PLACE THE LANDING SINK LIMIT IS DEFINED (2026-10-12).  The back
%   optimiser's plan rows (OPTBACKTRANSITIONG, NODEEVAL, times its plan
%   factor) and the judge (CHECKBACKTRAJECTORYG, '경로 하강속도/허용') both
%   call it, so they cannot disagree about what is allowed at a given height.
%
%   THE PROFILE.  Between two knots the allowance moves by smoothstep, so it is
%   continuously differentiable for the gradient method (as ALPHACONSTRAINT);
%   a flat pair of knots adds nothing.  With the 2026-10-12 values
%       h  [1 1.5 5 10] m,  v [0.3 0.7 0.7 1.5] m/s
%   it is 0.3 below 1 m, 0.7 from 1.5 to 5 m, 1.5 from 10 m up.  Source: the
%   PX4 multicopter landing defaults (MPC_Z_V_AUTO_DN 1.5 m/s, MPC_LAND_ALT1
%   10 m, MPC_LAND_ALT2 5 m -> MPC_LAND_SPEED 0.7 m/s, MPC_LAND_ALT3 1 m ->
%   MPC_LAND_CRWL 0.3 m/s; PX4 main, multicopter_*_params.yaml).  PX4 steps
%   0.7 -> 0.3 at 1 m; here the step is spread over 1 .. 1.5 m, never looser.
%
%   ROTOR-BORNE FLIGHT ONLY.  PX4 applies these in multicopter flight; a
%   wing-borne glide has its own sink limit (fixed-wing).  The gate is the
%   airspeed band where the wing stops carrying the weight (V1_파라미터_근거
%   9-2: rotors carry it under 10 m/s, the wing over 14 m/s; 1 g stall 13.5).
%
%   See also DESIGNSPECG, OPTBACKTRANSITIONG, CHECKBACKTRAJECTORYG, ALPHACONSTRAINT.

sm = @(x) min(max(x, 0), 1).^2 .* (3 - 2*min(max(x, 0), 1));
vCap = sp.v(1) + zeros(size(hAGL));
for j = 1:numel(sp.h) - 1
    dv = sp.v(j+1) - sp.v(j);
    if dv ~= 0
        vCap = vCap + dv * sm((hAGL - sp.h(j)) / (sp.h(j+1) - sp.h(j)));
    end
end
gate = 1 - sm((V - sp.Vgate(1)) / (sp.Vgate(2) - sp.Vgate(1)));
end
