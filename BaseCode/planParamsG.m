function p = planParamsG(p)
%PLANPARAMSG  The aircraft as the TRAJECTORY WORK models it.
%
%   p = PLANPARAMSG()  builds it from VTOLPARAMSCAP.
%   p = PLANPARAMSG(p) applies the same four switches to an existing struct.
%
%   WHY THIS EXISTS (2026-09-21)
%   OPTTRANSITIONG overrides four model switches on its own copy of p before
%   it does anything else (lines 99-111 there).  Every number the optimiser
%   produced, and its replay verdict, belongs to THAT aircraft.  Anyone who
%   calls RUNSIM3DOFG with a plain VTOLPARAMSCAP and feeds it the saved
%   commands is flying a different aircraft and will not reproduce the result:
%
%       same commands, plain params   -> max pitch 14.59 deg, 4 items FAIL
%       same commands, these params   -> max pitch  9.68 deg, bit-exact match
%
%   Nothing warns about it, because both runs finish and both print a table.
%   So the switches live here, in one named place, instead of being buried
%   inside the optimiser where a replay script cannot see them.
%
%   THE FOUR SWITCHES (copied verbatim from OPTTRANSITIONG, with its reasons)
%
%     p.rotor.model = 'quadratic'
%         Thrust model that stays finite at any inflow - no 1/n term, which a
%         gradient-based solver would walk straight into as the rear rotor
%         spins down.
%
%     p.rotor.allowStop = true
%         The rear rotors may be SWITCHED OFF, so the command floor is 0 rev/s
%         instead of nMin (1000 RPM).  Cruise on this airframe means the rear
%         rotors are dead weight; without this the plan cannot stop them.
%
%     p.opt.thrustUsesLaggedRotor = true
%         Motor lag sits inside the force path: thrust follows the LAGGED
%         rotor speed, not the command.  The stock model lets thrust follow
%         the command instantly, which hands the solver an actuator with
%         infinite bandwidth.
%
%     p.opt.tiltLimiter = 'bypass'
%         No rate-limiter state in the plan.  The tilt rate limit is imposed
%         as a linear constraint between neighbouring commands instead, which
%         keeps the actuator lag row exact.
%
%   CONSEQUENCE FOR THE RUN LOOP
%   With 'bypass' the run loop still carries five actuator states, but
%   z(1) (the rate-limited tilt command) no longer gates z(2).  The optimiser's
%   four-state z lines up as z_opt = [z(2); z(3); z(4); z(5)].
%
%   See also VTOLPARAMSCAP, OPTTRANSITIONG, SIGINDEXG.

if nargin < 1 || isempty(p), p = vtolParamsGravityG(); end

p.rotor.model               = 'quadratic';
p.rotor.allowStop           = true;
p.opt.thrustUsesLaggedRotor = true;
p.opt.tiltLimiter           = 'bypass';
end
