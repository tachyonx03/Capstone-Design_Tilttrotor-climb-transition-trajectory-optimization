function tp = trimPointsG(p, Vcruise, hHover, hCruise)
%TRIMPOINTSG  The two steady states the transition has to join.
%
%   tp = TRIMPOINTSG(p, Vcruise, hHover, hCruise) returns the standing hover
%   and the level cruise trim for this airframe.  Defaults: Vcruise 13 m/s,
%   hHover 0 m, hCruise hHover + 30 m.
%
%   WHY A SEPARATE FILE (2026-09-21)
%   Both trims already existed as LOCAL functions inside OPTTRANSITIONG
%   (HOVERPOINT, CRUISEPOINT), where only the optimiser could reach them, and
%   the hover was duplicated a third time inside RUNSIM3DOFG (HOVERICCAP).
%   Joining hover -> transition -> cruise into one run needs both of them from
%   the outside.  The equations below are copied verbatim; nothing is new.
%
%   WHAT A TRIM IS HERE
%   A state the aircraft can hold with constant controls.  Hover: everything
%   zero, four rotors carrying the weight, tilt 0.  Cruise: tilt 90 deg, rear
%   rotors STOPPED, the wing carrying all of it, elevator trimming the pitching
%   moment.  Altitude does not enter either solve - there is no atmosphere
%   model - so hCruise only sets which number goes in the state vector.
%
%   OUTPUT  tp.hover and tp.cruise, each with
%       .x   [ub wb q theta h xe]                 airframe state
%       .z   [tilt nF nR de]                      actuator state, OPTIMISER order
%       .u   [nF nR tilt de]                      command,        CODE order
%       .ic  struct for RUNSIM3DOFG's fourth argument
%     and tp.Vcruise, tp.dH.
%
%   The two orders differ.  That is not a mistake here, it is the convention
%   each side already uses - see SIGINDEXG.
%
%   CAUTION  Call this with the params the plan uses (PLANPARAMSG).  With
%   plain VTOLPARAMSCAP the rotor floor is 1000 RPM and the stopped-rear-rotor
%   cruise trim below is not a state the model will hold.
%
%   See also PLANPARAMSG, SIGINDEXG, RUNSIM3DOFG, OPTTRANSITIONG.

ds = designSpecG();
if nargin < 2 || isempty(Vcruise), Vcruise = ds.Vcruise;       end
if nargin < 3 || isempty(hHover),  hHover  = 0;                end
if nargin < 4 || isempty(hCruise), hCruise = hHover + ds.dH;   end

%% ---- Hover ------------------------------------------------------------
% Shafts vertical, thrust balancing the weight AND the pitching moment.
[nHoverF, nHoverR] = hoverTrimG(p);
tp.hover.x = [0; 0; 0; 0; hHover; 0];
tp.hover.z = [0; nHoverF; nHoverR; 0];
tp.hover.u = [nHoverF; nHoverR; 0; 0];

%% ---- Level cruise -----------------------------------------------------
% Tilt 90 deg, rear rotors stopped, three unknowns (pitch, front rotor,
% elevator) against three residuals (u_dot, w_dot, q_dot).
opt = optimoptions('fsolve', 'Display', 'off', 'FunctionTolerance', 1e-12);
[gv, ~, flag] = fsolve(@(v) cruiseResidual(Vcruise, v(1), v(2), v(3), p), ...
                       [0.05; 110; 0], opt);
if flag <= 0
    error('trimPointsG:noCruiseTrim', ...
          'level cruise at %.3g m/s did not converge (fsolve flag %d)', ...
          Vcruise, flag);
end
theta = gv(1); nF = gv(2); de = gv(3);
tp.cruise.x = [Vcruise*cos(theta); Vcruise*sin(theta); 0; theta; hCruise; 0];
tp.cruise.z = [pi/2; nF; 0; de];
tp.cruise.u = [nF; 0; pi/2; de];

%% ---- Run-loop initial-condition structs -------------------------------
tp.hover.ic  = icFrom(tp.hover);
tp.cruise.ic = icFrom(tp.cruise);

tp.Vcruise = Vcruise;
tp.dH      = hCruise - hHover;
end

%% ------------------------------------------------------------------------
function ic = icFrom(s)
%ICFROM  Pack a trim into the struct RUNSIM3DOFG expects.  It builds its own
%   five-state actuator vector as [delta; delta; nFront; nRear; de], so only
%   the tilt ANGLE goes in - the rate-limiter state starts equal to it.
ic = struct('u', s.x(1), 'w', s.x(2), 'q', s.x(3), 'theta', s.x(4), ...
            'h', s.x(5), 'xe', s.x(6), ...
            'delta', s.z(1), 'nFront', s.z(2), 'nRear', s.z(3), 'de', s.z(4));
end

%% ------------------------------------------------------------------------
function r = cruiseResidual(V, theta, nF, de, p)
%CRUISERESIDUAL  Body-axis accelerations that must all vanish in level flight.
x  = [V*cos(theta); V*sin(theta); 0; theta; 100; 0];
xd = vtolPlant3DOFG(x, [nF; 0; pi/2; de], p);
r  = [xd(1); xd(2); xd(3)];
end
