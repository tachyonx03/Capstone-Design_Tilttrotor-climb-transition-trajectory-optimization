function [T, Q, nSat, J, sat] = rotorThrustG(n, vAxial, p)
%ROTORTHRUSTG  Single-rotor thrust and torque, reproducing PropellerDynamics.slx.
%
%   [T, Q, nSat, J, sat] = ROTORTHRUSTG(n, vAxial, p) returns the thrust T [N]
%   and torque Q [N*m] of ONE rotor turning at n [rev/s] with an axial inflow
%   component vAxial [m/s], using the parameter struct p from vtolParamsCap.
%
%   n and vAxial may be arrays of matching size (or one may be scalar).
%
%   Stock signal path, in order:
%       throttle = n / nMax
%       throttle = min(max(throttle, minPWM), 1)      <- Saturation block
%       nSat     = throttle * nMax                        (16.667 .. 166.667)
%       J        = |vAxial| / (D * nSat)              <- Sqrt of a squared
%                                                        projection: the stock
%                                                        model uses the MAGNITUDE,
%                                                        so descent and climb both
%                                                        reduce CT
%       CT = polyval(CTcoef, J),  T = CT * rho * nSat^2 * D^4
%       CQ = polyval(CQcoef, J),  Q = CQ * rho * nSat^2 * D^5
%
%   The same function is used by the trim script and the corridor sweep so that
%   plant and trim provably share one thrust model.
%
%   TWO CAPSTONE ADDITIONS on top of the stock path (2026-09-10)
%
%   1. Validity range of the CT/CQ fit.  The stock polynomials are cubic and
%      quartic curve fits.  CT crosses zero at J = 0.6138 and, because the J^3
%      term is positive, climbs back through zero at J = 4.4333 - so a rotor
%      idling in fast forward flight is credited with thrust it cannot make
%      (about +10.9 N for the rear pair at 30 m/s, 18% of the aircraft weight).
%      Beyond p.rotor.Jmax the force is therefore set to zero, matching the
%      guard that already existed inside the trim script.  This is a modelling
%      choice, not measured data: it removes the fictitious thrust but also
%      removes any windmilling drag.  Replace it as soon as rotor data covering
%      that range exists.
%
%   2. Full stop.  The stock minPWM = 0.1 floor is a multicopter idle setting -
%      it keeps the motors spinning so they can respond, and PX4 does the same
%      in multicopter mode.  In fixed-wing cruise the real aircraft stops the
%      lift rotors outright, so p.rotor.allowStop = true removes the floor and
%      lets n = 0 mean stopped.  A stopped rotor produces ZERO force here; the
%      drag of a stopped or feathered blade is not modelled yet and has to be
%      decided before cruise numbers are quoted as final.
%
%   Both additions default to the stock behaviour, so reproduction runs and the
%   V1-V4 checks are unaffected unless the options are set explicitly.
%
%   THIRD OPTION: DROP THE CUBIC TERM (p.rotor.model)
%
%   Written out, the stock cubic is
%       T = rho[ c0 D^4 n^2 + c1 D^3 n V + c2 D^2 V^2 + c3 D V^3 / n ]
%   Only the last term carries 1/n, and it comes from the J^3 coefficient.
%   That single term is what makes a stopped rotor undefined and what makes CT
%   climb back through zero at J = 4.4333.  Refitting CT and CQ with a quadratic
%   over the validated range costs 0.33% of peak CT (0.5% in thrust, hover trim
%   speed 110.11 vs 110.29 rev/s) and removes both problems:
%       - n = 0 evaluates normally and gives a drag-like force
%       - thrust never revives at large inflow, so no advance-ratio constraint
%         is needed in the optimiser and the problem stays smooth
%   T = k1 n^2 - k2 n V - k3 V^2 is also the usual multirotor form in the
%   literature.
%
%   WHAT THE QUADRATIC FORM DOES NOT BUY
%       - The 0.33% figure is how closely the quadratic reproduces the STOCK
%         CURVE on 0 <= J <= Jmax.  It says nothing about how well either
%         curve matches the real rotor, and nothing at all about the stopped
%         or high-inflow cases, where there is no data behind either model.
%       - Removing the division by n removes a numerical failure, not the
%         missing data.  The usable range still has to be stated and checked
%         by the caller; sat.beyondJ is reported for exactly that purpose
%         while the rotor is spinning.
%       - J is still returned as Inf for a stopped rotor.  It is a diagnostic
%         output, not something the quadratic branch uses.
%       - Edgewise inflow and the drag of a parked blade are absent from both
%         models.
%
%       p.rotor.model  'cubic' (default, stock reproduction) | 'quadratic'
%
%   Options read from p (all optional)
%       p.rotor.allowStop    false -> floor at nMin (stock).  true -> allow 0
%       p.rotor.Jmax         validity limit of the CT fit.  Default: the first
%                            positive real root of CTcoef (0.6138 as shipped)
%       p.rotor.beyondJmax   'zero' (default) -> T = Q = 0 above Jmax.  Matches
%                                               the guard inside the trim
%                                               script, so trim and plant agree
%                            'drag'           -> keep the fitted negative CT
%                                               between Jmax and the second
%                                               root (4.4333), zero above it.
%                                               Keeps windmilling drag, blocks
%                                               only the fictitious rise.  Still
%                                               unvalidated data - and the trim
%                                               script has to be changed to
%                                               match before it is used there
%                            'raw'            -> keep extrapolating (stock)
%
%   Fifth output
%       sat.upper    command exceeded nMax
%       sat.lower    command fell below the active floor
%       sat.negative command was negative
%       sat.beyondJ  advance ratio left the validated fit range
%       sat.any      any of the above
%   The run loops log this so that a saturated command is never mistaken for a
%   feasible one: the clamp used to be silent, and the stock scheduler drives it
%   hard (-13,700 to +77,850 RPM commands during a 15 deg/s ramp transition).
%
%   See also VTOLPARAMSCAP, VTOLLIMITSG.

D   = p.rotor.D;
rho = p.aero.rho;

%% ---- Rotor speed limits ----------------------------------------------
if isfield(p.rotor, 'allowStop') && p.rotor.allowStop
    nFloor = 0;
else
    nFloor = p.rotor.nMin;
end

% Match array shapes so the element-wise guards below work for any mix of
% scalar and array inputs.
nCmd = n      + 0*vAxial;
vAx  = vAxial + 0*n;

nSat = min(max(nCmd, nFloor), p.rotor.nMax);

%% ---- Advance ratio ---------------------------------------------------
spinning = nSat > 0;
J        = inf(size(nSat));
J(spinning) = abs(vAx(spinning)) ./ (D .* nSat(spinning));

%% ---- Quadratic form: no advance ratio needed -------------------------
Jmax = ctFitLimit(p);
if isfield(p.rotor, 'model') && strcmp(p.rotor.model, 'quadratic')
    [qT, qQ] = quadraticFit(p, Jmax);
    % T = rho( a0 D^4 n^2 + a1 D^3 n v + a2 D^2 v|v| ), Q likewise with one
    % more power of D.  Finite at n = 0 and it never revives at large inflow.
    %
    % The inflow enters SIGNED, unlike the stock cubic which squares it away
    % inside J = |v|/(nD).  That absolute value is harmless while the model
    % only ever returns positive thrust, but here the v-terms have to act as
    % drag, and a drag force has to reverse when the flow reverses.  With |v|
    % a stopped rear rotor pushed the aircraft DOWN during a descent (the
    % thrust-axis force stayed negative, and the plant applies it as
    % Fz_rot = -Tr).  Signed inflow gives the two cases the airframe actually
    % sees:
    %     climb   (v > 0) : force along -thrust axis, opposing the climb
    %     descent (v < 0) : force along +thrust axis, opposing the descent
    % Nothing changes in climb or forward flight, where v > 0 already.
    signedV = vAx;
    T = rho * ( qT(3)*D^4*nSat.^2 + qT(2)*D^3*nSat.*signedV + qT(1)*D^2*signedV.*abs(signedV) );
    Q = rho * ( qQ(3)*D^5*nSat.^2 + qQ(2)*D^4*nSat.*signedV + qQ(1)*D^3*signedV.*abs(signedV) );
    if nargout > 4
        sat = struct( ...
            'upper',    nCmd > p.rotor.nMax, ...
            'lower',    nCmd < nFloor, ...
            'negative', nCmd < 0, ...
            'beyondJ',  spinning & (J > Jmax), ...
            'Jmax',     Jmax);
        sat.any = any(sat.upper(:)) || any(sat.lower(:)) || any(sat.beyondJ(:));
    end
    return
end

%% ---- Validity limit of the cubic CT / CQ fit -------------------------
if isfield(p.rotor, 'beyondJmax')
    policy = p.rotor.beyondJmax;
else
    policy = 'zero';
end

usable  = spinning;
beyondJ = spinning & (J > Jmax);
switch policy
    case 'zero'
        usable = usable & ~beyondJ;
    case 'drag'
        % Keep the (negative) fitted CT until the curve turns back up, then cut.
        usable = usable & (J <= ctFitRise(p));
    case 'raw'
        % Stock behaviour: extrapolate everywhere.
    otherwise
        error('rotorThrustG:policy', ...
              'p.rotor.beyondJmax must be ''zero'', ''drag'' or ''raw''.');
end

%% ---- Coefficients and forces -----------------------------------------
CT = zeros(size(J));
CQ = zeros(size(J));
CT(usable) = polyval(p.rotor.CTcoef, J(usable));
CQ(usable) = polyval(p.rotor.CQcoef, J(usable));

T = CT .* rho .* nSat.^2 .* D^4;
Q = CQ .* rho .* nSat.^2 .* D^5;

%% ---- Saturation record -----------------------------------------------
if nargout > 4
    sat = struct( ...
        'upper',    nCmd > p.rotor.nMax, ...
        'lower',    nCmd < nFloor, ...
        'negative', nCmd < 0, ...
        'beyondJ',  beyondJ, ...
        'Jmax',     Jmax);
    sat.any = any(sat.upper(:)) || any(sat.lower(:)) || any(sat.beyondJ(:));
end
end

%% ------------------------------------------------------------------------
function Jmax = ctFitLimit(p)
%CTFITLIMIT  First positive root of the CT polynomial, cached between calls.
%   Past this advance ratio the curve fit has no supporting data: CT goes
%   negative and then, at J = 4.4333, positive again.

persistent cachedCoef cachedJmax

if isfield(p.rotor, 'Jmax') && ~isempty(p.rotor.Jmax)
    Jmax = p.rotor.Jmax;
    return
end

if isempty(cachedJmax) || ~isequal(cachedCoef, p.rotor.CTcoef)
    r        = roots(p.rotor.CTcoef);
    positive = real(r(abs(imag(r)) < 1e-10 & real(r) > 0));
    if isempty(positive)
        cachedJmax = inf;
    else
        cachedJmax = min(positive);
    end
    cachedCoef = p.rotor.CTcoef;
end
Jmax = cachedJmax;
end

%% ------------------------------------------------------------------------
function [qT, qQ] = quadraticFit(p, Jmax)
%QUADRATICFIT  Least-squares quadratic replacements for the CT and CQ curves.
%   Fitted on the validated range J = 0 .. Jmax only, so the stock curves are
%   reproduced where they have support and the 1/n term disappears everywhere.
%   Returned in polyval order [J^2, J^1, J^0], cached between calls.

persistent cachedKey cachedT cachedQ

key = [p.rotor.CTcoef(:); p.rotor.CQcoef(:); Jmax];
if isempty(cachedKey) || ~isequal(cachedKey, key)
    Jgrid   = linspace(0, Jmax, 200);
    cachedT = polyfit(Jgrid, polyval(p.rotor.CTcoef, Jgrid), 2);
    cachedQ = polyfit(Jgrid, polyval(p.rotor.CQcoef, Jgrid), 2);
    cachedKey = key;
end
qT = cachedT;
qQ = cachedQ;
end

%% ------------------------------------------------------------------------
function Jrise = ctFitRise(p)
%CTFITRISE  Advance ratio where the CT fit turns positive again (J = 4.4333).
%   Only used by the 'drag' policy: below it the fitted CT is negative, which
%   at least has the sign of a windmilling rotor; above it the curve invents
%   thrust.

persistent cachedCoef cachedJrise

if isempty(cachedJrise) || ~isequal(cachedCoef, p.rotor.CTcoef)
    r        = roots(p.rotor.CTcoef);
    positive = sort(real(r(abs(imag(r)) < 1e-10 & real(r) > 0)));
    if numel(positive) < 2
        cachedJrise = inf;
    else
        cachedJrise = positive(2);
    end
    cachedCoef = p.rotor.CTcoef;
end
Jrise = cachedJrise;
end
