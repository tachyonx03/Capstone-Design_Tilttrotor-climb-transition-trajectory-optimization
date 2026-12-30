function p = vtolParamsGravityG()
%   VTOLPARAMSGRAVITYG  Our test aircraft, Gravity V1 (4 rotors, front pair tilts).
%
%   p = VTOLPARAMSGRAVITYG() returns the same struct as VTOLPARAMSSTOCKCAP,
%   field for field, so every function that runs on the stock aircraft runs on
%   this one.  Code does not call this directly: it calls VTOLPARAMSCAP, which
%   picks the aircraft (default in this folder since 2026-10-06).
%
%   FILLED 2026-10-06 from the table in 궤적설계_진행상황.md ("코드 반영표").
%   Each value carries the tag used there:
%       [확정] bought part / design dimension      [스펙] team CAD mass properties
%       [해석] team Fluent / XFLR5 (10-05)         [자료] manufacturer / public data
%       [계산] computed from the above             [팀]   team decision
%       [제안] chosen here, not agreed yet         [가정] weak nominal value
%   [제안] and [가정] are the temporary ones - the md lists them all.
%   Fields still NaN are not read by the transition optimiser or its replay
%   check (stock replay controller gains, stock scheduler constants, initial
%   condition): checked by code search on 2026-10-06.
%
%   Sources (team git semin-kmu/Tiltrotor_eVTOL_Unified_GNC, read-only)
%       CG, inertia, rotor positions         plane/테스트기체 V1 스펙.md 2.1, 5
%       aero coefficients                    plane/테스트기체 V1 공력 데이터.md 4, 5
%       rotor table                          simulink/sim/rotor/apc12x6e_lut_review.csv
%                                            (APC PER3_12x6E.dat)
%       motor, servos                        simulink/sim/actuator/*/..._parameters.m
%
%   Body axes from the CG: x FORWARD, z DOWN.  Units: SI.  Angles in rad,
%   rotor speed in rev/s.
%
%   See also VTOLPARAMSCAP, VTOLPARAMSSTOCKCAP.

%% ---- Aerodynamics ----------------------------------------------------
% Physical constants, not aircraft data: kept.
p.aero.rho      = 1.225;
p.aero.g        = 9.80665;   % team plant value

% Whole-aircraft coefficients (wing + tail + fuselage), moment reference = CG,
% S = 0.389 m^2, c = 0.250 m, alpha from the body x-axis (wing incidence 4 deg
% is inside CL0 and Cm0).  Per rad.
% The team's Fluent table is piecewise linear; the optimiser needs a smooth
% model, so the table is replaced by straight lines through alpha = 0 and 4 deg
% (the 0-4 deg secant).  That pair reproduces the team's 20 m/s trim
% (alpha 0.91 vs 0.85 deg, elevator +1.05 vs +1.1 deg).  It over-predicts lift
% by about 5 % near 8 deg (14 m/s trim), i.e. it is optimistic at low speed.
p.aero.CL0      = 0.5002;    % [해석] Fluent alpha = 0
p.aero.CLa      = 5.10;      % [해석] Fluent 0-4 deg secant; choice of secant = [제안]
p.aero.CLq      = 8.088;     % [해석] XFLR5 T7 (b), 20 m/s
p.aero.CLDe     = 0.608;     % [해석] XFLR5 T7 (b)
p.aero.CDmin    = 0.0572;    % [해석] Fluent 3-point fit (alpha 0, 4, 8 deg). Booms, motors, servos not in the CFD shape
p.aero.K        = 0.154;     % [해석] same fit (viscous part included: do not back out e from it)
p.aero.CL_CDmin = 0.435;     % [해석] same fit
p.aero.Cm0      = 0.0361;    % [해석] Fluent alpha = 0, about the CG
p.aero.Cma      = -0.600;    % [해석] Fluent 0-4 deg secant (static margin 11.8 % MAC)
p.aero.Cmq      = -12.33;    % [해석] XFLR5 T7 (b)
p.aero.CmDe     = -1.451;    % [해석] XFLR5 T7 (b)
p.aero.A1       = 0;         % linear drag-polar term: model form, not used by the fit
p.aero.CdDe     = 0;         % [가정] same as the team plant (XFLR5 inviscid 0.031 not used)

% Body/parasite drag acting at the CG:  F_d = -dragCoeffMov * |V| * V_body.
% The Fluent CD already holds fuselage and landing gear, so only what the CFD
% shape left out goes here.  Drag area CD*A from textbook coefficients on the
% CAD sizes (2026-10-06):
%   rear motors, cylinder crossflow L/D ~1, CD 0.7, 2 x 35.8 x 36.2 mm   0.0018 m^2
%   front motors, cylinder axial flow, CD 0.8, 2 x pi/4 x 36^2 mm        0.0016 m^2
%   booms 20 x 20 x 600 mm, skin friction Cf 0.0048 (Re 8e5), 2 booms    0.0005 m^2
%   tilt servos sit in the front motors' wake: not counted
%   total 0.0039 m^2 = 17 % of the Fluent airframe CD*S (0.0236 m^2)
% Coefficients: cylinder crossflow / axial flow (EES drag tables after GE
% APEX-299 and White; Hoerner via aerospaceweb).
p.aero.dragCoeffMov = 0.5 * 1.225 * 0.0039;   % [계산] 0.0024 kg/m (0.96 N at 20 m/s)

% POSITIVE ALLOWANCE AT SPEED (alphaClip).  Since the team's whole-range table
% went in (p.aero.lonTab, below) the plant clips nothing and alphaClip is no
% longer "where the straight lines stop" (it was 8.5 deg: the 0-4 deg secant
% reaching the Fluent CLmax 1.257).  It is now a CHOICE: how close to the stall
% the plan may fly where the wing carries the weight - 10 deg, 2 deg under the
% Fluent stall (CL peak 1.2568 at 12 deg, left-right separation starting there)
% (user decision 2026-10-07 night).  The old line clip still applies to aircraft
% without lonTab (stock); this value is not read by the plant here.
p.aero.alphaClip = deg2rad(10);                             % [결정] stall 12 deg - 2 deg
% NEGATIVE side (2026-10-07).  The +8.5 deg is set by stall and does not apply
% below zero: the team XFLR5 Type 1 runs cover alpha -10 .. +10 deg (team aero
% data 2.1) and the team plant extends the same straight line to its estimated
% negative stall at -12 deg (4.3).  At -10 deg the wing section sits at
% -10 + 4 (incidence) = -6 deg, inside the NACA 4415 linear range.  The plant
% clips at -alphaClipNeg, ALPHACONSTRAINT allows down to it.  Without this field
% (stock) both sides use alphaClip.
p.aero.alphaClipNeg = deg2rad(10);                          % [해석] team XFLR5 range
% WHOLE-WING NEGATIVE LIMIT FOR THE PLAN (ALPHACONSTRAINT, both transitions).
% Fluent has no negative-angle point and the negative side of the table is a
% straight-line guess (CL -0.45 at -10 deg vs XFLR5 -0.34; drag held at its
% minimum).  The plan stays where the data can be checked: the team's planned
% Fluent -4 deg point.  Below the wing also pushes down and the rotors pay for it.
% The washed-part rule (alphaClipNeg above) is unchanged.
p.aero.alphaWingNeg = deg2rad(4);                           % [결정] whole wing, alpha >= -4 deg
p.aero.Vfloor    = 0.1;      % airspeed floor used in the qhat terms (numerical, kept)

% Alpha allowed vs airspeed, see ALPHACONSTRAINT.  THREE LEVELS (user decision
% 2026-10-07 night, the proposal "제안대로"), with the stall now in the model:
%   V >= 14 m/s       alphaClip / alphaClipNeg (+10 / -10 deg).  The wing carries
%                     the weight here (1 g stall 13.5 m/s at 5.5 kg): a stall would
%                     drop up to a fifth of the weight at once, pitch the nose down
%                     hard (Cm -0.13 -> -0.27 from 12 to 14 deg) and, in the real
%                     aircraft, roll it (Fluent: left-right separation from 12 deg,
%                     not representable in 3 DOF).  The conversion corridor's
%                     lower edge in the literature is this wing stall.
%   3 .. 10 m/s       alphaAllowMid, +-30 deg: stall ALLOWED - the rotors carry
%                     the weight and the end of the back transition brakes nose-up.
%                     30 deg = the end of the team's Fluent table; past it the
%                     model is the Viterna estimate.
%   <= 3 m/s          alphaAllowLow (pi, inert): any angle (hover, vertical
%                     descent - the angle means little with the wing's whole
%                     force under 4 % of the weight).
%   in between        smoothsteps over 10 - 14 and 3 - 4 m/s.
% History: [3 4] two levels at 8.5 deg (until 2026-10-07 evening, a model-
% validity budget for the clipped straight lines); [5 6] three levels (same
% night, before the table went in); [10 14] (2026-10-07 night - 2026-10-09).
% 2026-10-09 [10 14] -> [6 8] (user decision, a CANDIDATE to test): the 10 %
% fixed-margin back transition flew 9 - 14 s at 10 - 12 m/s with the wing at
% 16 - 22 deg (descending 2 - 4 m/s, pitch near level) while the airframe aero
% still held 43 - 64 % of the weight - post-stall lift from three Fluent points.
% [6 8] moves the stall-allowed band lower; it is NOT "stall only below 6 m/s":
% the smoothstep still allows about 20 deg at 7 m/s.  Shared by the whole wing
% and the washed part (ALPHACONSTRAINT), by both optimisers and both judges.
% Since 2026-11-06 the whole wing in BOTH transitions uses alphaFwdV below (no
% stall; the 8 m/s here had no calculation behind it).  alphaAllowV and the
% stall-allowed alphaAllowMid now only feed ALPHACONSTRAINT's 'wash' branch, read
% by the back transition's starting guess.  Why = Backup/20261106_역천이실속없음/내용.txt
p.aero.alphaAllowLow   = pi;              % inert below alphaAllowVopen(1)
p.aero.alphaAllowVopen = [3 4];           % [결정] any angle below 3 m/s
p.aero.alphaAllowMid   = deg2rad(30);     % [결정] stall allowed, up to the Fluent table's end
p.aero.alphaAllowV     = [6 8];           % [결정 후보 10-09] +10 / -10 deg from 8 m/s up (was [10 14])
% 2026-10-09 evening (review + user): the WASHED part keeps the old band.
% Tightening it with the wing made the transition pass the 35 - 55 deg tilt
% band only at 0.45 -> 0.91 g (continuation [9 12.5] -> [8 11]), for a part
% whose model is the coarse one (whole-airframe coefficients on the washed
% share of the wing, estimated negative stall).  ALPHACONSTRAINT(V, p, 'wash') reads it.
% 2026-11-06 (user decision): NO WASHED-PART ROWS in either transition (POINTCONSTG)
% and both judges only report it (CHECKTRAJECTORYG, CHECKBACKTRAJECTORYG,
% WASHRESERVEG): the washed part sits at a negative angle the whole way
% (-90 .. +1.5 deg) and presses the wing down - no stall to forbid, the press is
% the rotors' job.  This band is only read by the back transition's starting
% guess now.  The washed share is 0 - 41 % of the wing with tilt (B transition
% 10-13), not the 13 % this note used to say.
% Why = Backup/20261106_천이후류받음각제거/내용.txt
p.aero.alphaAllowVwash = [10 14];         % [결정 후보 10-09] washed part (area-equivalent speed VeqS), starting guess only (11-06)
% WHOLE WING, BOTH TRANSITIONS (요구사항 "천이 · 역천이 모두 실속 X") - two levels:
% any angle below 3 m/s, +10 / -4 deg (alphaClip / alphaWingNeg) from 4.0 m/s up,
% smoothstep in between.  4.0 m/s = where the wing's whole lift is 8.8 % of the
% weight at the 13.5 m/s stall speed - a design choice, not a verified safety
% boundary.  ALPHACONSTRAINT.
p.aero.alphaFwdV       = [3 4.0];         % [결정] whole wing, forward and back transition

% THE TEAM PLANT'S WHOLE-RANGE TABLE (2026-10-07 night, user: "얼른 가져와 아예
% 천이에도 넣어버리고").  VTOLPLANT3DOFG takes CL, CD and Cm (elevator 0) from
% it at every angle of attack - stall and post-stall included, nothing
% clipped - and adds the elevator and pitch-rate terms above the way the team
% plant does (CL + CLDe de + CLq q^, Cm + CmDe de + Cmq q^, CD from the table
% alone).  The straight lines above (CL0, CLa, CDmin/K/CL_CDmin, Cm0, Cma) are
% then used only by the trims' starting guesses and the error budgets; the
% alpha ALLOWANCE (alphaClip, alphaClipNeg, alphaAllow*) still says where the
% plan may go.  Values = team git simulink/sim/aerodynamics/
% gravity_v1_aero_parameters.m (same names), from plane/테스트기체 V1 공력
% 데이터.md 4.1 - 4.3; smoothing and why: AEROLONG.
lonT.alpha = deg2rad([0 1 2 3 4 5 6 7 8 10 12 14 20 30]);                 % [해석]
lonT.CL = [0.5002 0.5939 0.6845 0.7718 0.8561 0.9370 1.0148 1.0894 1.1609 1.2411 1.2568 ...
           1.0841 0.9621 1.0527];                                          % [해석] Fluent + fit
lonT.CD = [0.0578 0.0611 0.0668 0.0747 0.0845 0.0960 0.1090 0.1232 0.1384 0.1794 0.2298 ...
           0.2792 0.4322 0.7097];                                          % [해석]
lonT.Cm = [0.0361 0.0266 0.0165 0.0057 -0.0058 -0.0179 -0.0307 -0.0441 -0.0582 -0.0741 -0.1266 ...
           -0.2667 -0.3895 -0.4410];                                       % [해석]
lonT.CLa_neg = 5.4615;   lonT.Cma_neg = -0.5243;                           % [해석] slopes at 0, below 0
lonT.CD_min = 0.0572;    lonT.CD_K = 0.154;    lonT.CL_CDmin = 0.435;      % [해석] polar, below 0
lonT.alpha_stall_neg = deg2rad(-12);                                       % [가정] team estimate, unverified
lonT.CD_max = 1.813;     lonT.Cm_90 = -1.213;                              % [해석] Fluent 90 deg (Viterna)
p.aero.lonTab = aeroLonG(lonT);

%% ---- Geometry and inertia --------------------------------------------
p.geom.b    = 1.600;                    % [확정] span
p.geom.c    = 0.250;                    % [확정] reference chord (10-02 decision)
p.geom.S    = 0.389;                    % [확정] reference area incl. the fuselage part (tapered wing: not b*c)
p.geom.AR   = p.geom.b^2 / p.geom.S;    % 6.58.  Read by nothing
p.geom.e    = NaN;                      % read by nothing: p.aero.K is its own number
% DESIGN mass (요구사항.md), not the team CAD value: the team spec 5.1758 kg leaves
% out the carbon pipe, props, wiring and fasteners.  The team plant still uses
% 5.1758 -> ask the team to match.
p.geom.mass = 5.5;                      % [결정] 설계 질량 (요구사항.md)
p.geom.Iyy  = 0.510029;                 % [스펙] team spec 2.1 (5.1758 kg), about the CG, cruise tilt
p.geom.W    = p.geom.mass * p.aero.g;

%% ---- Where the rotors and the wing sit --------------------------------
% One entry per rotor PAIR, measured from the CG.  Team spec 5: motor centres
% in the CAD state (front motors pointing forward).  The model wants the tilt
% PIVOT for the front pair; the servo in the CAD is a plain box (CAD x 156-196 mm
% = 0.299-0.339 m from the CG, centre on the motor axis height), so the shaft
% position is unknown and the
% motor centre is used, as in the team INDI model (P.r).  [가정]
% If the pivot is the servo centre the hover arm is 0.319 m, not 0.359 m.
% CG = CAD (-0.14276, 0, 0.03962) m (team spec 2.1); heights below are from it.
p.geom.hubF   = [ 0.3587; -0.0149; 0.267];  % [스펙] front (tilting) pair  [x; z; |y|]  [m]
p.geom.hubR   = [-0.3213; -0.0049; 0.267];  % [스펙] rear  (fixed)   pair  [x; z; |y|]  [m]
p.geom.wingLE = [ 0.1428; -0.0396];         % [계산] root leading edge from the CG [x; z]  [m]
% Moment reference of the aero coefficients (CAD z 0.03642, the old CG) from the
% CG [x; z]: VTOLPLANT3DOFG moves the coefficient moment to the CG with it, as
% the team plant does (aero_force_moment.m, r_ref - r_cg).
p.aero.rRef   = [ 0; -0.0032];              % [계산] [m]

%% ---- Rotor / propeller -----------------------------------------------
% J  = |V_axial| / (D * n),  CT = polyval(CTcoef, J),  T = CT * rho * n^2 * D^4
% APC 12x6E.  Fits to the team rotor table (official APC PER3_12x6E.dat),
% 5000-9000 RPM rows pooled, J = 0 .. 0.60.  Largest error over 3000-10000 RPM:
% CT 0.0017, CQ 0.0005.  CT of the fit reaches zero at J = 0.638; the full APC
% file (to J ~0.65) reaches zero at 0.643, UIUC Vol.4 measured 0.634.
% CQ = CP / (2*pi).  UIUC measured static CT 0.104 at 6967 RPM, 12 % above the
% APC prediction (0.093): hover may need ~6 % less rpm than computed here.
p.rotor.D      = 0.3048;                                          % [확정] 12 in
p.rotor.CTcoef = [0.0833659, -0.19473, -0.0552861, 0.0927995];             % [계산]
p.rotor.CQcoef = [0.024907, -0.0360028, 0.000362045, 0.00200964, 0.00508633]; % [계산]
% AS2820 KV880 + APC 12x6 on 4S: maker's test table, 100 % throttle = 9892 RPM
% at 15.0 V under load, 44.7 A against the 45 A peak rating (ligpower.com
% product page, read 2026-10-06; same number in the team files and INDI model).
% Upper bound: a more discharged battery gives less.
p.rotor.RPMMAX = 9892;                                  % [자료]
% Idle floor as a fraction of full throttle: the stock value.  The real one
% depends on the ESC calibration and the PX4 PWM_MAIN_MIN setting ("motors
% barely spin at the minimum PWM value").  The planner switches it off anyway
% (planParamsG: allowStop = true).
p.rotor.minPWM = 0.1;                                   % [가정] stock value (989 RPM)
p.rotor.nMax   = p.rotor.RPMMAX / 60;                   % 164.87 rev/s
p.rotor.nMin   = p.rotor.minPWM * p.rotor.nMax;
% Modelling threshold, not hardware.  At 300 RPM a rotor makes 0.025 N, 0.04 %
% of the weight - the stock reasoning holds unchanged.
p.rotor.nOffGate = 300/60;                              % [제안]
p.rotor.nTrim  = 117.23;    % [계산] rev/s giving W/4 each at 5.5 kg - the stock-style check in Test/V1_hoverTrimG.
                            % The real hover trim differs front/rear (HOVERTRIMG)
p.rotor.nFW    = NaN;                                   % read by nothing
p.rotor.nFront = 2;                                     % [확정] rotors in the front (tilting) pair
p.rotor.nRear  = 2;                                     % [확정] rotors in the rear (fixed) pair

%% ---- Rotor in-plane (edgewise) force, see rotorInPlaneForceG -------
% Same coefficients as the team plant (simulink/sim/rotor/apc12x6e_rotor_parameters.m).
% H = kInPlane * n * vPerp + 0.5 * rho * fInPlane * vPerp * |vPerp|
% kInPlane = etaDrag * rho * A * D * sqrt(2 CT0 / pi)   (rotor momentum drag)
% fInPlane = sigma * CD_blade * A                       (blade plate drag, survives n = 0)
% sigma: APC 12x6E blade geometry file (12x6E-PERF.PE0), B = 2, hub 0.4 in to tip 6 in.
% etaDrag: fit to APC Electric 12x6 wind-tunnel data (Gill & D'Andrea 2019),
%   data 1432-4801 RPM, 6.9-16.4 m/s, axis/wind 3.5-90 deg, conditional on CD_blade 0.6.
p.rotor.sigma  = 0.0815516259;             % [자료] blade solidity
p.rotor.Cd0    = 0.012;                    % blade profile drag, analysis scripts only
p.rotor.CDdisc = p.rotor.sigma * 0.6;      % [가정] CD_blade 0.6 -> 0.0489

Adisc = pi * p.rotor.D^2 / 4;
p.rotor.etaDrag  = 0.094086260731;                % [자료] momentum-drag efficiency
p.rotor.kInPlane = p.rotor.etaDrag * p.aero.rho * Adisc * p.rotor.D ...
                   * sqrt(2 * polyval(p.rotor.CTcoef, 0) / pi);   % [kg] 0.000623
p.rotor.fInPlane = p.rotor.CDdisc * Adisc;      % [m^2] per rotor, 0.00357

%% ---- Rotor wash over the wing, see rotorWashG ------------------------
% Switched by p.opt.washOn (below).
% The wing section the front rotors' wash crosses, at their span station
% |y| = 0.267 m.  The wing is swept (tip LE 130 mm aft) and tapered (300 -> 170
% mm), so the root LE and the 0.25 m reference chord sit 3.1 cm too far forward
% and 1.8 cm too short there.  Read off the team assembly STL section table,
% interpolated between the 250 and 275 mm stations:
%   LE x -31.0 mm, LE height +0.2 mm, chord 268.3 mm (FRD, origin root LE)
% -> from the CG: LE (0.1428 - 0.0310, -0.0396 + 0.0002), quarter chord x 0.045.
% Only ROTORWASHG reads these; p.geom.c stays the aero reference chord.
p.wash.wingLE = [ 0.1118; -0.0394];  % [확정] 기체제작/형상_내보내기/공력치수표.csv  [m]
p.wash.chord  = 0.268;               % [확정] same table, y = 267 mm  [m]
% Multipliers on the momentum-theory wash speed and washed area.  1 = the
% theory as written, which is what the transition-optimisation literature
% uses: wing blowing factor k_w -> 2 far behind the disc (Chauhan & Martins
% 2020; tilt-wing trajectory generation, arXiv 2109.14118 [초록]), with the
% amount of flow augmentation varied as a sensitivity rather than measured.
% It is the UPPER end for a small static propeller, whose slipstream spreads
% and slows downstream (Deters, Ananda & Selig 2015, AIAA 2015-2265 [초록]):
% sweep 0.5 - 1 in the replay.
p.wash.kwScale = 1;                  % [관례] momentum theory, see above
p.wash.SsScale = 1;                  % [관례] same

%% ---- Tilt and transition schedule -------------------------------------
% tiltRate and tiltFinal are HARDWARE (tilt servo speed and range) and the
% limits read them.  The rest is the stock scheduler, used by the stock replay
% controller only - not by the optimiser or CHECKTRAJECTORYG.
% Tilt rate = the team's servo value: 0.18 s/60 deg at 6.8 V no load = 333 deg/s,
% the same rate the team plant and INDI model use (P.rate_phys 5.8178 rad/s).
% Not confirmed: no maker data for "RDS8120" was found (similar 20 kg servos
% 0.14-0.18 s/60 deg), and loaded speed is lower.  PX4 (our flight stack) puts
% no tilt-rate limit of its own by default (CA_SV_TL slew = 0).
p.sched.tiltRate     = deg2rad(60) / 0.18;  % [가정] team value, unconfirmed
p.sched.tiltCritical = NaN;
% 0 = shaft up, 90 deg = forward: PX4 tiltrotor default servo range
% (CA_SV_TL_MINA 0, MAXA 90, VT_TILT_FW = 1.0).  Mount reported to 120 deg.
p.sched.tiltFinal    = pi/2;                % [자료]
p.sched.windDownRate = NaN;
p.sched.Vt           = NaN;

p.sched.fwd.P    = NaN;
p.sched.fwd.I    = NaN;
p.sched.fwd.uMin = NaN;
p.sched.fwd.uMax = NaN;

p.sched.back.P    = NaN;
p.sched.back.I    = NaN;
p.sched.back.uMin = NaN;
p.sched.back.uMax = NaN;

%% ---- Controller (replay controller, RUNSIM3DOFG) --------------------
% Stock gains belong to the stock aircraft; V1 is flown by the team INDI.
% Ts and maxPitch are read by the optimiser (ZOH step, pitch limit).
p.ctrl.Ts = 0.002;                          % [팀] 500 Hz = 팀 INDI · PID 제어기 주기 (origin/main, 2026-11-07 확인, 전에는 200 Hz)

p.ctrl.P_Z   = NaN;
p.ctrl.D_Z   = NaN;
p.ctrl.P_VZ  = NaN;
p.ctrl.I_VZ  = NaN;
p.ctrl.D_VZ  = NaN;
p.ctrl.N_VZ  = NaN;

p.ctrl.P_PITCH      = NaN;
p.ctrl.D_PITCH      = NaN;
p.ctrl.N_PITCH      = NaN;
p.ctrl.P_PITCH_RATE = NaN;

p.ctrl.thetaRef = 0;                        % pitch reference of the hover loop
% PITCH LIMITS, ASYMMETRIC (user decision 2026-10-07 night, after a search):
%   nose down 10 deg  Schoonover 1975 (NASA transport ride study, read in the
%                     original): nose-down pitch in
%                     steady descents at most 10 deg - the only primary source
%   nose up   15 deg  no standard number found.  Transports fly about 10 deg in
%                     the climb and 12 - 25 deg only right after rotation; the
%                     end of the back transition brakes nose-up.  +-5 deg seen
%                     in eVTOL papers cites Schoonover, who does not say it.
% Read through PITCHLIMG.  maxPitch = the larger, kept for the scalings and
% the older symmetric sweep tools (they set maxPitch alone and so do not move
% these two).  Was +-10 deg (stock value).
p.ctrl.maxPitchUp   = deg2rad(15);          % [결정] see above
p.ctrl.maxPitchDown = deg2rad(10);          % [자료] Schoonover 1975
p.ctrl.maxPitch     = max(p.ctrl.maxPitchUp, p.ctrl.maxPitchDown);

p.ctrl.refFiltTau = NaN;

%% ---- Actuator / plant lags ---------------------------------------------
% Motor first-order lag = team nominal (as2820_motor_parameters.m, estimate,
% "replace after the bench test").  The tilt and the elevator are locked to
% their commands below, so this applies to the rotors only.  Measured values for
% comparable parts: motor + 9-12 in prop 0.04-0.094 s (arXiv 2311.09185,
% 2405.09871).  Pure delays (team: motor 5 ms) are not modelled.
p.lag.tau = 0.07;                           % [팀]  motor lag (rotors)
% Tilt servo LOCKED to its command (user decision 2026-10-07): the tilt is the
% rate-limited command itself, no first-order lag.  Measured small tilt servos
% respond in about 0.09 s against a 20 s transition (arXiv 2405.09871), and
% transition trajectory optimisation papers model the tilt as the control or as
% a rate-limited state, leaving servo dynamics to the controller.  The lag model
% also made the tilt creep towards 90 deg without ever reaching it; locked, the
% transition ends at exactly 90 deg.  See LAGTAUG.
p.lag.tauTilt = 0;                          % [결정]  0 = no tilt lag

%% ---- Elevator servo ----------------------------------------------------
% Hitec HS-125MG.  Hardware travel +-30 deg is a team nominal (linkage not
% measured).  The linear derivatives hold to about 15 deg: NACA TN-1517 (plain
% flaps "fairly linear through 15 deg") and the DATCOM plain-flap factor
% K' ~ 1 to 11-13 deg, 0.96-0.98 near 15 deg (team aero document 9 says the
% same).  The plan is held there.
p.act.elevMax  = deg2rad(15);    % [자료] linear range       [rad]
p.act.elevRate = deg2rad(60) / 0.13;  % [자료] hitecrcd.com, 6.0 V no load = 461 deg/s  [rad/s]
% Elevator servo LOCKED to its command (user decision 2026-10-07), for the same
% reason as the tilt: the plan moves the elevator over seconds, the servo
% answers in 0.05 s (team nominal), so the gap is 0.05 s x (elevator rate) -
% 0.1 deg at 2 deg/s.  The servo dynamics stay where they are handled: the team
% INDI carries its own actuator model (elevator 0.05 s lag + 50 ms delay).
% The rate limit above still holds.  See LAGTAUG.  Team nominal was 0.05 s.
p.act.elevTau  = 0;              % [결정]  0 = no elevator lag  [s]

%% ---- Rotor speed rate limits -------------------------------------------
% Inf is a switch (= no constraint), not a value: kept as in the stock file.
p.act.rotorRateAcc = Inf;        % max spin-up rate      [rev/s^2]
p.act.rotorRateDec = Inf;        % max spin-down rate    [rev/s^2], positive

%% ---- Options: model switches, same defaults as the stock file ----------
p.opt.stallModel  = false;
p.opt.stallA0     = p.aero.alphaClip;
p.opt.stallM      = 50;
% Front-rotor wash over the wing ON since 2026-10-07 (user decision): measured
% on the transition guess it moves the wing force by up to about a third of
% the weight mid-transition and +8 % in cruise, so a plan without it is not
% the aircraft.  The washed part gets its own angle-of-attack rows (both
% optimisers) and judge item.  The team plant has no wash yet (team aero data
% "프로펠러 후류 : 미포함 (2단계)").  false reproduces the earlier runs.
p.opt.washOn      = true;            % [결정]
p.opt.elevatorOn  = true;
p.opt.dt          = 0.001;
p.opt.tiltLimiter = 'continuous';

%% ---- Initial condition -------------------------------------------------
% Read by nothing (the run loops solve their own hover start).  Kept only so
% this struct has the same fields as the stock one.
p.ic.u      = NaN;
p.ic.w      = NaN;
p.ic.q      = NaN;
p.ic.theta  = NaN;
p.ic.h      = NaN;
p.ic.xe     = NaN;
p.ic.delta  = NaN;
p.ic.nFront = NaN;
p.ic.nRear  = NaN;
end
