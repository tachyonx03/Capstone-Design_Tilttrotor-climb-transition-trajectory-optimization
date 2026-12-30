function s = designSpecG()
%DESIGNSPECG  Mission, ride-comfort and pass/fail numbers - the one place they live.
%
%   s = DESIGNSPECG() returns the numbers that say WHAT is flown and HOW it is
%   graded.  VTOLPARAMSCAP says what the AIRCRAFT is; this file says what the
%   MISSION is.  Every default elsewhere - optimiser, mission, judge, run loop,
%   plots, baseline tables - reads from here, so changing the mission is one edit
%   here and changing the aircraft is one edit there.
%
%   MISSION
%       s.Vcruise   level cruise speed at the end of the transition      [m/s]
%       s.dH        altitude gained by the climbing transition            [m]
%       s.T         default transition length handed to the optimiser     [s]
%       s.takeoff   ground takeoff and gate in front of the transition
%       s.xMax      downrange limit while transitioning                   [m]
%       s.Vmax      airspeed ceiling at every node                        [m/s]
%       s.plan      what the PLAN may use, under the hardware: tiltRate,
%                   elevRate [rad/s], nMax [rev/s], hMax [m]   (2026-10-07),
%                   rotorRateAcc/Dec [rev/s^2] (2026-11-04, 임시값),
%                   elevMax [rad] (2026-11-07), climbMax [m/s] (2026-11-07)
%                   corridor (틸트 코리도어)
%
%   BACK TRANSITION (cruise -> landing, OPTBACKTRANSITIONG)     added 2026-09-27
%       s.back.dH   altitude change, ground - cruise = -s.dH              [m]
%       s.back.T    default back-transition length (cruise -> gate)       [s]
%       s.back.landing  vertical landing below the gate, the takeoff
%                   segment mirrored: hGate, xBand, T, n   (2026-10-07)
%       s.back.sink, s.back.touchdownSink   landing sink profile and the sink
%                   at touchdown, used when a run asks     (2026-10-12)
%   The cruise speed is shared: s.Vcruise is where the back transition STARTS.
%
%   RIDE COMFORT TARGETS
%       s.azMax     vertical acceleration, J3ERQ 0 % discomfort level     [m/s^2]
%       s.jerkMax   vertical jerk                                         [m/s^3]
%   These are the values a run imposes WHEN IT ASKS FOR THEM.  OPTTRANSITIONG
%   imposes nothing unless prob.azMax / prob.jerkMax are passed, so a default
%   call behaves exactly as it always has.
%
%   JUDGE  (CHECKTRAJECTORYG, terminal state after the replay)
%       s.judge.tolV      speed error                   [m/s]
%       s.judge.tolHdot   climb rate left over          [m/s]
%       s.judge.tolH      altitude error                [m]
%       s.judge.tolTheta  pitch error                   [deg]
%       s.judge.tolQ      pitch rate left over          [deg/s]
%       s.judge.tolTilt   tilt error                    [deg]
%       s.judge.tolAccel  acceleration left over        [m/s^2]  "can keep flying"
%       s.judge.tolQdot   pitch acceleration left over  [deg/s^2]
%       s.judge.nRearEnd  rear rotor speed in cruise    [RPM]    must be stopped
%       s.judge.marginMin smallest margin that passes   [-]      0 = just not over
%       s.judge.satAllow  time allowed in saturation    [s]
%       s.judge.satJAllow time allowed outside the CT fit [s]
%       s.judge.vrsDescent / vrsEdge / vrsThrust   VRS item, see VRSCHECKG
%                         (judge only - the planner has no VRS constraint)
%   The optimiser aims at HALF of each terminal tolerance (OPTTRANSITIONG,
%   prob.term), so a plan sitting on its own edge still passes the replay.  That
%   half is computed from these numbers, never written a second time.
%   How close an actuator has to be to its command lives in SETTLETOLG.
%
%   See also VTOLPARAMSCAP, SETTLETOLG, CHECKTRAJECTORYG, OPTTRANSITIONG.

%% ---- Mission (agreed 2026-09-10; cruise speed changed 2026-10-07) --------
% THIS FOLDER = Gravity V1.  Cruise = 1.3 x stall (요구사항.md).  At the
% design mass 5.5 kg the 1 g stall speed is 13.42 m/s (Fluent CLmax 1.2568),
% rounded up to 13.5.  The stock aircraft's 13 m/s lives on in
% sim3dof_example/BaseCode/designSpecG.m.
s.Vstall  = 13.5;              % [요구사항] 1 g stall speed, 5.5 kg
s.Vcruise = 1.3 * s.Vstall;    % [요구사항] 17.55 m/s

% TAKEOFF FROM THE GROUND, VERTICAL TO 20 m, THEN THE CLIMBING TRANSITION
% (user decision 2026-10-07).  Below hGate the tilt is held at 0 and the
% aircraft may not move sideways more than xBand -> obstacle-safe vertical
% climb, as in the EASA vertiport take-off (Reference volume Type 1: vertical
% climb, then a 12.5 % climb-out).  It passes the gate WITHOUT stopping, so
% the path has no zero-speed point and no kink (the 22 deg hover-joint kink
% of the old hover-start solutions, 궤적_유도기전달.md 5-4).
% 20 m = top of the team range 10-20 m and the PX4 advice to transition at
% least 20 m above ground.  (2026-11-07 : enforced by s.takeoff.vGate below.)
% T is the time to reach the gate - fixed, the
% solver cannot pick it (no freeT for the takeoff).
% OPTTRANSITIONG uses this unless prob.takeoff is given; prob.takeoff =
% false starts from a standing hover instead.
% vGate : 관문 노드 상승 속력 하한 [m/s] = "멈추지 않고 통과" 를 실제 제약으로.
%   2.5 = 트림 연결 궤적 A 의 관문 통과 속도 (상승 상한 3 m/s 에서 17 % 여유,
%   트림연결궤적A.md 4-2).
% T = 9.5 s : 관문 2.5 m/s 와 맞춘 값. 출발 곡선 (3 차 에르미트) 최대 상승률 2.84 m/s < climbMax 3
% xLean : [결정] 2026-11-24 수직 상승 구간 (지면 -> 관문) 수평 이탈 허용 [m] (요구사항 기하학적 > 관문 근처 곡률 완화).
%   관문 근처 꺾임을 수직 구간까지 나눠 곡률을 줄이려는 것.  지도 곡선 이륙 조각 제어점 4 ~ 6 의 전방 상한
%   (1 ~ 3 = 0 : 지면에서 수직으로 뜸).  0 = 옛 방식 (이륙 곡선 정확히 수직).  xBand 는 takeoffBox 전용으로 남음
s.takeoff = struct('hGate', 20, 'gate', 'height', 'xBand', 0.05, 'T', 9.5, 'n', 30, 'vGate', 2.5, 'xLean', 10);

% dH is measured from the START of the plan.  Starting on the ground it is the
% cruise altitude itself: 80 m, i.e. 20 m vertical + 60 m gained during the
% transition.
s.dH      = 80;     % [결정] ground -> cruise altitude
% Transition length, fixed: 0 -> 17.55 m/s at 0.44 m/s^2 on average.  Not a
% minimum time.  Longer than the 25 s of the 50 m plans so the 60 m climb stays
% under the 15 deg pitch limit.  A straight speed ramp covers 351 m in 40 s,
% plus 17.55 m of settle, under the 500 m limit below.
s.T       = 40;     % [결정] s

% PATH LIMITS (user decision 2026-10-07)
%   xMax  horizontal distance from the takeoff point while transitioning, held
%         at every node of the plan (communication range and similar).
%   Vmax  airspeed ceiling at every node.  The user gave 22 or 25 m/s: 25 is the
%         team's maximum speed, 22 = 요구사항 최대 대기 속도 and leaves the front rotor
%         room (it already needs 0.96 of its top speed to hold 25 m/s level).
%         22 is used; change here to 25 if the team prefers.
s.xMax    = 500;    % [결정] m
s.Vmax    = 22;     % [결정] m/s  (22 or 25, see above)

% PLAN LIMITS (user decision 2026-10-07).  What the PLAN may use - kept under
% the hardware numbers in VTOLPARAMSGRAVITYG, which stay as they are.  The
% replay still runs against the hardware and the judge grades against it;
% these only keep the plan away from it.  Both optimisers read them and never
% go above the hardware value, whatever is asked for.
%   tiltRate  40 deg/s   The tilt and elevator lags are left out of the plan
%   elevRate  20 deg/s   (lagTauG); a slow plan is what makes that harmless.
%                        A first-order lag trails a steady slew by tau x rate:
%                        tilt 0.1 s x 40 = 4 deg, elevator 0.05 s x 20 = 1 deg.
%                        Tilt 20 -> 40 deg/s (user decision): at 20 the back
%                        transition sat on the tilt rate while braking at
%                        13 - 15 m/s with the table slope at 15 deg/(m/s)
%                        (team nominal tau).  Hardware 333 / 461 deg/s are
%                        no-load figures.
%                        Tilt was 10 deg/s until 2026-10-07 night (user: too
%                        slow).  PX4 defaults command far faster: back
%                        transition 90 -> 0 deg in VT_BT_TILT_DUR 1.0 s, front
%                        phase 2 in VT_TRANS_P2_DUR 0.5 s.  At 10 deg/s the back
%                        guess crossed tilt 45 -> 27 deg at 12 - 14 m/s, where
%                        it cannot brake and hold the weight (balance 0.163);
%                        at 20 deg/s 0.054, 30 deg/s no better.
%   nMax      9000 RPM   The maker's 9892 RPM is at 15.0 V under load, and the
%                        back transition flies on a used battery.
%   hMax      100 m      ceiling above the takeoff point (team maximum altitude)
%   vrsDescent 0.28      VRS sink / v_h the PLAN may use (2026-10-08), under the
%                        judge's s.judge.vrsDescent 0.30: the plan row holds
%                        nodes and midpoints only.  One value for the optimisers'
%                        rows (VRSCONST) and the runner's plan-limit check.
%   rotorRateAcc / rotorRateDec  50 rev/s^2 (3000 RPM/s) up / down - 로터 회전수
%                        변화율 계획 한계 (2026-11-04, 항상 켜짐).  [임시값] 모터
%                        실측 전의 가정.  10-12 시험값 그대로 (10-13 후보 해와 같음).
%                        같은 12 인치 프로펠러 실측 (Bicego 2020) 은 120 ~ 200 rev/s^2
%                        -> 우리 모터(AS2820 KV880) 램프 시험 후 바꿀 것.
%                        기체 파일(p.act)이 아니라 여기 둠 : 계획 한계일 뿐,
%                        컨트롤러가 붙는 전체 비행 시뮬의 모터는 느리게 만들지 않음.
%   elevMax   15 deg     엘리베이터 각 계획 한계 = 엘리베이터 효과가 선형인 범위
%                        (p.act.elevMax, 서보 기구 범위는 +-30 deg).  11-07 사용자 결정 :
%                        11-05 의 13.5 deg (15 x 0.9, "모든 한계 10 %") 는 근거 없는
%                        비율이라 안 씀.  제어기 몫은 재생 판정 (엘리베이터 포화 0) 으로
%                        확인.  계획 · TrimInverse · 최적화가 모두 이 값 하나를 읽음.
%   Tbounds   10 ~ 40 s  자유 T (prob.Tfree) 의 천이 구간 시간 범위. 물리적으로 증명된 범위가 아니라
%                        초기 탐색 범위 : 경계에 붙으면 넓혀서 재확인 (objective.md 2 절)
%   climbMax  3 m/s      수직 이륙 구간 (지면 -> 관문) 상승률 상한 (constraint.md 4-2,
%                        11-05 결정, 적용 범위 = 이륙 수직 구간만 11-07 사용자 결정).
%                        근거 = PX4 MPC_Z_VEL_MAX_UP 기본값 [초록].  하강 쪽은 역천이
%                        착륙 하강 줄 (s.back.sink, SINKALLOWG) 이 이미 담당.
s.plan = struct('tiltRate', deg2rad(40), 'elevRate', deg2rad(20), ...
                'elevMax', deg2rad(15), ...         % [결정] 2026-11-07 (13.5 안 씀)
                'climbMax', 3, ...                  % [결정] 2026-11-05, 이륙 수직 구간만 (11-07)
                'Tbounds', [10 40], ...             % [결정] 2026-11-05, 자유 T 탐색 범위 [s], 천이 구간만 (objective.md 6 절)
                'nMax', 9000/60, 'hMax', 100, ...   % [결정] (tilt 10 -> 20, 10-07 night)
                'vrsDescent', 0.28, ...             % [제안] 2026-10-08
                'sinkFactor', 0.9, ...              % [제안] 2026-10-12: plan sink = 0.9 x s.back.sink
                'rideFactor', 0.9, ...              % [제안] 2026-10-12: plan az / jerk = 0.9 x s.azMax / s.jerkMax
                'rotorRateAcc', 50, ...             % [임시값] 2026-11-04 rev/s^2, 모터 실측 전
                'rotorRateDec', 50);                % [임시값] 2026-11-04 rev/s^2, 모터 실측 전
% 틸트 코리도어 (TILTCORRIDOR) · 대기속력 - 틸트 표
s.plan.corridor = struct('aPre', 0.5, ...              % [m/s^2] 천이 : 가속 능력 (설계 선택)
                         'aDecFwd', -Inf, ...          % [결정] 천이 : 감속 요구 없음 (앞으로만 감). 수평 비행 가능은 그대로
                         'dp',   0, ...            % [Pa] 피토관 압력 오차 : 반영 안 함 (저속 = GPS + 바람 추정, 고속 오차는 재생 민감도에서)
                         'V0',   0, ...                % [m/s] 표 · 코리도어 첫 속력 (요구사항 : 표는 0 m/s 부터)
                         'dV',   0.5, ...              % [m/s] 틸트 표 간격
                         'tabSlopeMax', deg2rad(17), ...   % [rad per m/s] [결정] 천이 틸트 표 기울기 상한 17 deg/(m/s) (11-24 사용자 결정, 15 -> 17).
                         ...                           %   11-24 확인 : Gravity_original_v1 설정 + etaDrag 0.094 코리도어로 조립하면 15 는 출발 표 (LSQLIN) 불가,
                         ...                           %   16 부터 성립 -> 16 + 여유 1.  (아래 "천이 12.7" 은 이 조립과 안 맞음, 원인 미확인)
                         'tabSlopeMaxBack', deg2rad(25), ...   % [rad per m/s] [결정] 역천이 틸트 표 기울기 상한 25 deg/(m/s). 고정익 감속 (자유 틸트) 에서 17 은 물리 단계가 막힘
                         ...                           %   15 : 12 ~ 13 m/s 틸트 벽 (12.5 m/s 이하 틸트 40 deg 는 감속 불가, 60 deg 는 수평 비행 불가) 을
                         ...                           %   지나는 계획 틸트가 노드 사이 15.2 ~ 16.0 을 요구함.  피토 오차 +-0.7 m/s 에서 틸트 오차 11.9 deg.
                         ...                           %   면내 항력 etaDrag 0.094 코리도어에서 가능한 최소 (수평 비행 기준) : 천이 12.7 · 역천이 14.3
                         'dVBack', 0.25, ...           % [m/s] 역천이 틸트 표 간격 (제어점 71 개).  0.5 는 노드 사이 속력 변화 (최대 1.26 m/s) 보다 칸이 커서
                         ...                           %   표가 계획 틸트 모양을 못 따라감.  기울기 상한 (제어점 차이) 도 덜 보수적
                         'file', 'tiltCorridorG.mat', ...   % 천이 : 가속 aPre 만
                         'V90',  1.2*s.Vstall, ...     % [요구사항] 천이 : 이 수평 속력부터 틸트 90 deg (1.2 x 실속 = 16.2 m/s)
                         'aAccBack', -Inf, ...         % [결정] 역천이 : 가속 요구 없음 (재가속 구간 없음). 수평 비행 가능은 그대로
                         'aDecBack', 0.5, ...          % [m/s^2] 역천이 : 감속 능력
                         'tiltZeroBack', 4, ...        % [m/s] [결정] 역천이 : 이 대기속력 이하 틸트 0 (회전익, 코리도어 위 경계 0).
                         ...                           %   날개 최대 양력 = 무게의 8.8 % (실속 규칙 경계, ALPHACONSTRAINT), PX4 MPC_XY_CRUISE 3 ~ 5 사이
                         'fileBack', 'tiltCorridorBackG.mat');

%% ---- Back transition (added 2026-09-27) ---------------------------------
% THE MIRROR OF TAKEOFF + TRANSITION (user decision 2026-10-07 evening):
% cruise 80 m -> back transition -> passes the gate height 20 m DESCENDING
% without stopping -> vertical landing to the ground.  The landing segment is
% the forward takeoff segment turned round: same gate, time, node count and
% sideways band (s.back.landing).  dH is therefore measured to the GROUND
% (-s.dH = -80 m).  The forward
% problem's limits apply too: airspeed s.Vmax, s.plan, altitude under
% s.plan.hMax, and the horizontal limit s.xMax - here the distance from the
% LANDING point (the back transition's start is the farthest point).
s.back.landing = struct('hGate', s.takeoff.hGate, 'xBand', s.takeoff.xBand, ...
                        'T', 28, 'n', 56);   % [결정] 관문 · 띠 = 이륙 거울. T : 착륙 하강률 표 (s.back.sink x sinkFactor) 로 20 m 최소 23.3 s + 여유.
                                             %   25 s 는 여유 2 s 뿐이라 착륙 구간 내내 하강률 한계에 붙었음 (98 ~ 99 %) -> 28 s (사용자 결정)
                                             % n : 간격 0.5 s (명령 시계 배수, 천이 구간과 같은 간격)
s.back.dH = -s.dH;  % -80 m, cruise -> ground
s.back.xMax = 500;  % [결정] m, 역천이 수평 상한 (역천이 시작 ~ 착륙 지점). 천이 s.xMax 와 같음
% [결정] 역천이 감속 띠 (사용자 결정) : 수평 속력 Vhi ~ Vtop 에서 aMin <= dVh/dt <= aMax
%   (감속 0.3 ~ 1.2 m/s^2).  Vlo ~ Vhi · Vtop ~ Voff 에서 서서히 꺼짐 (순항 출발 · 4 m/s 아래 회전익 구간은 안 걸림).
%   최소 감속 : 15.5 m/s 를 유지하다 급제동하던 것 막음.  최대 감속 : 13 m/s 아래 기수 들어 제동할 때
%   1.3 m/s^2 부터 엘리베이터 15 deg · 받음각 10 deg 에 붙음
%   고속 최대 감속 : 13 m/s 이상 감속 + 하강 몫 (g x 하강률 / 속력) <= 1.0 m/s^2 (제어기 수평 비행 감속 성능표 기준),
%   12.5 ~ 13 m/s 에서 켜짐
s.back.speedRate = struct('aMax', -0.3, 'aMin', -1.2, 'aScale', 1, 'speed', 'horizontal', ...
                          'Vlo', 3.5, 'Vhi', 4.0, 'Vtop', s.Vcruise - 1, 'Voff', s.Vcruise - 0.5, ...
                          'aHi', -1.0, 'VonHi', 12.5, 'VfullHi', 13.0, 'hiDescent', true);
s.back.riseMax = [];   % 역천이 상승률 상한 [m/s], [] = 끔. 상승 금지는 감속 · 하강 몫을 묶어 경로를 출렁이게 함 (상승은 9 s 에 0.17 m/s 로 잠깐뿐)
% 역천이 구간 (순항 -> 관문) 길이.  80 m 순항에서 관문 20 m 까지 60 m 하강 : 저속 구간 허용 하강률 1.35 m/s 와
% 고속 감속 + 하강 몫 1.0 m/s^2 때문에 하강에 시간이 듦 (고른 감속 손계산 : 35 s 약 43 m, 50 s 약 64 m 까지)
s.back.T  = 50;     % [결정] 역천이 구간 (순항 -> 관문) [s]
s.back.climbAllow = 3;   % [제안] m, 역천이 시작 직후 허용 상승 (그 뒤 고도 단조 감소). 허용일 뿐 목적에 보상 없음
% LANDING SINK PROFILE AND TOUCHDOWN (2026-10-12, user "저렇게 다 바꾸고").
% The 10-09 plan came down 20 m in 12 s: 2.08 m/s at 5 m, 1.14 m/s at 1 m, and
% stopped 0.26 m above the ground.  Now the sink is limited by height
% (SINKALLOWG, PX4 multicopter landing defaults) wherever the rotors carry
% the weight, and the plan ends ON the ground at a steady sink:
%   sink           allowed sink [m/s] at height above ground [m]   (judge)
%   touchdownSink  sink at the last node [m/s]: under the plan's ground value
%                  0.9 x 0.3 = 0.27, so PX4's land detector (vertical speed
%                  under 0.25 m/s once the ground stops it) sees the contact
% sink : ALWAYS ON since 2026-11-04 (plan = s.back.sink x s.plan.sinkFactor,
%        switching it off is refused by ALWAYSONCHECKG).
% touchdown : still OFF unless a run asks (prob.touchdown).
s.back.sink = struct('h', [1 1.5 5 10], 'v', [0.3 0.7 0.7 1.5], ...
                     'Vgate', [10 14]);              % [자료] PX4 / [결정] gate
s.back.touchdownSink = 0.25;                         % [제안] 2026-10-12

%% ---- Settle segment (ON by default since 2026-10-07) -----------------
% After the transition the commands are held at cruise trim for s.settle.T
% seconds and every judge band above must hold at each of its s.settle.n
% nodes: "cruise reached AND held", not one instant that happens to pass.
% 1 s = 10 motor time constants, enough for the rotor speed to arrive.
% The 11 s phugoid is NOT checked here - that is the replay seam test.
% OPTTRANSITIONG uses this unless prob.settle is given; prob.settle = false
% switches it off.
s.settle = struct('T', 1, 'n', 5);

%% ---- Ride comfort ----------------------------------------------------
s.azMax   = 0.30;
s.jerkMax = 1.17;

%% ---- Judge -----------------------------------------------------------
% TIGHTENED 2026-10-07 so the transition ENDS in cruise trim (the seam to the
% cruise segment, MDfiles/임무구조_GCS연동.md 4절).  Sizing: a climb rate left
% at the end starts the long-period (phugoid) oscillation, about 11 s at
% 20 m/s (team XFLR5).  Amplitude A = hdot / w, w = 2 pi / 11 = 0.571 rad/s.
% Target A = 0.10 m = the barometer's resolution (MS5611 10 cm): anything
% smaller cannot even be seen by the aircraft.  The ride limit would allow far
% more (0.30 m/s^2 / w^2 = 0.92 m).
%   hdot  = 0.10 * 0.571 = 0.057 -> judge 0.1, plan (half) 0.05 m/s
%   accel = 0.10 * 0.571^2 = 0.033 -> plan 0.033, judge 0.067 m/s^2
% The other items shrink by the same factor 1/3.  The tilt is locked to its
% command (p.lag.tauTilt = 0) and ends at exactly 90 deg, so its band is only
% a guard.  Old values (stock era) in brackets.
% VRS (2026-10-07, all three [제안]): judged in the replay, not planned
% (MDfiles/V1_파라미터_근거.md 7-2).  Worst case in the literature is a sink of
% 0.75 v_h; 0.3 v_h is about 2.7 m/s on V1 (v_h ~ 9 m/s).  If a plan fails it,
% the planner gets a constraint then.
s.judge = struct( ...
    'tolV',      0.1, ...         % [0.3]  m/s
    'tolHdot',   0.1, ...         % [0.3]  m/s
    'tolH',      2/3, ...         % [2.0]  m
    'tolTheta',  1/3, ...         % [1.0]  deg
    'tolQ',      2/3, ...         % [2.0]  deg/s
    'tolTilt',   0.1, ...         % [1.0]  deg
    'tolAccel',  0.2/3, ...       % [0.2]  m/s^2
    'tolQdot',   5/3, ...         % [5.0]  deg/s^2
    'nRearEnd',  100, ...         % [100]  RPM  (rear thrust there < 0.001 N)
    'cruiseAmpH', 0.10, ...       % [new]  m    cruise-hold wobble limit (RUNFULLFLIGHTG seam test)
    'vrsDescent', 0.3, ...        % [new]  -    VRS: sink along the shaft / v_h, at most (VRSCHECKG)
    'vrsEdge',    1.0, ...        % [new]  -    VRS judged only where flow across the disc < this x v_h
    'vrsThrust',  0.1, ...        % [new]  -    VRS judged only for rotors making >= this x weight share
    'marginMin', 0.0, ...
    'satAllow',  0.0, ...
    'satJAllow', 0.0);
end
