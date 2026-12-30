function s = optimization_param()
%   s = OPTIMIZATION_PARAM()
%
%     기체(플랜트) 값, 피치·받음각 한계    VTOLPARAMSGRAVITYG
%     미션·계획 한계·판정 허용폭           DESIGNSPECG
%       (Vmax, xMax, hMax, tiltRate, elevRate, nMax, VRS 0.28 등)
%
%   s.bound   변수 범위 lbNode / ubNode 중 숫자로 적혀 있던 칸
%             (transition_problem, back_transition_problem)
%   s.path    점마다 검사하는 제약 줄의 상수 (pointConstG)
%   s.speed   속도 <= Vmax 를 직선 제약으로 바꿀 때 쓰는 방향 (speedRowsG)

%% ---- 변수 범위 (lbNode / ubNode) ----------------------------------------
%   노드 미지수 순서 : [u w q theta h xe | ...]
s.bound.uMin     = -5;            % [m/s]   u 기체 앞방향 속도 하한 (상한 = Vmax)
s.bound.wMax     = 25;            % [m/s]   w 기체 아래방향 속도, +- 같은 값
s.bound.qMax     = deg2rad(60);   % [rad/s] q 피치 각속도, +- 같은 값
s.bound.hMin     = -50;           % [m]     h 고도 하한. 순방향만 (역방향은 designSpecG 로 계산)
s.bound.xeMin    = -10;           % [m]     xe 수평 거리 하한 (상한 = xMax)
s.bound.lockOpen = deg2rad(1);    % [rad]   지연 0 으로 잠긴 틸트·엘리베이터의 실제 위치
                                  %         범위를 명령 범위보다 이만큼 넓힘 (두 범위 충돌 방지)

%% ---- 경로 제약 상수 (pointConstG) --------------------------------------
s.path.vEps      = 0.01;              % [m/s] 후진 속도 여유 + |v| 를 sqrt(v^2 + vEps^2) 로 매끄럽게
s.path.coneGate  = deg2rad([95 100]); % [rad] 허용 받음각이 이 구간을 넘게 열린 곳(아주 저속)에서만 후진 여유를 켬
s.path.washVback = 0.5;               % [m/s] 세류 받는 날개 부분 허용각을 이만큼 빠른 속도에서 봄 (더 엄격)
s.path.relax     = 1;                 % [-]   후방 로터가 꺼졌을 때 후방 전진비 줄을 미는 양 (사실상 해제)
s.path.sinkRelax = 0.05;              % [-]   하강률 제약이 꺼진 구간에서 줄을 미는 양 (20 m/s 기준 1 m/s)
s.path.vrsRelax  = 0.05;              % [-]   VRS 제약이 꺼진 구간에서 줄을 미는 양
%   VRS 하강 제한을 어느 로터·상황에 걸지 정하는 스위치 (PointConstraint vrsRows, 2026-11-03)
%   0 -> 1 로 서서히 바뀜. 서서히 바뀌는 구간은 판정기가 안 보는 쪽(VRS 안 생기는 쪽)에 둠
s.path.vrsThrustLo  = 0.5;            % [-]   추력 스위치 시작 = 판정 기준(designSpecG vrsThrust, 무게 몫 10 %) x 이 값
                                      %       -> 5 % 에서 켜지기 시작, 10 % 에서 완전히 켜짐
s.path.vrsEdgeOff   = 0.005;          % [-]   옆바람 스위치 : 판정 경계(designSpecG vrsEdge, 1.0 v_h) + 이 값까지 완전히 켜짐
s.path.vrsEdgeWidth = 0.2;            % [-]   거기서부터 이 폭(v_h 배수)에 걸쳐 0 까지 줄임 -> 1.205 v_h 에서 꺼짐

%% ---- 속도 상한 근사 (speedRowsG) ---------------------------------------
%   원 sqrt(u^2 + w^2) <= Vmax 를 원 안쪽 다각형(직선 9개)으로 바꿈
s.speed.dPhi = deg2rad(10);           % [rad] 직선 사이 각도 간격 (최대 1 - cos(5 deg) = 0.4 % 엄격)
s.speed.phi  = deg2rad(-40:10:40);    % [rad] 직선 방향 (기체 x 축 기준)

%% ---- 한계 여유 모드 기본값 (lmSpecG, 2026-11-03) ------------------------
%   prob.limitMargin 을 켰을 때만 씀 (기본 꺼짐).  여유 m = 한계 중 안 쓰고 남긴 비율
%   예 : 피치 한계 15 deg, m = 0.3 -> 10.5 deg 까지만 씀
%   prob.limitMarginW / Min / Max 를 주면 그 값이 우선
s.margin.wDefault   = 1;              % [-] 항목별 가중치 기본값 (모두 같게)
s.margin.minDefault = 0;              % [-] 여유 바닥 기본값 (한계에 딱 붙어도 됨)
s.margin.maxDefault = 0.5;            % [-] 여유 천장 기본값 (한계의 절반만큼 떨어지면 더 안 애씀)
s.margin.maxCap     = 0.95;           % [-] 천장으로 넣을 수 있는 최대값. 넘으면 에러
end
