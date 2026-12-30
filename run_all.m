%RUN_ALL  상승 천이 궤적 최적화를 처음부터 끝까지 다시 푸는 순서.
%
%   준비물
%     MATLAB R2026a, Optimization Toolbox, Parallel Computing Toolbox
%     CasADi 3.8.2 (https://web.casadi.org/get/) -> 압축을 External\casadi-3.8.2\ 에 풀기
%
%   순서                                     저장된 결과
%     1 초기 기준 궤적 (프로파일 + 역산)       Profile_RefTraj\Results\profile_transition_v3.mat
%     2 1 에서 출발, 원래 목적함수, T = 25 s   Transition\Results\..._ipopt_fromProfile.mat
%     3 에너지 + 시간 목적함수, T 자유         ..._ipopt_fromProfile_ipopt_energyTime_k01.mat
%     4 T = 22.9 s 고정 (최종 해)              ..._energyTime_k01_ipopt_fixT.mat
%     제약과 한계값은 Transition\Results\Gravity_original_v4.mat 의 설정을 그대로 씀.
%
%   저장된 결과는 덮어쓰지 않음. 새 결과 이름에는 아래 again 이 붙음.
%   3 단계는 저장된 2 단계 해에서 출발함 (run_energyTime 안에 이름이 고정되어 있음).
%   최종 해의 로그에 나오는 '재생 판정 pass = 0' 은 피드백 없이 명령만 넣은 판정임.
%   기체가 open-loop 불안정이라 LQR 로 보정한 재생 (replayTrackedG) 으로 판정하며, 최종 해는 합격.
%   저장된 최종 해만 보려면 :
%     addpath('Plots');   Solution_log('Gravity_original_v4_ipopt_fromProfile_ipopt_energyTime_k01_ipopt_fixT')

cap = fileparts(mfilename('fullpath'));
addpath(cap);   path_bridge();
addpath(fullfile(cap, 'Profile_RefTraj'), fullfile(cap, 'Transition', 'Optimization'), fullfile(cap, 'Transition', 'Runner'));
again = '_again';
name  = 'Gravity_original_v4_ipopt_fromProfile';

% 1 초기 기준 궤적
ref = run_profileTransition(struct('tag', ['profile_transition' again]));

% 2 초기 기준 궤적에서 출발
run_ipopt('Gravity_original_v4', 'sol', ['_fromProfile' again], ...
          struct('warmStart', ref.sol, 'maxIter', 1500, 'ipopt', struct('max_wall_time', 1800)));

% 3 에너지 + 시간
run_energyTime(0.1, ['_energyTime_k01' again]);

% 4 천이 시간 고정
run_ipoptFixT([name '_ipopt_energyTime_k01' again], 22.9, '_fixT');
