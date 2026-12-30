function dirs = path_bridge(mode)
%PATH_BRIDGE  공용 폴더를 MATLAB 경로에 등록하는 다리.  (2026-11-03)
%
%   PATH_BRIDGE()            공용 폴더를 경로에 등록
%   dirs = PATH_BRIDGE()     등록한 폴더 목록도 돌려줌 (pathsep 로 이은 문자열)
%   dirs = PATH_BRIDGE('list')  등록하지 않고 목록만 돌려줌
%
%   왜 있나
%     진입 파일(run_*, build*, plot*, 테스트 ...)은 최상위(sim3dof_capstone)가
%     어디인지만 알고 이 함수를 부름.  폴더 안 구성은 이 파일만 앎.
%     -> 폴더를 옮기거나 새로 만들면 이 파일만 고치면 됨.
%
%   등록하는 폴더 (여러 진입 파일이 같이 쓰는 것만)
%     Params          기체(vtolParamsGravityG) · 미션·판정(designSpecG) ·
%                     최적화 제약(optimization_param)
%     BaseCode\...    플랜트 · 제약 · 목적 · 실행 루프 (하위 폴더 전부)
%     TrajOpt\...     최적화 엔진 (하위 폴더 전부)
%   진입 파일마다 따로 쓰는 폴더(자기 Runner, Optimization 등)는 각자 등록.
%
%   진입 파일 쪽 사용법 (예 : Transition/Runner/buildPathG.m, 두 단계 아래)
%     capRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
%     addpath(capRoot);   path_bridge();
%
%   경로를 되돌려야 하는 테스트
%     bridge = path_bridge();   ...   rmpath(bridge);

root  = fileparts(mfilename('fullpath'));            % sim3dof_capstone
parts = [ strsplit(genpath(fullfile(root, 'Params')),   pathsep), ...
          strsplit(genpath(fullfile(root, 'BaseCode')), pathsep), ...
          strsplit(genpath(fullfile(root, 'TrajOpt')),  pathsep) ];
parts = parts(~cellfun('isempty', parts));           % genpath 끝의 빈 칸 제거
dirs  = strjoin(parts, pathsep);
if nargin > 0 && strcmpi(mode, 'list'), return, end
addpath(dirs);
end
