function L = var_index(N, lmItems, nCp, Tfree, posOn, tubeVar, nTab)
% 변수 칸 배정표 (지도 기준 정리형, 2026-11-06)
%   Tfree = true (2026-11-07) : 맨 끝에 천이 구간 시간 T 한 칸 (L.T), 없으면 L.T = 0
%   posOn = true (2026-11-07, 위치 통로) : 노드마다 위치 [xe h] (L.pos.xe, L.pos.h 각 N 칸),
%     제어점 뒤 · 여유 칸 앞. L.nPos = N, 없으면 0 (POSITIONTUBEG)
%   노드 하나 = nv (15) 칸
%     1 ~ 6    상태 [u_b w_b q theta s s_d]   5 = 진행 위치 s (L.s), 6 = 진행 속도 s_d (L.sd)
%     7 ~ 10   구동기 상태
%     11 ~ 14  명령 4 개 (L.cmdOf)
%     15       진행 가속도 a_s (L.as) : 가상 명령, 노드 사이 직선. 명령 4 개 묶음 (nu) 밖
%   가운데 점 = 상태 6 칸 (s · s_d 포함, a_s 없음)
%   제어점 수 nCp / L.cp.xe, L.cp.h 제어점 칸 번호 / L.nTot 전체 칸 수
%   nTab > 0 : 대기속력 - 틸트 표 값 nTab 칸 (L.tab, 맨 끝).  없으면 L.nTab = 0
if nargin < 3 || isempty(nCp), nCp = 0; end
if nCp < 0 || nCp ~= round(nCp)
    error('var_index:nCp', 'nCp must be a nonnegative integer.');
end
nx = 6;   nz = 4;   nu = 4;   na = 1;
L.nx = nx;   L.nz = nz;   L.nu = nu;   L.na = na;   L.nv = nx + nz + nu + na;   L.nX = nx + nz;
L.s  = 5;   L.sd = 6;   L.as = nx + nz + nu + 1;
L.N = N;   L.nMid = N - 1;
if isempty(lmItems), lmItems = {}; end
L.nL   = numel(lmItems);
L.nCp  = nCp;
nPos = 0;
if nargin > 4 && ~isempty(posOn) && posOn, nPos = N; end
L.nPos = nPos;
L.nTot = L.nv*N + nx*L.nMid + 2*nCp + 2*nPos + L.nL;
L.mid0 = L.nv*N;
L.cp0  = L.mid0 + nx*L.nMid;
L.cp.xe = L.cp0 + (1:nCp).';
L.cp.h  = L.cp0 + nCp + (1:nCp).';
L.pos0   = L.cp0 + 2*nCp;
L.pos.xe = L.pos0 + (1:nPos).';
L.pos.h  = L.pos0 + nPos + (1:nPos).';
L.cmdOf = nx + nz + [3 1 2 4];
names = {'pitch', 'alpha', 'vrs', 'rotor', 'elevator'};
for k = 1:numel(names)
    i = find(strcmp(lmItems, names{k}), 1);
    if isempty(i), L.margin.(names{k}) = 0; else, L.margin.(names{k}) = L.nTot - L.nL + i; end
end
L.marginCols = (L.nTot - L.nL + (1:L.nL)).';
L.T = 0;
if nargin > 3 && ~isempty(Tfree) && Tfree      % 여유 칸 번호를 정한 뒤에 붙임
    L.nTot = L.nTot + 1;
    L.T    = L.nTot;
end
L.tubeW = 0;                                    % 통로 폭 변수 (2026-11-08, 기본 없음) : 맨 끝 (T 뒤) 한 칸
if nargin > 5 && ~isempty(tubeVar) && tubeVar
    L.nTot  = L.nTot + 1;
    L.tubeW = L.nTot;
end
L.nTab = 0;   L.tab = zeros(0, 1);
if nargin > 6 && ~isempty(nTab) && nTab > 0
    L.nTab = nTab;
    L.tab  = L.nTot + (1:nTab).';
    L.nTot = L.nTot + nTab;
end
end
