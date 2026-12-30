function [P, dP, ddP, N, dN] = s_to_position(s, C, knots, p)
% 경로 진행도 s → 지도 곡선 위 위치 [전방, 고도]
%   곡선 P(s) = N(s) * C  (N = 섞는 비율, 줄마다 합 1)
%
% 입력
%   s      경로 진행도 (n 개), knots 범위 안 (0 = 출발 · κ = 관문 · 1 = 끝)
%   C      제어점 (nCp x 2) = [전방 x_e, 고도 h]
%   knots  매듭 줄 (예 bspline_knots([0 kappa 1], [1 1], 5, 3))
%   p      차수 (예 5)
%
% 출력
%   P    (n x 2)          위치 [전방, 고도]
%   dP   (n x 2)          dP/ds   = 곡선 방향
%   ddP  (n x 2)          d2P/ds2 = 곡선 굽음
%   N    (n x nCp sparse) 섞는 비율. P  = N  * C → 제어점 j 를 1 움직이면 P 가 N(:,j) 만큼
%   dN   (n x nCp sparse) N 의 s 미분. dP = dN * C
%
% 관문 (κ 3 겹) 에서 P · dP · ddP 는 이어짐 (C2), 3 번 미분은 끊김 → 이 함수는 ddP 까지만
s = s(:);
nCp = numel(knots) - p - 1;
if size(C, 1) ~= nCp || size(C, 2) ~= 2
    error('s_to_position:C', 'C must be %d x 2 ([x_e, h] per control point).', nCp);
end

N  = bspline_path(knots, p, s, 0);
dN = bspline_path(knots, p, s, 1);
P  = full(N  * C);
dP = full(dN * C);
if nargout >= 3
    ddP = full(bspline_path(knots, p, s, 2) * C);
end
end
