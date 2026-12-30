function [c, GC] = curvatureRowsG(E, P, wantJac)
%CURVATURERowsG  경로 곡선 P(s) 곡률 상한 : 곡률 반경 >= P.curv.Rmin (수직 구간 뺀 곡선의 표본점).
%   [c, GC] = CURVATURERowsG(E, P, wantJac)
%     E  EVALPOINTSG 출력 (E.cst.cp = 제어점 [xe h], nCp x 2)
%     P  문제 (P.curv : s 표본, B1 · B2 = 그 점의 곡선 1 · 2 차 미분 기저 nS x nCp, Rmin [m]).
%        P.curv 가 없거나 비면 줄 없음
%   c   표본점마다 1 줄  (kappa Rmin)^2 - 1 <= 0
%         kappa = |x' h'' - h' x''| / (x'^2 + h'^2)^(3/2)  [1/m]  (' = d/ds)
%   GC  nTot x nS (FMINCON 방향, 물리 단위 변수), 손 미분 (제어점 열만)
L = P.L;
if ~isfield(P, 'curv') || isempty(P.curv)
    c = zeros(0, 1);   GC = sparse(L.nTot, 0);   return
end
B1 = P.curv.B1;   B2 = P.curv.B2;   R2 = P.curv.Rmin^2;
cx = E.cst.cp(:, 1);   ch = E.cst.cp(:, 2);
x1 = B1*cx;   h1 = B1*ch;   x2 = B2*cx;   h2 = B2*ch;
cr = x1.*h2 - h1.*x2;                 % 굽음 (외적)
q  = x1.^2 + h1.^2;                   % |P'|^2
c  = R2 * cr.^2 ./ q.^3 - 1;
GC = [];
if ~wantJac, return, end
nS = numel(c);
D  = @(v) spdiags(v, 0, nS, nS);
a  = R2 * 2 * cr ./ q.^3;             % d c / d cr
b  = R2 * 3 * cr.^2 ./ q.^4;          % - d c / d q
Gx = D(a) * (D(h2)*B1 - D(h1)*B2) - D(b) * (2*D(x1)*B1);
Gh = D(a) * (D(x1)*B2 - D(x2)*B1) - D(b) * (2*D(h1)*B1);
[ix, jx, vx] = find(Gx.');   [ih, jh, vh] = find(Gh.');
cpX = L.cp.xe(:);   cpH = L.cp.h(:);
GC = sparse([cpX(ix); cpH(ih)], [jx; jh], [vx; vh], L.nTot, nS);
end
