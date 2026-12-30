function [tilt, dtdV, W, dW] = TiltSchedule(V, Vtab, c, kind)
%TILTSCHEDULE  대기속력 -> 틸트 (조회표).
%   [tilt, dtdV, W, dW] = TiltSchedule(V, Vtab, c, kind)
%     V     대기속력 [m/s], 배열
%     Vtab  표 속력 격자 [m/s], 오름차순
%     c     표 값 [rad], Vtab 과 같은 개수
%     kind  'linear' (기본) : 격자 사이 직선 보간, c = 격자 속력에서의 틸트
%           'bspline'       : 3 차 B-스플라인, c = 제어점. 매듭 = 양 끝 4 겹 + 안쪽 등간격
%                             (Vtab(1) ~ Vtab(end) 를 numel(c) - 3 구간으로). 기울기 · 휨까지 이어짐,
%                             c 가 늘기만 하면 틸트도 늘기만 함. 양 끝 틸트 = c(1) · c(end)
%     tilt  틸트 [rad],  dtdV = d tilt / dV [rad per m/s]   (V 와 같은 모양)
%     W     numel(V) x numel(c) 섞는 비율 (sparse), tilt = W * c
%     dW    W 의 V 미분 (sparse), dtdV = dW * c
%   Vtab 범위 밖 : 끝 값, 기울기 0
if nargin < 4 || isempty(kind), kind = 'linear'; end
sz   = size(V);
Vtab = Vtab(:);   c = c(:);   n = numel(Vtab);   V = V(:);   m = numel(V);
Vc   = min(max(V, Vtab(1)), Vtab(n));
out  = V < Vtab(1) | V > Vtab(n);
switch lower(kind)
    case 'linear'
        j  = min(discretize(Vc, Vtab), n - 1);
        h  = Vtab(j + 1) - Vtab(j);
        a  = (Vc - Vtab(j)) ./ h;
        r  = (1:m).';
        W  = sparse([r; r], [j; j + 1], [1 - a; a], m, n);
        dW = sparse([r; r], [j; j + 1], [-1./h; 1./h], m, n);
    case 'bspline'
        if n < 4
            error('TiltSchedule:bspline', '3 차 B-스플라인은 표 값 4 개 이상.');
        end
        knots = bspline_knots([Vtab(1) Vtab(n)], n - 3, 3);
        W  = bspline_path(knots, 3, Vc, 0);
        dW = bspline_path(knots, 3, Vc, 1);
    otherwise
        error('TiltSchedule:kind', 'kind = ''linear'' | ''bspline''.');
end
dW(out, :) = 0;
tilt = reshape(full(W * c), sz);
dtdV = reshape(full(dW * c), sz);
end
