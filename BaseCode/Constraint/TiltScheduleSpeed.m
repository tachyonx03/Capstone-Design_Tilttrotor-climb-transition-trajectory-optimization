function [v, du, dw, dth] = TiltScheduleSpeed(u, w, th, kind)
%TILTSCHEDULESPEED  틸트 표에 넣는 속력.
%   [v, du, dw, dth] = TiltScheduleSpeed(u, w, th, kind)
%     u, w   기체 축 속도 [m/s] (앞, 아래),   th  피치 [rad]   (같은 모양)
%     kind   'horizontal' (기본) : 수평 속력 u cos th + w sin th
%                                  바람 없음 가정 -> 수평 지면속력 = 수평 대기속력 (요구사항 68 줄)
%            'airspeed'          : 대기속력 크기 sqrt(u^2 + w^2)
%     du, dw, dth  v 의 u, w, th 미분 (v 와 같은 모양)
if nargin < 4 || isempty(kind), kind = 'horizontal'; end
switch lower(kind)
    case 'horizontal'
        c   = cos(th);   s = sin(th);
        v   = u.*c + w.*s;
        du  = c;   dw = s;   dth = -u.*s + w.*c;
    case 'airspeed'
        v   = sqrt(u.^2 + w.^2);   vs = max(v, 1e-9);
        du  = u./vs;   dw = w./vs;   dth = zeros(size(v));
    otherwise
        error('TiltScheduleSpeed:kind', 'kind = ''horizontal'' | ''airspeed''.');
end
end
