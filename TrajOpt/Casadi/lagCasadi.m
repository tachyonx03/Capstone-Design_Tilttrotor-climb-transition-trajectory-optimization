function [a, b, f] = lagCasadi(h, P, fraction)
%LAGCASADI  구동기 지연 계수 (COMMANDLAGCOEFG) 를 전 구간에 대해. 구간 시간 h 가 숫자든 casadi.MX (자유 T) 든 됨.
%   h  1 x nM [s].  a, b  nz x nM.  f  1 x nM, 명령 비율
tau = lagTauG(P.p);   tau = tau(:);   nz = numel(tau);   nM = P.L.nMid;
if isnumeric(h)
    a = zeros(nz, nM);   b = a;   f = zeros(1, nM);
    for k = 1:nM
        [a(:,k), b(:,k), f(k)] = commandLagCoefG(h(k), tau, P.p.ctrl.Ts, P.prob.commandMode, fraction);
    end
    return
end
if ~strcmpi(P.prob.commandMode, 'continuous')
    error('lagCasadi:mode', '자유 T 는 commandMode continuous 만.');
end
f = fraction*ones(1, nM);   a = casadi.MX(nz, nM);   b = casadi.MX(nz, nM);   % b = a 로 쓰면 같은 변수를 가리킴
for i = 1:nz
    if tau(i) > 1e-12
        e = exp(-fraction*h/tau(i));
        a(i,:) = e;   b(i,:) = (fraction*h + tau(i)*(e - 1))./h;
    else
        b(i,:) = f(i);
    end
end
end
