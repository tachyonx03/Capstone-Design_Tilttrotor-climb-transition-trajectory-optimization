function v = vrsCheckG(R, p, spec)

n = numel(R.t);
if isfield(R, 'vAxF')
    vAx = [R.vAxF; R.vAxR];
    vIn = [R.vInF; R.vInR];
else
    vAx = zeros(2, n);   vIn = zeros(2, n);
    for k = 1:n
        [~, aux] = vtolPlant3DOFG(R.x(:,k), R.uAct(:,k), p);
        vAx(:,k) = [aux.vAxFront; aux.vAxRear];
        vIn(:,k) = [aux.vInFront; aux.vInRear];
    end
end

if isfield(p.rotor, 'nFront')
    cnt = [p.rotor.nFront; p.rotor.nRear];
else
    cnt = [2; 2];                               % the plant's own default
end
Teach  = [R.Tf; R.Tr] ./ cnt;                   % thrust per rotor [N]
Adisc  = pi * p.rotor.D^2 / 4;
vh     = sqrt(max(Teach, 0) / (2 * p.aero.rho * Adisc));
share  = p.geom.mass * p.aero.g / sum(cnt);     % weight per rotor [N]

sink   = max(-vAx, 0);
dRatio = sink ./ max(vh, eps);
eRatio = abs(vIn) ./ max(vh, eps);
counts = (Teach >= spec.vrsThrust * share) & (eRatio < spec.vrsEdge);
dRatio(~counts) = 0;

[perPair, iPair] = max(dRatio, [], 1);          % 1 x n, which pair is worse
[v.value, k]     = max(perPair);
v.series = perPair;
v.t      = R.t(k);
if iPair(k) == 1, v.who = '앞'; else, v.who = '뒤'; end
v.sink   = sink(iPair(k), k);
v.vh     = vh(iPair(k), k);
end
