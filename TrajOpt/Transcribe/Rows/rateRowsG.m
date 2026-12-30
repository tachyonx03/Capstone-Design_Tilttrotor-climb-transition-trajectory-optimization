function [A, b, iRot, wRot] = rateRowsG(L, p, prob, dtk, tiltUp, tiltDown, tm)
%RATEROWSG  Linear rows A*V <= b on the actuators (TrajOpt, 1-3).
%   [A, b] = RATEROWSG(L, p, prob, dtk, tiltUp, tiltDown)
%   [A, b] = RATEROWSG(..., tm)  자유 T (2026-11-07) : tm.d0 · tm.dT (TIMEGRIDG 의 dtk0 · dtkT)
%   [A, b, iRot, wRot] = ...     iRot = 로터 변화율 줄 번호 (A 안), wRot = 그 줄마다 시간 무게 [s]
%                                ('gap' = 노드 사다리꼴, 명령 시계 줄 = Ts). LIMITBANDG 띠 벌점용
%     틸트 · 잠긴 엘리베이터 변화율 줄 : 구간 시간이 T 에 선형 -> T 열 추가, 줄은 그대로 선형
%     피치 줄 : T x q 곱이라 비선형 -> 기준 T 의 dtk 그대로 둠 (근사). 피치 한계에 안 붙는 동안만
%               유효하고, 자유 T 풀이 뒤 T 고정 다듬기에서 정확한 줄로 다시 확인함
%     로터 : prob.rotorRateMode 'gap' (아래)
%     L                 VAR_INDEX
%     prob              elevRate, rotorRateAcc / Dec, commandMode, ...
%     tiltUp, tiltDown  allowed tilt-command slew up / down [rad/s]; 0 makes
%                       the tilt one-way (forward: down 0, back: up 0)
%   Rows, in this order:
%     tilt command slew between nodes            2 (N-1)
%     elevator: command slew between nodes when locked (p.act.elevTau = 0),
%               else command - state gap        2 (N-1) or 2 N
%     pitch: the two inner Bernstein coefficients of each interval's theta
%            cubic inside the nose-up / nose-down limits (PITCHLIMG)
%                                                4 (N-1)
%     rotor spin-up / spin-down on the 5 ms command clock (ROTORHOLDROWS),
%            when prob.rotorRateAcc / Dec are finite
%            rotorRateMode 'gap' (2026-11-07, 자유 T 용) : 노드마다 |명령 - 실제| <= 변화율 x tau
%            (ROTORGAPROWS).  명령이 구간에서 직선이면 그 차이는 구간 안에서 단조라 노드만 봐도 됨.
%            5 ms 줄은 줄 수가 T 를 따라 바뀌어서 자유 T 에 못 씀
%   The 2026-10-07 optimisers' RATELIMITS + ROTORHOLDROWS, unchanged, less
%   what was retired on 2026-11-01: the 'node' rotor-rate form (only needed by
%   the free final time) and the single shared margin (maxMargin).
if strcmpi(prob.rotorRateMode, 'node')
    error('rateRowsG:retired', ...
          'rotorRateMode ''node'' was retired on 2026-11-01 (free final time). Use ''zoh''.');
end
N  = L.N;   nv = L.nv;   nx = L.nx;   nz = L.nz;   nTot = L.nTot;
iTiltCmd   = nx + nz + 3;
iElevState = nx + nz;                  % deAct is the last actuator state
iElevCmd   = nx + nz + 4;
iQ         = 3;                        % x = [ub wb q theta s s_d]
iTheta     = 4;
rAcc = prob.rotorRateAcc;   rDec = prob.rotorRateDec;
hasAcc = isfinite(rAcc);    hasDec = isfinite(rDec);   % Inf -> row omitted
elevLocked = elevLockedG(p);
nElev = 2*N - 2*double(elevLocked);    % per node, or per interval when locked

rows = 2*(N-1) + nElev + 4*(N-1);
A = spalloc(rows, nTot, 5*rows);
b = zeros(rows, 1);
r = 0;
% 변화율 줄의 구간 시간 : 고정 몫 d0 (b 쪽) + T 몫 dT (T 열, 자유 T 일 때만)
hasT = L.T > 0;
d0 = dtk;
if hasT, d0 = tm.d0; end
for k = 1:N-1                          % prob.tiltRate = plan limit (s.plan)
    ia = (k-1)*nv + iTiltCmd;   ib = k*nv + iTiltCmd;
    r = r + 1; A(r, ib) =  1; A(r, ia) = -1; b(r) = tiltUp * d0(k);
    if hasT, A(r, L.T) = -tiltUp * tm.dT(k); end
    r = r + 1; A(r, ib) = -1; A(r, ia) =  1; b(r) = tiltDown * d0(k);
    if hasT, A(r, L.T) = -tiltDown * tm.dT(k); end
end
if elevLocked                          % elevator = command: slew between nodes
    for k = 1:N-1
        ia = (k-1)*nv + iElevCmd;   ib = k*nv + iElevCmd;
        r = r + 1; A(r, ib) =  1; A(r, ia) = -1; b(r) = prob.elevRate * d0(k);
        if hasT, A(r, L.T) = -prob.elevRate * tm.dT(k); end
        r = r + 1; A(r, ib) = -1; A(r, ia) =  1; b(r) = prob.elevRate * d0(k);
        if hasT, A(r, L.T) = -prob.elevRate * tm.dT(k); end
    end
else                                   % first-order servo: gap to its own state
    tauAll = lagTauG(p);   tauE = tauAll(4);
    for k = 1:N
        base = (k-1)*nv;
        r = r+1; A(r, base+iElevCmd) =  1; A(r, base+iElevState) = -1; b(r) = prob.elevRate*tauE;
        r = r+1; A(r, base+iElevCmd) = -1; A(r, base+iElevState) =  1; b(r) = prob.elevRate*tauE;
    end
end
[pUp, pDn] = pitchLimG(p);           % nose up / nose down (2026-10-07)
for k = 1:N-1                          % pitch: the two inner Bernstein coefficients
    ba = (k-1)*nv;   bb = k*nv;
    % b1 = theta_k + (h/3) q_k
    r = r+1; A(r, ba+iTheta) =  1; A(r, ba+iQ) =  dtk(k)/3; b(r) = pUp;
    r = r+1; A(r, ba+iTheta) = -1; A(r, ba+iQ) = -dtk(k)/3; b(r) = pDn;
    % b2 = theta_k+1 - (h/3) q_k+1
    r = r+1; A(r, bb+iTheta) =  1; A(r, bb+iQ) = -dtk(k)/3; b(r) = pUp;
    r = r+1; A(r, bb+iTheta) = -1; A(r, bb+iQ) =  dtk(k)/3; b(r) = pDn;
end
if r ~= rows
    error('rateRowsG:rows', 'rateRowsG filled %d of %d rows.', r, rows);
end
iRot = zeros(0, 1);   wRot = zeros(0, 1);
if hasAcc || hasDec
    if strcmpi(prob.rotorRateMode, 'gap')
        [A2, b2] = rotorGapRows(N, nv, nx, nz, p, prob, nTot);
        wNode = zeros(N, 1);   wNode(1:end-1) = dtk(:)/2;   wNode(2:end) = wNode(2:end) + dtk(:)/2;
        wRot  = repmat(wNode, size(A2, 1)/N, 1);
    else
        [A2, b2] = rotorHoldRows(N, nv, nx, nz, p, prob, dtk, nTot);
        wRot  = p.ctrl.Ts * ones(size(A2, 1), 1);
    end
    iRot = size(A, 1) + (1:size(A2, 1)).';
    A = [A; A2];   b = [b; b2];
end
end

%% ------------------------------------------------------------------------
function [A, b] = rotorGapRows(N, nv, nx, nz, p, prob, nTot)
%ROTORGAPROWS  노드마다 sgn (n_cmd - n) <= 변화율 x tau (2026-11-07, 자유 T 용, T 와 무관).
tauAll = lagTauG(p);
slots  = [nx+nz+1, nx+2, tauAll(2); nx+nz+2, nx+3, tauAll(3)];    % 명령 칸, 상태 칸, tau
base   = (0:N-1).'*nv;
iR = [];   jC = [];   vA = [];   b = [];   nr = 0;
for m = 1:2
    for sgn = [1 -1]
        lim = prob.rotorRateAcc;
        if sgn < 0, lim = prob.rotorRateDec; end
        if ~isfinite(lim), continue, end
        rr = nr + (1:N).';
        iR = [iR; rr; rr];                                         %#ok<AGROW>
        jC = [jC; base + slots(m,1); base + slots(m,2)];           %#ok<AGROW>
        vA = [vA; sgn*ones(N,1); -sgn*ones(N,1)];                  %#ok<AGROW>
        b  = [b; repmat(lim*slots(m,3), N, 1)];                    %#ok<AGROW>
        nr = nr + N;
    end
end
A = sparse(iR, jC, vA, nr, nTot);
end

%% ------------------------------------------------------------------------
function [A, b] = rotorHoldRows(N, nv, nx, nz, p, prob, dtk, nTot)
%ROTORHOLDROWS  Rotor spin-up / spin-down at every 5 ms tick of the runner's
%   held command: n_j - n_cmd,j stays within rate * tau, with the lagged rotor
%   n_j written exactly as a linear function of the node commands (the held
%   schedule through the exact first-order lag from n_0 at the first node).
Ts     = p.ctrl.Ts;
tauAll = lagTauG(p);                   % [tilt; front; rear; elevator]
tk     = [0; cumsum(dtk(:))];          % node times
M      = floor(tk(end)/Ts) + 1;        % ticks at 0, Ts, ..., the replay's grid
tj     = (0:M-1).' * Ts;

S = interpMatrix(tk, tj);              % M x N, held command from node commands

rAcc = prob.rotorRateAcc;   rDec = prob.rotorRateDec;
hasAcc = isfinite(rAcc);    hasDec = isfinite(rDec);

rot = struct( ...
    'cmdSlot', {nx+nz+1,   nx+nz+2}, ...   % u = [nF nR tilt de]
    'stSlot',  {nx+2,      nx+3   }, ...   % z = [tilt nF nR de]
    'tau',     {tauAll(2), tauAll(3)});

iRow = [];  jCol = [];  val = [];  b = [];
nr = 0;
for m = 1:numel(rot)
    tau = rot(m).tau;
    a   = exp(-Ts/tau);
    % n_j = P(j,:) * ncmd_nodes + q(j) * n_0
    P = zeros(M, N);   q = zeros(M, 1);   q(1) = 1;
    Sf = full(S);
    for j = 2:M
        P(j,:) = a*P(j-1,:) + (1-a)*Sf(j-1,:);
        q(j)   = a*q(j-1);
    end
    E = Sf - P;
    % row: sgn * (ncmd_j - n_j) <= lim * tau
    cols  = (0:N-1).'*nv + rot(m).cmdSlot;      % node command columns
    col0  = rot(m).stSlot;                      % n_0 lives at the first node
    keep  = abs(E) > 1e-13 * max(abs(E(:)));    % a^k decay -> banded in practice

    for sgn = [1 -1]
        if sgn ==  1 && ~hasAcc, continue; end
        if sgn == -1 && ~hasDec, continue; end
        if sgn == 1, lim = rAcc; else, lim = rDec; end
        [jj, kk] = find(keep);                  % tick, node
        iRow = [iRow; nr + jj;              nr + (1:M).'];        %#ok<AGROW>
        jCol = [jCol; cols(kk);             repmat(col0, M, 1)];  %#ok<AGROW>
        val  = [val;  sgn*E(keep);          -sgn*q];              %#ok<AGROW>
        b    = [b;    repmat(lim*tau, M, 1)];                     %#ok<AGROW>
        nr   = nr + M;
    end
end
A = sparse(iRow, jCol, val, nr, nTot);
end

function S = interpMatrix(tk, tj)
%INTERPMATRIX  M x N linear interpolation from node values at tk to tj.
N = numel(tk);   M = numel(tj);
k = discretize(tj, tk);
k(tj <= tk(1))   = 1;
k(tj >= tk(end)) = N - 1;
h = tk(k+1) - tk(k);
w = min(max((tj - tk(k)) ./ h, 0), 1);
S = sparse([1:M, 1:M].', [k; k+1], [1-w; w], M, N);
end
