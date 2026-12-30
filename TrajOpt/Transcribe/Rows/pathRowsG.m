function [c, GC] = pathRowsG(E, P, group, wantJac)
%PATHROWSG  Where the limits are checked (TrajOpt, 1-3): one group of
%   inequality rows (<= 0) and its Jacobian.
%   [c, GC] = PATHROWSG(E, P, group, wantJac)
%     E      EVALPOINTSG output
%     group  'nodePath'  the two advance-ratio rows at every node   (2 N)
%            'hull'      the angle-of-attack cone on the four Bernstein
%                        coefficients of each interval's (u, w) cubic: the
%                        cubic lies inside their hull, so the limit holds
%                        over the WHOLE interval, not only at its ends
%                                                                    (12 nMid)
%            'washNode'  the extra point rows (washed cone, sink, VRS) at
%                        every node                                (nExtra N)
%            'washMid'   the same at every interval midpoint    (nExtra nMid)
%            'climb'     수직 이륙 상승률 상한 (P.climb, 2026-11-07), 이륙 노드 +
%                        그 사이 가운데 점, + 관문 노드 상승 속력 하한 1 줄 (vGateMin).
%                        P.climb 없거나 [] 면 줄 없음
%   GC is nTot x rows (FMINCON's orientation), physical variables.  The
%   alpha / VRS margin columns get their derivatives here too.
%   The 2026-10-07 optimisers' COLLOCATION rows and Jacobian blocks for these
%   groups, unchanged; CONEROWS takes the back file's form when
%   cst.coneAngleSlack is false.
L  = P.L;   p = P.p;   dtk = P.dtk;   cst = E.cst;
nx = L.nx;   nv = L.nv;   nX = L.nX;   N = L.N;   nMid = L.nMid;   nTot = L.nTot;
X  = E.X;   F = E.F;
GC = [];
switch group
    case 'nodePath'
        c = reshape(E.G(nX+1:nX+2, :), [], 1);
        if ~wantJac, return, end
        iC = zeros(2*nv*N, 1);  jC = iC;  vC = iC;  nc = 0;
        for k = 1:N
            r = 2*(k-1) + (1:2).';
            [iC, jC, vC, nc] = addTripletsG(iC, jC, vC, nc, r, (k-1)*nv + (1:nv), E.Jn{k}(nX+1:nX+2,:));
        end
        GC = sparse(jC(1:nc), iC(1:nc), vC(1:nc), nTot, 2*N);

    case 'hull'
        nCone = 12;                              % three rows at each of four coefficients
        c = zeros(nCone*nMid, 1);
        for k = 1:nMid
            B = hullCoef(X(1:nx,k), F(1:nx,k), X(1:nx,k+1), F(1:nx,k+1), dtk(k));
            c(nCone*(k-1) + (1:nCone)) = coneRows(B, p, cst);
        end
        if ~wantJac, return, end
        cMa = L.margin.alpha;
        iC = zeros(2*nCone*nv*nMid + nCone*nMid, 1);  jC = iC;  vC = iC;  nc = 0;
        E12 = zeros(2, nv);  E12(1,1) = 1;  E12(2,2) = 1;
        for k = 1:nMid
            hk = dtk(k);
            B  = hullCoef(X(1:nx,k), F(1:nx,k), X(1:nx,k+1), F(1:nx,k+1), hk);
            Jb = coneJac(B, p, cst);                  % 12 x 8, d(row)/d(b0..b3)
            Ja = E.Jn{k}(1:2,:);    Jc = E.Jn{k+1}(1:2,:);
            dBa = [ E12
                    E12 + (hk/3)*Ja
                    zeros(2,nv)
                    zeros(2,nv) ];
            dBc = [ zeros(2,nv)
                    zeros(2,nv)
                    E12 - (hk/3)*Jc
                    E12 ];
            r = nCone*(k-1) + (1:nCone).';
            [iC, jC, vC, nc] = addTripletsG(iC, jC, vC, nc, r, (k-1)*nv + (1:nv), Jb*dBa);
            [iC, jC, vC, nc] = addTripletsG(iC, jC, vC, nc, r,  k   *nv + (1:nv), Jb*dBc);
            if cMa                                    % the alpha margin scales the cone angle
                [iC, jC, vC, nc] = addTripletsG(iC, jC, vC, nc, r, cMa, lmDiff(@(cc) coneRows(B, p, cc), cst, 'mA'));
            end
        end
        GC = sparse(jC(1:nc), iC(1:nc), vC(1:nc), nTot, nCone*nMid);

    case 'washNode'
        c = reshape(E.G(nX+3:end, :), [], 1);
        if ~wantJac, return, end
        nE = cst.nExtra;
        iC = zeros(nE*nv*N + 2*nE*N, 1);  jC = iC;  vC = iC;  nc = 0;
        for k = 1:N*double(nE > 0)
            r = nE*(k-1) + (1:nE).';
            [iC, jC, vC, nc] = addTripletsG(iC, jC, vC, nc, r, (k-1)*nv + (1:nv), E.Jn{k}(nX+3:end,:));
        end
        [mCols, mNames] = marginCols(L);
        for q = find(mCols)
            for k = 1:N
                r  = nE*(k-1) + (1:nE).';
                dG = lmDiff(@(cc) PointConstraint(E.Vn(:,k), p, cc, nX), cst, mNames{q});
                [iC, jC, vC, nc] = addTripletsG(iC, jC, vC, nc, r, mCols(q), dG(nX+3:end));
            end
        end
        if cst.sinkOn && isfield(E, 'useH') && E.useH
            % 착륙 하강 줄 : 고도 = 실제 고도 (위치 변수 h, 2026-11-08, EVALPOINTSG)
            for k = 1:N
                r = nE*(k-1) + cst.nWash + 1;
                [iC, jC, vC, nc] = addTripletsG(iC, jC, vC, nc, r, L.pos.h(k), E.dSdhN(k));
            end
        elseif cst.sinkOn && L.nCp > 0     % 착륙 하강 줄 : 고도 = 곡선 → 제어점 고도 열 (2026-11-06)
            for k = 1:N
                r = nE*(k-1) + cst.nWash + 1;
                [iC, jC, vC, nc] = addTripletsG(iC, jC, vC, nc, r, L.cp.h.', sinkCpGrad(E.Vn(:,k), p, cst, nX));
            end
        end
        GC = sparse(jC(1:nc), iC(1:nc), vC(1:nc), nTot, nE*N);

    case 'washMid'
        c = E.GmW(:);
        if ~wantJac, return, end
        nE = cst.nExtra;
        iC = zeros(nE*(2*nv+nx)*nMid + 2*nE*nMid, 1);  jC = iC;  vC = iC;  nc = 0;
        for k = 1:nMid*double(nE > 0)
            r  = nE*(k-1) + (1:nE).';
            JW = E.Jm{k}(nX+3:end, :);
            [iC, jC, vC, nc] = addTripletsG(iC, jC, vC, nc, r, (k-1)*nv + (1:nv), JW*E.Mk{k});
            [iC, jC, vC, nc] = addTripletsG(iC, jC, vC, nc, r,  k   *nv + (1:nv), JW*E.Mk1{k});
            [iC, jC, vC, nc] = addTripletsG(iC, jC, vC, nc, r, nv*N + (k-1)*nx + (1:nx), JW(:, 1:nx));
        end
        [mCols, mNames] = marginCols(L);
        for q = find(mCols)
            for k = 1:nMid
                r  = nE*(k-1) + (1:nE).';
                dG = lmDiff(@(cc) PointConstraint(E.Vmid(:,k), p, cc, nX), cst, mNames{q});
                [iC, jC, vC, nc] = addTripletsG(iC, jC, vC, nc, r, mCols(q), dG(nX+3:end));
            end
        end
        if cst.sinkOn && isfield(E, 'useH') && E.useH
            % 착륙 하강 줄 : 가운데 점 고도 = (h_k + h_k+1)/2 + (dt/8)(hdot_k - hdot_k+1) (2026-11-08)
            %   hdot = u_b sin th - w_b cos th -> 노드 k · k+1 의 u_b · w_b · theta 열
            for k = 1:nMid
                r  = nE*(k-1) + cst.nWash + 1;
                d  = E.dSdhM(k);   hk = dtk(k);
                [iC, jC, vC, nc] = addTripletsG(iC, jC, vC, nc, r, [L.pos.h(k), L.pos.h(k+1)], 0.5*d*[1 1]);
                for j = [k, k+1]
                    u = X(1,j);   w = X(2,j);   th = X(4,j);
                    dHd = [sin(th), -cos(th), u*cos(th) + w*sin(th)];       % d(hdot)/d[u_b w_b theta]
                    sg  = 1 - 2*(j == k+1);                                % +dt/8 (노드 k), -dt/8 (노드 k+1)
                    [iC, jC, vC, nc] = addTripletsG(iC, jC, vC, nc, r, (j-1)*nv + [1 2 4], sg*d*(hk/8)*dHd);
                end
            end
        elseif cst.sinkOn && L.nCp > 0     % 착륙 하강 줄 : 고도 = 곡선 → 제어점 고도 열 (2026-11-06)
            for k = 1:nMid
                r = nE*(k-1) + cst.nWash + 1;
                [iC, jC, vC, nc] = addTripletsG(iC, jC, vC, nc, r, L.cp.h.', sinkCpGrad(E.Vmid(:,k), p, cst, nX));
            end
        end
        GC = sparse(jC(1:nc), iC(1:nc), vC(1:nc), nTot, nE*nMid);

    case 'climb'
        % 수직 이륙 상승률 상한 (2026-11-07) : P.climb 의 노드 · 가운데 점에서
        %   (u sin th - w cos th - vMax) / scale <= 0     ([] = 줄 없음, 역천이)
        cl = [];
        if isfield(P, 'climb'), cl = P.climb; end
        if isempty(cl)
            c = zeros(0, 1);
            if wantJac, GC = sparse(nTot, 0); end
            return
        end
        kn = cl.nodes(:).';   km = cl.mids(:).';
        un = X(1,kn);   wn = X(2,kn);   tn = X(4,kn);          % 노드 [u_b w_b theta]
        um = E.Xm(1,km);   wm = E.Xm(2,km);   tm = E.Xm(4,km);  % 가운데 점 (변수 그대로)
        c  = ([un.*sin(tn) - wn.*cos(tn), um.*sin(tm) - wm.*cos(tm)].' - cl.vMax) / cl.scale;
        % 관문 통과 (2026-11-07) : (vGateMin - 관문 노드 상승 속력) / scale <= 0, 맨 끝 1 줄
        hasG = isfield(cl, 'vGateMin') && ~isempty(cl.vGateMin);
        if hasG
            kg = cl.gateNode;   ug = X(1,kg);   wg = X(2,kg);   tg = X(4,kg);
            c  = [c; (cl.vGateMin - (ug*sin(tg) - wg*cos(tg))) / cl.scale];
        end
        if ~wantJac, return, end
        nn = numel(kn);   nm = numel(km);
        colN = (kn - 1)*nv;                                   % 노드 블록 시작
        colM = nv*N + (km - 1)*nx;                            % 가운데 점 블록 시작
        rows = [repmat(1:nn, 1, 3), nn + repmat(1:nm, 1, 3)];
        cols = [colN + 1, colN + 2, colN + 4, colM + 1, colM + 2, colM + 4];
        vals = [sin(tn), -cos(tn), un.*cos(tn) + wn.*sin(tn), ...
                sin(tm), -cos(tm), um.*cos(tm) + wm.*sin(tm)] / cl.scale;
        if hasG
            rows = [rows, repmat(nn + nm + 1, 1, 3)];
            cols = [cols, (kg - 1)*nv + [1 2 4]];
            vals = [vals, -[sin(tg), -cos(tg), ug*cos(tg) + wg*sin(tg)] / cl.scale];
        end
        GC = sparse(cols, rows, vals, nTot, nn + nm + double(hasG));

    otherwise
        error('pathRowsG:group', 'Unknown row group ''%s''.', group);
end
end

%% ------------------------------------------------------------------------
function [mCols, mNames] = marginCols(L)
% The two margins that live inside the point rows: alpha (cone) and VRS.
mCols = [L.margin.alpha L.margin.vrs];   mNames = {'mA', 'mV'};
end

function B = hullCoef(xk, fk, xk1, fk1, h)
%HULLCOEF  Bernstein coefficients of the cubic Hermite (u, w) on one
%   interval: [u0 w0 u1 w1 u2 w2 u3 w3], from the end values and slopes.
B = [ xk(1)
      xk(2)
      xk(1)  + (h/3)*fk(1)
      xk(2)  + (h/3)*fk(2)
      xk1(1) - (h/3)*fk1(1)
      xk1(2) - (h/3)*fk1(2)
      xk1(1)
      xk1(2) ];
end

function r = coneRows(B, p, cst)
%CONEROWS  Angle-of-attack cone at each of the four (u, w) coefficients:
%   positive side, negative side, and u >= 0, all divided by the cruise
%   speed.  The allowance comes from ALPHACONSTRAINT at the largest coefficient
%   speed, with the problem's rule cst.phase ('fwd' | 'back', 2026-11-06);
%   (1 - mA) is the alpha margin, applied before the 90 deg clamp.
%   Backward-speed slack: forward file gated on the angle rows too, back
%   file only on the u row (cst.coneAngleSlack, see POINTCONSTG).
u  = B(1:2:end);   w = B(2:2:end);
[aP, aN] = AlphaConstraint(max(hypot(u, w)), p, '', cst.phase);
if cst.coneAngleSlack
    gP = coneGateG(aP, cst);   gN = coneGateG(aN, cst);   % slack only at low speed
end
aP = min((1 - cst.mA)*aP, pi/2);   aN = min((1 - cst.mA)*aN, pi/2);
n  = numel(u);
if cst.coneAngleSlack
    r  = [  w*cos(aP) - u*sin(aP)
           -w*cos(aN) - u*sin(aN)
           -u ] / cst.sInflow - cst.coneEps*[gP*ones(n,1); gN*ones(n,1); ones(n,1)];
else
    r  = [  w*cos(aP) - u*sin(aP)
           -w*cos(aN) - u*sin(aN)
           -u ] / cst.sInflow - [zeros(2*numel(u), 1); repmat(cst.coneEps, numel(u), 1)];
end
end

function J = coneJac(B, p, cst)
%CONEJAC  Central differences of CONEROWS in the eight coefficients.
J = zeros(12, 8);
for i = 1:8
    hd = 1e-6 * max(1, abs(B(i)));
    bp = B;  bp(i) = bp(i) + hd;
    bm = B;  bm(i) = bm(i) - hd;
    J(:,i) = (coneRows(bp, p, cst) - coneRows(bm, p, cst)) / (2*hd);
end
end

function d = sinkCpGrad(v, p, cst, nX)
%SINKCPGRAD  d(착륙 하강 줄) / d(제어점 고도), 1 x nCp.  이 줄은 곡선 고도
%   P_h(s) 로만 제어점에 의존 → 곡선 전체를 위아래로 hd 옮기면 P_h 도 정확히 hd
%   (섞는 비율 합 = 1) → d(줄)/d(고도) 를 중앙 차분, 제어점 j 몫 = 그 값 x N_j(s)
hd = 1e-6;
iS = nX + 2 + cst.nWash + 1;                    % POINTCONSTRAINT 출력에서 착륙 하강 줄 위치
cu = cst;   cu.cp(:,2) = cst.cp(:,2) + hd;
cl = cst;   cl.cp(:,2) = cst.cp(:,2) - hd;
gu = PointConstraint(v, p, cu, nX);
gl = PointConstraint(v, p, cl, nX);
[~, ~, ~, Ns] = s_to_position(v(5), cst.cp, cst.knots, cst.splineP);
d  = (gu(iS) - gl(iS)) / (2*hd) * full(Ns);
end

function d = lmDiff(fun, cst, field)
%LMDIFF  Central difference of fun(cst) in one margin field of cst.
h  = 1e-6;
cp = cst;   cp.(field) = cst.(field) + h;
cm = cst;   cm.(field) = cst.(field) - h;
d  = (fun(cp) - fun(cm)) / (2*h);
end
