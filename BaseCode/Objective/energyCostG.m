function [E, g, info] = energyCostG(V, N, nv, dtk, en, p, nTot)
%ENERGYCOSTG  총 에너지 = 계획 구간 축 에너지 + 남은 거리 순항 에너지 (2026-11-07, objective.md 2-1).
%   [E, g, info] = ENERGYCOSTG(V, N, nv, dtk, en, p, nTot)
%     V    변수 (물리 단위), 노드 블록 15 칸 = [u w q th s sd | tilt nF nR de | 명령 4 | a_s]
%     dtk  구간 시간
%     en   .Pcruise 순항 트림 동력 [W] · .Xref 비교 거리 [m] · .Vcruise [m/s]
%          .iXend 끝 수평 위치 칸 (마지막 제어점) · .eps 음의 동력 자르기 폭 [W]
%   E = 적분 [pos(PF) + pos(PR)] dt + Pcruise (Xref - x_end) / Vcruise      [J]
%     적분 = 노드 사다리꼴.  pos(x) = (x + sqrt(x^2 + eps^2)) / 2 : 음의 축 동력을 매끄럽게 0 으로
%     (objective.md 2-1-1 : 회생 이득 없음, 프리휠 가정).  앞 · 뒤 쌍 따로 자름
%   기울기 : 노드 값에 대해 중앙 차분 (전 노드 한꺼번에, 6 칸), x_end 는 직접
%   info : Eplan Erest P (노드 동력 합) PF PR (자르기 전, 부호 그대로)
iN = (0:N-1)*nv;
col = [1 2 3 7 8 9];                     % u w q 틸트 앞 뒤
Y = zeros(6, N);
for j = 1:6, Y(j,:) = V(iN + col(j)).'; end
dtk = dtk(:).';
w = zeros(1, N);   w(1:end-1) = dtk/2;   w(2:end) = w(2:end) + dtk/2;
[Pn, PF, PR] = nodePower(Y, en.eps, p);
Eplan = sum(w .* Pn);
Erest = en.Pcruise * (en.Xref - V(en.iXend)) / en.Vcruise;
E = Eplan + Erest;
info = struct('Eplan', Eplan, 'Erest', Erest, 'P', Pn, 'PF', PF, 'PR', PR);
if nargout < 2, g = []; return, end
g = zeros(nTot, 1);
for j = 1:6
    d  = 1e-6 * max(1, abs(Y(j,:)));
    Yp = Y;   Yp(j,:) = Y(j,:) + d;
    Ym = Y;   Ym(j,:) = Y(j,:) - d;
    dP = (nodePower(Yp, en.eps, p) - nodePower(Ym, en.eps, p)) ./ (2*d);
    g(iN + col(j)) = (w .* dP).';
end
g(en.iXend) = g(en.iXend) - en.Pcruise / en.Vcruise;
end

function [Pn, PF, PR] = nodePower(Y, ep, p)
[PF, PR] = rotorPowerG(Y(1,:), Y(2,:), Y(3,:), Y(4,:), Y(5,:), Y(6,:), p);
Pn = 0.5*(PF + sqrt(PF.^2 + ep^2)) + 0.5*(PR + sqrt(PR.^2 + ep^2));
end
