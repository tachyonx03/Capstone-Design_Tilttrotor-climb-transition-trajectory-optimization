function P = timeGridG(V, P)
%TIMEGRIDG  자유 T : 구간 시간을 V 의 T 칸으로 다시 계산 (2026-11-07, objective.md 4 절).
%   P = TIMEGRIDG(V, P)   P.dtk = P.dtk0 + V(L.T) * P.dtkT.  T 칸이 없으면 (L.T = 0) 그대로.
%     dtk0  고정 구간 시간 (이륙 · 정착), 천이 구간은 0
%     dtkT  d(구간 시간)/dT : 천이 구간 = 고정 비율 (노드 비율 tau_k 의 차), 나머지 0
%   제약 · 목적은 전부 P.dtk 만 읽으므로 NONLINEARCONSTRAINTS · PLANOBJECTIVEG 입구에서 이 함수만 부르면 됨.
if P.L.T > 0
    P.dtk = P.dtk0 + V(P.L.T) * P.dtkT;
end
end
