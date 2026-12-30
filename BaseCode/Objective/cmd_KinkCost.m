function [J, g] = cmd_KinkCost(V, N, nv, dtk, scale, nTot)
%CMD_KINKCOST  명령 꺾임 항 K 와 기울기 (2026-11-07, objective.md 2-4).
%
%   [J, g] = CMD_KINKCOST(V, N, nv, dtk, scale, nTot)
%     V      설계 변수 (물리 단위). 앞에서부터 노드 블록 nv 칸 x N (VAR_INDEX)
%     N, nv  노드 수, 노드 블록 칸 수
%     dtk    구간 길이 [s] (N-1 개)
%     scale  명령 4 개 기준 크기 [nMax; nMax; pi/2; elevMax] (PLANOBJECTIVEG 의 S 와 같음)
%     nTot   전체 변수 수
%     J      K,  g = dK/dV (nTot x 1)
%
%   왜 : 명령 변화율 S 는 명령을 "빨리" 바꾸는 것만 막음.  일정한 빠르기로 가다 한
%   노드에서 갑자기 멈추거나 출발하는 것 (꺾임) 은 거의 못 막음 (10-13 천이 해 틸트
%   급정지 : 20 deg/s 에서 0.025 s 만에 0).
%
%   식 : 명령 = 노드 사이 직선 -> 구간마다 기울기 일정, 꺾임 = 노드에서 앞뒤 기울기 차이
%       sig_i,k = (c_i,k+1 - c_i,k) / h_k                         구간 k 의 기울기
%       K = sum_{k=2}^{N-1} sum_i ((sig_i,k - sig_i,k-1) / scale_i)^2 / ((h_k-1 + h_k)/2)
%         ~ 적분 (c''_i / scale_i)^2 dt     (간격이 같으면 2 차 차분^2)
%   대상 = 명령 4 개 (노드 11 ~ 14 칸 [nF nR tilt de]).  진행 가속도 a_s (15 칸) 는 안 넣음.
%
%   주의 : 꺾임 한 곳의 값 = (기울기 차)^2 / 간격 -> 같은 꺾임도 간격이 좁으면 크게
%   잡힘 (격자에 따라 다름).  그래서 기준값 K0 는 같은 격자의 출발값에서 계산함
%   (TRANSITION_PROBLEM prob.objRef = 'start').
%
%   See also PLANOBJECTIVEG, PITCHRATECOSTG, PITCHACCCOSTG.
iC = 11:14;                                   % 명령 4 칸 (PLANOBJECTIVEG smoothness 와 같음)
J  = 0;
g  = zeros(nTot, 1);
for k = 2:N-1
    ia = (k-2)*nv + iC;                       % 노드 k-1
    ib = (k-1)*nv + iC;                       % 노드 k (꺾이는 곳)
    ic =  k   *nv + iC;                       % 노드 k+1
    h1 = dtk(k-1);   h2 = dtk(k);
    d  = ((V(ic) - V(ib))/h2 - (V(ib) - V(ia))/h1) ./ scale;   % 기울기 차 / 기준 크기
    w  = 2 / (h1 + h2);
    J  = J + w * sum(d.^2);
    gd = 2 * w * d ./ scale;
    g(ia) = g(ia) + gd / h1;
    g(ib) = g(ib) - gd * (1/h1 + 1/h2);
    g(ic) = g(ic) + gd / h2;
end
end
