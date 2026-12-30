# 틸트로터 상승 천이 궤적 최적화

상승과 가속을 동시에 하는 틸트로터 천이 궤적을 에너지가 최소가 되도록 최적화한다.
Hermite–Simpson collocation으로 이산화하고 CasADi + IPOPT로 푼다. (MATLAB)

![비행 경로와 속도](docs/trajectory.png)

## 배경

천이 구간에서는 로터가 기체 무게의 대부분을 받치므로 에너지 소모가 크다. 일반적인 **순차 천이**는 순항 고도까지 수직으로 상승한 뒤 가속하기 때문에 이 시간이 길다.

**상승 천이**는 상승과 가속을 겹쳐 이 시간을 줄인다. 대신 두 가지에 필요한 추력을 동시에 내야 하므로, 실제로 유리한지는 기체의 한계를 모두 지키는 궤적을 구해야 알 수 있다. 이 저장소는 그 궤적을 구하는 코드와 결과이다.

시뮬레이션에서 최적화한 상승 천이는 같은 조건으로 최적화한 순차 천이보다 에너지를 약 15 % 적게 썼다.

## 방법

| 선택 | 이유 |
|---|---|
| **초기 기준 궤적**에서 출발 | 비선형 문제는 초기값에 따라 수렴 여부가 달라진다. 비행 프로파일을 지정하고 역동역학으로 명령을 구해, 실제로 날 수 있는 궤적을 초기값으로 쓴다. |
| **Hermite–Simpson collocation** | 상태가 결정 변수라 받음각, 피치각의 한계를 바로 걸 수 있다. 급하게 변하는 구간만 잘게 나눌 수 있고, 노드 사이에서도 한계를 지키게 할 수 있다. |
| **CasADi + IPOPT** | 1차, 2차 미분을 정확하게 자동으로 계산하고, 대부분이 0인 행렬을 효율적으로 다룬다. 목적함수나 제약을 바꿔도 미분식을 다시 쓸 필요가 없다. |
| 에너지에 **penalty** 추가 | 에너지만 줄이면 명령이 급해지고 여러 한계에 동시에 가까워진다. 제어기가 오차를 고칠 여유를 남긴다. |
| **LQR 재생**으로 확인 | 최적화는 노드 사이를 근사하고 기체는 open-loop 불안정이다. 피드백을 붙인 별도 시뮬레이션으로 추종 가능한지 확인한다. |

## 풀이 순서

`run_all.m`이 아래 순서를 차례로 실행한다.

1. **초기 기준 궤적 생성** – `run_profileTransition`
2. **준비 풀이** – `run_ipopt` : 이산화하면서 생긴 어긋남을 없앤다.
3. **에너지·시간 최적화** – `run_energyTime` : 천이 시간까지 함께 구한다.
4. **최종 풀이** – `run_ipoptFixT` : 천이 시간을 고정하고 명령을 제어 주기에 맞춘다.

## 폴더 구성

```
Profile_RefTraj/   초기 기준 궤적
TrajOpt/
  Problem/         최적화 문제 구성
  Transcribe/      이산화, 제약식
  Casadi/          CasADi 식, IPOPT 솔버
Transition/
  Optimization/    풀이 실행 파일
  Runner/          재생, 판정
  Results/         최적화 결과
BaseCode/          운동 모델, 제약, 목적함수
Params/            기체 제원, 설정
Plots/             결과 그림
```

## 실행

- MATLAB R2026a, Optimization Toolbox, Parallel Computing Toolbox
- [CasADi 3.8.2](https://web.casadi.org/get/)를 `External/casadi-3.8.2/`에 압축 해제

```matlab
% 전체 풀이
run_all

% 저장된 최종 결과 보기
addpath('Plots')
Solution_log('Gravity_original_v4_ipopt_fromProfile_ipopt_energyTime_k01_ipopt_fixT')
```

## 한계

- 종방향 3자유도 모델이며 바람과 선회는 다루지 않는다.
- 시뮬레이션 결과이며 비행시험으로 검증하지 않았다.
- 구한 명령은 피드백 제어기와 함께 써야 한다.
