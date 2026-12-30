# Tiltrotor Climbing-Transition Trajectory Optimization

Minimum-energy trajectory optimization for a tiltrotor that climbs and accelerates at the same time during transition.
The problem is discretized with Hermite–Simpson collocation and solved with CasADi + IPOPT in MATLAB.

![Flight path and horizontal speed](docs/flight_path_and_speed.png)

## Background

During transition the rotors carry most of the aircraft weight, so energy consumption is high. A conventional **sequential transition** climbs vertically to cruise altitude and only then accelerates, which makes this phase long.

A **climbing transition** shortens it by overlapping the climb and the acceleration. The catch is that the rotors must supply thrust for both at once, so whether it actually pays off can only be judged with a trajectory that respects every limit of the aircraft. This repository contains the code that finds such a trajectory, and the result.

In simulation, the optimized climbing transition used about 15 % less energy than a sequential transition optimized under the same conditions.

## Approach

| Choice | Why |
|---|---|
| Start from an **initial reference trajectory** | Convergence of a nonlinear problem depends on the initial guess. A flight profile is prescribed and the commands are recovered by inverse dynamics, giving a guess the aircraft can actually fly. |
| **Hermite–Simpson collocation** | States are decision variables, so limits on angle of attack and pitch are imposed directly. Only the fast-changing parts need a fine mesh, and limits can be enforced between nodes as well. |
| **CasADi + IPOPT** | Exact first and second derivatives are generated automatically, and the mostly-zero matrices are handled efficiently. Changing the objective or a constraint does not require rewriting derivatives. |
| **Penalties** in addition to energy | Minimizing energy alone gives abrupt commands that push several limits at once. The penalties leave the controller room to correct errors. |
| Verification by **LQR replay** | Collocation approximates the motion between nodes, and the aircraft is open-loop unstable. A separate closed-loop simulation checks that the trajectory can be tracked. |

## Workflow

`run_all.m` runs the following steps in order.

1. **Initial reference trajectory** – `run_profileTransition`
2. **Preparatory solve** – `run_ipopt`: removes the mismatch introduced by discretization.
3. **Energy and time optimization** – `run_energyTime`: also finds the transition time.
4. **Final solve** – `run_ipoptFixT`: fixes the transition time and aligns the commands with the control period.

## Repository layout

```
Profile_RefTraj/   initial reference trajectory
TrajOpt/
  Problem/         optimization problem setup
  Transcribe/      discretization and constraints
  Casadi/          CasADi expressions and IPOPT solver
Transition/
  Optimization/    solve scripts
  Runner/          replay and pass/fail checks
  Results/         optimization results
BaseCode/          dynamics, constraints, objective terms
Params/            aircraft parameters and settings
Plots/             result plots
```

## Usage

- MATLAB R2026a, Optimization Toolbox, Parallel Computing Toolbox
- [CasADi 3.8.2](https://web.casadi.org/get/), extracted to `External/casadi-3.8.2/`

```matlab
% Run the full workflow
run_all

% View the stored final result
addpath('Plots')
Solution_log('Gravity_original_v4_ipopt_fromProfile_ipopt_energyTime_k01_ipopt_fixT')
```

## Limitations

- Longitudinal 3-DOF model; wind and turning flight are not considered.
- Simulation results only; not validated by flight test.
- The commands must be used together with a feedback controller.
