# BilevelMPC

A MATLAB library for **bilevel model predictive control (BMPC)** of discrete-time linear systems, in which an upper-level MPC optimizes references for a fixed lower-level tracking MPC (`PL`). The library focuses on complementarity-free reduced bilevel MPC (`P2`) and its reference-blocked and stability-preserving variants. Direct bilevel MPC (`P1`) is also provided for comparison with the reduction. Conventional hierarchical MPC (`PH`) and centralized MPC (`PC`) are included as comparison baselines.

[Paper (arXiv:2603.29265)](https://arxiv.org/abs/2603.29265) | [CDC 2026 implementation](https://github.com/StanfordASL/Reduced_BMPC)

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/assets/architecture-dark.svg">
  <source media="(prefers-color-scheme: light)" srcset="docs/assets/architecture-light.svg">
  <img src="docs/assets/architecture-light.svg" alt="P2 cascade: upper-level MPC optimizes the reference, lower-level MPC computes the physical input, and the measured state feeds back to both controllers." width="100%">
</picture>

## Features

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/assets/features-dark.svg">
  <source media="(prefers-color-scheme: light)" srcset="docs/assets/features-light.svg">
  <img src="docs/assets/features-light.svg" alt="Exact reduction and centralized equivalence, reference blocking with a performance-degradation bound, and Lyapunov-based stability preservation." width="100%">
</picture>

- **Exact reduction:** under the paper's equivalence assumptions, reduced bilevel MPC (`P2`) recovers the optimal input set and optimal value of centralized MPC (`PC`) through the lower-level tracking interface.
- **Reference blocking:** move-blocked reduced bilevel MPC (`P2M`) reduces the reference dimension. A posteriori certificates bound the performance loss of feasible nominal blocked candidates relative to full reduced bilevel MPC (`P2`), without solving the full problem.
- **Stability preservation:** stabilized reduced bilevel MPC enforces lower-level Lyapunov decrease via the exact successor-value formulation (`P2h`) or a feasible-point construction (`P2hf`), with reference-blocked variants (`P2hM`, `P2hfM`). Under the paper's assumptions, these controllers guarantee recursive feasibility and convergence on the certified region.

## Install and create a controller

Requires MATLAB (validated with R2024b), Optimization Toolbox, and Control System Toolbox. Stabilized controllers also require a MATLAB-supported C compiler for native MEX kernels (see [MEX build instructions](docs/BUILD_MEX.md)). From the extracted package directory:

```matlab
setup_BilevelMPC();
problem = ToyConfig();
x = [-1; 0];                          % physical state: [position; velocity]

law = BilevelMPC(problem, 'P2');       % stationarity-reduced MPC
plan = law.upper(x);                   % optimize a reference and input plan
if plan.accepted
    track = law.lower(x, plan.Theta);  % constrained lower MPC for this reference
    if track.accepted
        uFromPlan = track.u;           % first input from explicit upper -> lower
    end
end

step = law.cascade(x);                 % upper -> lower -> physical input in one call
if step.accepted
    u = step.u;
end

sim = CascadeSimulator(problem, law);
trajectory = sim.rollout(x, 20);       % physical state and input histories
law.close();                           % release prepared numerical resources
```

**Plan, tracking, and feedback.** `upper(x)` selects a horizon reference `plan.Theta`; `lower(x,plan.Theta)` solves the original constrained tracking MPC for that reference. For `P2`, `cascade(x)` performs both stages and returns the physical input as `step.u`. It **solves again**, rather than consuming the previously computed `plan`. Check `accepted` before using any returned input. Other methods, particularly `PC` and the stabilized formulations, have different physical-feedback routes; see the [API reference](docs/API_REFERENCE.md).

## Choose a method

The nine controller formulations share a common physical-feedback API. Start with `P2` for reduced bilevel MPC, add `M` for reference-space blocking, or select a stabilized variant to enforce lower-level Lyapunov decrease.

| Method | Purpose |
| --- | --- |
| `P2` / `P2M` | Reduced bilevel MPC, with optional reference-space blocking |
| `P2h` / `P2hM` | Stability-preserving bilevel MPC via the exact successor-value formulation |
| `P2hf` / `P2hfM` | Stability-preserving bilevel MPC via feasible-point construction |
| `P1` | Direct bilevel MPC using SQP, for comparison with the reduction |
| `PH` | Conventional hierarchical MPC baseline with a fixed reference and constrained lower MPC |
| `PC` | Centralized MPC baseline optimizing physical inputs directly |

### Reference blocking and a performance bound

```matlab
problem = ToyConfig();
full = BilevelMPC(problem, 'P2');
M = [eye(2), zeros(2, 1); zeros(8, 2), ones(8, 1)]; % Toy: N=10, m=1
blocked = BilevelMPC(problem, 'P2', 'M', M);  % selects P2M
candidate = blocked.upper([-1; 0]);
if candidate.accepted
    delta = full.Delta([-1; 0], candidate);  % bound relative to full P2
end
blocked.close();
full.close();
```

For this Toy problem, `M` is `10 x 3`: the first two reference values vary independently, and the remaining eight share one value (`Theta = M*Xi`). **It blocks reference coordinates, not physical inputs.** The `Delta` bound applies to feasible nominal P2 candidates, not the stabilized h/hf objectives.

### Stabilized controller

```matlab
problem = ToyConfig();
law = BilevelMPC(problem, 'P2h', 'Alpha', 0.80, 'Gamma', 'auto');
settings = law.decreaseSettings();  % selected decrease parameters
x = [-0.3337; 0];                  % Toy stabilization initial state
step = law.cascade(x);
if step.accepted
    u = step.u;
end
law.close();
```

`Alpha` is the Lyapunov decrease factor. `Gamma='auto'` requires an available local LQR certificate; it is not an unconditional feasibility guarantee. Missing native kernels are built at controller preparation, before feedback.

## API documentation

- **[API reference](docs/API_REFERENCE.md)** — constructor options, problem schema and a custom-plant example, all law operations, result fields, simulation, diagnostics, offline utilities, and advanced settings.
- [Execution paths](docs/METHOD_EXECUTION_PATHS.md) — numerical route of each method.
- [Result semantics](docs/RESULT_FIELD_BOUNDARIES.md) — planned versus applied inputs and rejection behavior.

## Paper experiments (optional)

```matlab
BilevelMPCReproduce('diagnose');   % toolboxes, paths and MEX presence
BilevelMPCReproduce('paper');      % Toy + Quadrotor figures and results
```

Outputs are written under `results/`. The Quadrotor experiment loads a verified blocking design from `data/quadrotor_mb_cache.mat`; use `BilevelMPCReproduce('paper-fresh-m')` to recompute it. See [reproducibility notes](docs/REPRODUCIBILITY.md) for details. Feedback timing depends on hardware and MATLAB environment.

## Repository layout

`BilevelMPC.m` is the entry point; `internal/` contains solvers, `experiment/` contains study utilities, `examples/` contains standalone examples, and `mex_source/` with `tools/` contains native kernel sources and build scripts. `data/` contains fixed reproduction inputs.

## Paper and license

This library accompanies *Bilevel MPC for Linear Systems* by Ryuta Moriyasu, Carmen Amo Alonso, and Marco Pavone. It extends the earlier CDC 2026 implementation with a unified API, stability-preserving controllers, and updated numerical examples. The earlier implementation remains available in the separate repository linked above. Both versions share the same arXiv record. Please cite the accompanying paper if you use this software in research.

The Bilevel MPC implementation is released under the [MIT License](LICENSE). See [quadrotor model provenance](docs/MODEL_PROVENANCE_OSQP.md) for attribution and the applicable upstream license of the model data.
