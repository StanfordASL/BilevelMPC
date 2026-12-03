# BilevelMPC MATLAB API reference

This page covers the supported controller interface and related analysis/simulation utilities in the distributed package. For a short introduction, start with the [README](../README.md). For the numerical routes behind the nine formulations, see [METHOD_EXECUTION_PATHS.md](METHOD_EXECUTION_PATHS.md).

## 1. Construct a controller

```matlab
setup_BilevelMPC();
problem = ToyConfig();
law = BilevelMPC(problem, 'P2');
% ... use law.upper, law.cascade, etc. ...
law.close();
```

`BilevelMPC(problem, method, ...)` returns a scalar MATLAB struct of function handles, rather than a class that you invoke directly. Construct a separate `law` for each method. Call `law.close()` when finished; `close()` may be called more than once.

| Method | Formulation | Distinguishing behavior |
| --- | --- | --- |
| `PH` | Hierarchical tracking baseline | Fixed steady reference; original constrained lower tracking QP |
| `P1` | Direct bilevel reference problem | Local SQP optimization; optional initial reference for `upper` |
| `P2` | Stationarity-reduced nominal problem | Full reference coordinates; exposes `blocked`, `Delta`, and QP views |
| `P2M` | Reduced nominal problem | Fixed lower-dimensional reference basis `M` |
| `PC` | Centralized nominal comparator | Optimizes physical input; bypasses lower tracking in `cascade` |
| `P2h` | Exact stability-constrained formulation | Successor-value QCQP and physical restoration |
| `P2hM` | Blocked exact formulation | As `P2h`, with reference basis `M` |
| `P2hf` | Feasible stability-constrained formulation | Prepared explicit lower-value map, anchors, native kernels |
| `P2hfM` | Blocked feasible formulation | As `P2hf`, with reference basis `M` |

Names are case-insensitive when parsed. `BilevelMPC(problem,'P2','M',M)` selects `P2M`, and likewise `P2hM`/`P2hfM` for `P2h`/`P2hf`. You can also request an explicit `*M` name with `M` supplied. `M` is not accepted for `PH`, `P1`, or `PC`.

### Constructor options

Options can be passed as MATLAB name/value pairs, a scalar struct, or a mixture of nonduplicated settings. A numeric basis can also be supplied positionally (for example `BilevelMPC(problem,'P2',M)`). Method names are always the second positional argument.

| Option | Methods | Meaning |
| --- | --- | --- |
| `M` | `P2M`, `P2hM`, `P2hfM` | Full-column-rank real reference basis of size `(N*m) x r`; supplying it to an unblocked family name selects its blocked version. |
| `Alpha` | h/hf families | Required scalar decrease factor strictly between 0 and 1. |
| `Gamma` | h/hf families | Optional positive level or literal `'auto'` (requires a qualifying local LQR proof). |
| `solverOptions` | All | Partial overrides to the nominal/stabilized stationarity solver profile. |
| `qcqpOptions` | Exact `P2h`/`P2hM` | Partial numerical overrides for the joint QCQP solver. |
| `preparation` | Stabilized methods (subject to terminal policy) | Offline seed, value-map, and numerical preparation configuration. |

For example:

```matlab
law = BilevelMPC(ToyConfig(), 'P2', ...
    'solverOptions', struct('OptimalityTolerance', 2e-6));
law.close();

law = BilevelMPC(ToyConfig(), 'P2h', ...
    struct('Alpha', 0.80, 'Gamma', 'auto'));
law.close();
```

Use either the nested `decrease=struct('Alpha',...,'Gamma',...)` spelling or flat `Alpha`/`Gamma`, not both. The flat spelling is recommended. `Alpha`/`Gamma` cannot be supplied to nominal methods. For nominal methods, the accessor `decreaseSettings()` exposes **reporting thresholds only**, not an enforced decrease constraint.

### Physical problem structure

`problem` is a scalar struct describing a discrete-time LTI plant and two MPC layers; see [ToyConfig.m](../ToyConfig.m) and [QuadrotorConfig.m](../QuadrotorConfig.m) for concrete complete schemas.

| Field | Contents |
| --- | --- |
| `model.A`, `model.B` | Physical system matrices, `A` of size `n x n`, `B` of size `n x m` |
| `N` | Positive integer prediction horizon |
| `SampleTime` | Positive sampling interval (needed by simulation/offline preparation) |
| `lower.cost`, `upper.cost` | Layer costs (quadratic `Q`, `R`; terminal `P` where specified; optional reference and linear terms) |
| `lower.constraints`, `upper.constraints` | Physical affine constraints, including bounds and optional stage/terminal rows |
| `lower.terminalDesign.method` | `'dare-given-polytope'` or `'dare-invariant-polytope'` |
| `steadyState.basis` | Optional `(n+m) x m` basis for `ker([I-A,-B])` |
| `stabilityTarget` | Optional target with `theta` or physical `x`, `u` |

A lower-level input bound (`lower.constraints.bounds.uMin` and `.uMax`) is required. The invariant-terminal policy also requires its stage constraints and terminal seed; the fixed-terminal policy uses explicitly supplied terminal rows. The code screens dimensions, constraints, and method-specific applicability during construction.

### Define your own physical problem

The following example defines a scalar plant without relying on `ToyConfig()`.
It uses a DARE terminal cost and explicitly prescribed terminal inequalities.

```matlab
setup_BilevelMPC();
problem = struct('N', 3, 'SampleTime', 0.3, ...
    'model', struct('A', 0.8, 'B', 0.3));
problem.lower.cost = struct('Q', 1, 'R', 1);
problem.lower.terminalDesign = struct('method', 'dare-given-polytope');
problem.lower.constraints.bounds = struct('uMin', -1, 'uMax', 1);
problem.lower.constraints.terminal = struct('A', [1; -1], 'b', [1; 1]);
problem.upper.cost = struct('Q', 1, 'R', 1, 'P', 0);
problem.upper.constraints = struct();   % no additional upper constraints

law = BilevelMPC(problem, 'P2');
x = 0.4;
step = law.cascade(x);
if step.accepted
    xNext = problem.model.A*x + problem.model.B*step.u;
end
law.close();
```

`model`, `N`, the two layer costs and constraint structs, lower input bounds,
and the lower terminal policy with its required data are the core problem
specification. The upper terminal weight `P` is explicit (use zero to omit
it). `SampleTime` is needed for simulation; the matrices must already be
discrete-time. `steadyState` and `stabilityTarget` are optional, and the
lower terminal cost is computed by `dare` rather than supplied as `lower.cost.P`.
The supplied terminal polytope is not automatically certified invariant by
`dare-given-polytope`; the nominal example does not assert closed-loop stability.
For a prescribed nonzero equilibrium, see
[ShiftedEquilibriumExample.m](../examples/ShiftedEquilibriumExample.m).

## 2. Plan, track and apply physical feedback

All physical states `x` are `n x 1`. Horizon inputs `U` are stacked as `[u_0; ...; u_(N-1)]`, of size `N*m x 1`. Predicted states `X` have size `N*n x 1`.

| Operation | Available for | Return value and use |
| --- | --- | --- |
| `plan = law.upper(x)` | All | Upper optimization plan. Check `plan.accepted`; nominal results include `U`, `Theta`, `X`, `f`, `info`. |
| `plan = law.upper(x,theta0)` | `P1` | Local SQP solve initialized at `theta0`. |
| `track = law.lower(x)` | All | Original constrained lower MPC with the default steady reference. |
| `track = law.lower(x,Theta)` | All | Original constrained lower MPC for a supplied stacked reference. |
| `step = law.cascade(x)` | All | Physical applied-input result; **use `step.u` for the plant**. |
| `law.close()` | All | Close prepared numerical resources. |

Example:

```matlab
problem = ToyConfig();
law = BilevelMPC(problem, 'P2');
x = [-1; 0];
plan = law.upper(x);
if plan.accepted
    tracking = law.lower(x, plan.Theta);
    if tracking.accepted
        uFromPlan = tracking.u;  % first input from the original lower tracking QP
    end
end
step = law.cascade(x);           % independently repeats upper and lower solves
if step.accepted
    xnext = problem.model.A*x + problem.model.B*step.u;
end
law.close();
```

**Plan versus execution.** `upper` proposes a horizon and a tracking reference; `lower(x,plan.Theta)` explicitly solves the constrained lower MPC for that chosen reference. For `P2`/`P2M`, `cascade(x)` performs upper planning and lower tracking, including physical acceptance checks, in one call. The two commands do **not** share a cached plan: `cascade` solves again, so use its returned input for online feedback. `PH` reuses its already-constrained lower solution; `PC` directly applies the centralized plan without tracking; stabilized methods have their own certified physical-feedback routes. `Theta` is the selected stacked reference; the optional `ThetaSt` is an inverse-stationarity diagnostic and must not replace `Theta` when tracking. For `PC`, `Theta=[]`.

### Rejection and applied-result fields

A rejected result has `accepted=false` and does **not** publish an applied control (`u=[]`, `U=[]`, `Theta=[]`). Do not use `u` until checking `accepted`.

`law.cascade(x)` publishes the same 15 top-level fields across nominal and stabilized controllers:

| Field | Description |
| --- | --- |
| `accepted`, `status` | Acceptance flag and completion/rejection status |
| `u`, `U`, `Theta` | Physical first input, realized stacked inputs, selected stacked reference |
| `trackingMode`, `referenceBypass` | Applied feedback policy and whether lower tracking was bypassed |
| `p2Certified` | Whether the method produced the corresponding P2 certificate |
| `cascadeError` | Physical tracking/cascade consistency diagnostic |
| `timing_ms` | Measured feedback time in milliseconds (preparation excluded) |
| `stageCost` | Physical economic stage-cost report |
| `currentLowerValue` | Prepared lower-value report where provided (may be `NaN` for nominal methods) |
| `maxLowerViolation`, `maxUpperViolation` | Constraint-violation diagnostics |
| `evidence` | Underlying plan and method-specific numerical evidence |

Stabilized evidence may distinguish planned `Uplan` and actually realized `Uact`. See [RESULT_FIELD_BOUNDARIES.md](RESULT_FIELD_BOUNDARIES.md) for the precise publication semantics.

## 3. Reference blocking and gap certificates

Reference blocking reduces the dimension of the stacked **reference** `Theta=M*Xi`. In the Toy example below, `M` is a `10 x 3` prefix-tail basis; use the helper `BmpcReferenceBlocking` for other horizons or blocking designs. Blocking does not directly parameterize or bypass the original constrained lower tracking input.

```matlab
problem = ToyConfig();
full = BilevelMPC(problem, 'P2');
% Toy has N=10, m=1. The first two references are free; the last eight share one.
M = [eye(2), zeros(2, 1); zeros(8, 2), ones(8, 1)];
blockedLaw = BilevelMPC(problem, 'P2', 'M', M);  % method is P2M
candidate = blockedLaw.upper([-1; 0]);
if candidate.accepted
    [bound, detail] = full.Delta([-1; 0], candidate);
    [nearBound, nearDetail] = full.Delta_ep([-1; 0], 0.01, candidate);
end
blockedLaw.close();
full.close();
```

`BmpcReferenceBlocking(core,kind,spec)` supports:

| `kind` | `spec` | Meaning |
| --- | --- | --- |
| `'prefix_tail'` | `struct('Rank',r)` | First `r-1` stages independent, remaining stages share one reference |
| `'uniform'` | `struct('Blocks',k)` | Equal-length groups (`k` divides `N`) |
| `'selected_normals'` | `struct('Rows',rows)` | Spans selected lower-constraint normal directions plus the steady reference |
| `'explicit'` | `struct('M',M)` | Validate/use a supplied reference basis |

For `P2` and `P2M` only:

- `law.Delta(x[,candidate])` returns a bound on the full-P2 nominal objective gap.
- `law.Delta_ep(x,epsilon[,candidate])` is the near-active variant, with `epsilon >= 0`.
- `candidate` may be an accepted nominal upper plan or a feasible **physical stacked input** vector `U`.
- Both methods support optional `[bound,details]` outputs, including active-index/dual information.
- `P2.blocked(x,M)` solves a one-off blocked plan without constructing a new public controller.
- `P2.reducedQP()` / `P2.reducedQP(M)` export the prepared full/blocked nominal QP. `P2M.reducedQP()` exports its fixed blocked QP.
- `P2.inputSubspaceQP(T)` exports a physical-input-subspace QP for offline analysis.

`Delta` and `Delta_ep` are **nominal** comparison certificates, not bounds for the stabilized P2h/P2hf objectives.

### Offline parametric QP sweeps

```matlab
p2 = BilevelMPC(ToyConfig(), 'P2');
solve = BilevelMPCOfflineQP(p2.reducedQP());
q = solve([-1; 0]);
if q.accepted
    U = q.U;
end
p2.close();
```

`BilevelMPCOfflineQP(qp[,options])` prepares the constant QP matrices once and evaluates only the state-dependent terms during later solves. Its output is a **nominal optimization candidate**, not a physical cascade or stability certificate.

## 4. Stabilization and successor value

The exact (`P2h`, `P2hM`) and feasible (`P2hf`, `P2hfM`) methods require `Alpha` in `(0,1)`; `Gamma` may be a positive user level or `'auto'` where a local LQR proof is available.

```matlab
law = BilevelMPC(ToyConfig(), 'P2h', 'Alpha', 0.80, 'Gamma', 'auto');
settings = law.decreaseSettings();
proof = law.localLqrCertificate();
successor = law.successorValueCertificate();
value = law.lowerValue([0; 0]);
law.close();
```

`Gamma='auto'` uses a certified reusable local level when supported; it is **not** an assertion that any supplied state is feasible. For blocked `Gamma='auto'`, `im(M)` must contain constant steady-reference directions. `localLqrCertificate()` is the independent local-LQR proof (or `[]`), whereas `successorValueCertificate()` / `localCertificate()` describe the successor-value domain; these certificates serve different purposes.

`P2hf`/`P2hfM` require an explicit offline lower-value map (`preparation.Offline.BuildValueMap=true`). The native witness/first-hit kernels are prepared during stabilized controller construction. See [BUILD_MEX.md](BUILD_MEX.md).

### Advanced numerical and preparation options

These options are accepted by the public constructor but are normally unnecessary for the quick-start examples:

| Group | Supported fields | Notes |
| --- | --- | --- |
| `solverOptions` | `ConstraintTolerance`, `OptimalityTolerance`, `StepTolerance`, `MaxIterations`, `Verbose` | Only supplied fields override the chosen nominal/stabilized profile. |
| `qcqpOptions` | `ConstraintTolerance`, `OptimalityTolerance`, `StepTolerance`, `MaxIterations`, `MaxFunctionEvaluations`, `Display`, `KKTTolerance` | Only exact h/hM; `Display` is `none`, `off`, `final`, or `iter`. |
| `preparation` | `InitialState`, `Duration`, `Advanced`, `Offline`, `VerifyTerminal` | Accepted only for stabilized methods where the terminal policy permits preparation overrides. |
| `preparation.Advanced` | `TryUnconstrainedAnchor`, `EllipsoidMaxIterations` | HF geometry/anchor solver controls. |
| `preparation.Offline` | `BuildValueMap`, `MaxSeedQPs` | Explicit value-map preparation options; value-map requirement applies to hf/hfM. |

Example of a partially overridden preparation request:

```matlab
request = struct('Alpha', 0.95, 'Gamma', 0.01, ...
    'preparation', struct('Duration', 5, ...
        'Offline', struct('BuildValueMap', true, 'MaxSeedQPs', 24)));
% The physical problem and terminal policy must support this request.
```

Preparation options are not substitutes for `Alpha`/`Gamma` and cannot switch between the exact h and feasible hf numerical formulations. `preparation.VerifyTerminal` requests an independent terminal-set verification where supported.

## 5. Introspection, P1 and simulation

### Introspection accessors

| Call | Meaning |
| --- | --- |
| `law.method` | Canonical method name (for example `P2M`) |
| `law.referenceBasis()` | Selected reference basis for inverse-based methods; `[]` for `PH`/`P1`/`PC` |
| `law.decreaseSettings()` | Selected/reported `Alpha`, `Gamma`, source, and enforcement status |
| `law.evaluationSettings()` | Reporting/diagnostic thresholds; no QP solve |
| `law.localLqrCertificate()` | Local LQR certificate, if available |
| `law.simulation` | Simulation metadata including equilibrium and lower-value evaluator |
| `law.diagnostics()` or `law.diagnostics('theory')` | Full theoretical/conditioning report |
| `law.diagnostics('core')` | Physical condensed model and QP coefficients |
| `law.diagnostics('assumptions')` | Assumption diagnostics |
| `law.diagnostics('steady')` | Steady-state diagnostics |
| `law.diagnostics('conditioning')` | Conditioning diagnostics |
| `law.info(plan)` | P1 SQP diagnostics (P1 only); also `law.info(x[,theta0])` |
| `law.lowerValue(x)` | Prepared lower-value evaluation on stabilized methods |
| `law.successorValueCertificate()` | Successor-value domain on stabilized methods |
| `law.localCertificate()` | Alias for the successor-value certificate on stabilized methods |

P1's positive local SQP exit flag does **not** establish global bilevel optimality.

### `CascadeSimulator`

```matlab
problem = ToyConfig();
law = BilevelMPC(problem, 'PH');
sim = CascadeSimulator(problem, law);
point = sim.step([-1; 0]);
[traj, diag] = sim.rollout([-1; 0], 20, ...
    struct('KeepRaw', false, 'RecordLowerValues', false));
law.close();
```

`sim.step(x)` propagates one physical step using `law.cascade(x)`. `sim.rollout(x0,steps[,options])` returns physical histories `traj.X` (`n x (stepsCompleted+1)`), `traj.U` (`m x stepsCompleted`), `traj.T`, stop/completion status, and optional diagnostics as the **second** output. The trajectory arrays are **not** the stacked horizon `upper(x).X` or `upper(x).U`.

The optional rollout struct accepts only `KeepRaw`, `RecordLowerValues`, and `StopTolerance`. A scalar struct of named controllers (e.g., `struct('PH',ph,'P2',p2)`) produces a matching struct of simulators; callers retain ownership of each law and close them explicitly.

## 6. Supplementary functions

The following functions are included for paper reproduction, experiment scripting, or specialized analysis; the controller API above is the recommended integration surface.

| Function | Purpose |
| --- | --- |
| `ToyConfig()`, `QuadrotorConfig()` | Ready-to-use problem structs |
| `BilevelMPCEnvironment()` | Read-only toolbox/path/MEX presence report; `Ready` does not imply MEX is compiled |
| `BilevelMPCReproduce('diagnose')` | Environment report |
| `BilevelMPCReproduce('paper')` | Toy and Quadrotor studies, figures, CSV/MAT outputs |
| `BilevelMPCReproduce('paper-fresh-m')` | Recompute and save Quadrotor reference-blocking design |
| `BilevelMPCReportAssumptions(name,law)` | Print and return a compact assumption report |
| `BilevelMPCMBGreedyDelta(P2,samples,options)` | Offline greedy selection of selected-normal blocking directions |
| `BilevelMPCMBVerifyRows(rows,core,maxRank)` | Check candidate row indices and independent rank |
| `BilevelMPCMBResolveDesign(P2,problem,mb,x0,samples,outputDir,verbose)` | Experiment-specific MAT signature checking or fresh design |
| `BilevelMPCTrials(problem,sims,settings)` | Paper-study trial schedule and timing aggregation |
| `BilevelMPCIsNumericalRejection(err)` | Classify known numerical solver rejections |
| `BmpcDesignTerminal(model,lower[,options])` | Compute terminal DARE data and optional invariant-polytope validation |
| `BmpcPrepareSteadyState(problem)` | Prepare equilibrium basis and steady target |
| `BmpcEconomicStageCost(cost,x,u,xnext,xs,us)` | Physical economic stage cost relative to a steady pair |
| `BmpcStationaritySolverProfiles()` | Read default solver profiles |
| `build_bmpc_hf_mex([force])`, `build_rowmajor_ellipsoid_mex()` | Native MEX build tools |

For reproducible experiments and supplied data, see [REPRODUCIBILITY.md](REPRODUCIBILITY.md). For C-MEX prerequisites, see [BUILD_MEX.md](BUILD_MEX.md). The `internal/` implementation functions are not a stable user-facing interface.
