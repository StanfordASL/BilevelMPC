# Reproducing the paper experiments

In MATLAB, from the package root:

```matlab
setup_BilevelMPC();
BilevelMPCReproduce('diagnose');
BilevelMPCReproduce('paper');
```

`paper` displays the Toy and Quadrotor figures and executes both experiments, reporting Toy P1 multistart behavior, move-blocking certificates, local stabilization, Quadrotor rank 4–20 comparisons, four-controller closed-loop trajectories, and feedback timing. The paper's selected normals are loaded from `data/quadrotor_mb_cache.mat` after verifying the saved problem/settings signature; changing those settings intentionally invalidates the cache. `paper-fresh-m` computes a new greedy basis and saves it under `results/quadrotor/mb_design/` instead.

Outputs are written under `results/` and are not prepackaged. Key output files are:

| Study | Output under `results/` |
| --- | --- |
| Toy controller comparison | `toy/comparison_compact.pdf`, `toy/comparison_multistart.csv` |
| Toy reference blocking | `toy/move_blocking_summary.pdf`, `toy/move_blocking_summary.csv` |
| Toy stabilization | `toy/stability.pdf`, `toy/stability_summary.csv` |
| Quadrotor blocking performance and bound | `quadrotor/quadrotor_mb_certificate.csv`, `quadrotor/quadrotor_mb_mean_delta_comparison.pdf` |
| Quadrotor closed-loop comparison | `quadrotor/quadrotor_common_N20_4panel.pdf`, `quadrotor/quadrotor_common_performance.csv` |
| Quadrotor feedback timing | `quadrotor/quadrotor_common_timing_summary.csv` |

Timing is environmental (MATLAB release, operating system, compiler, workload); it is not expected to match the manuscript bit-for-bit.

For native kernels, see [BUILD_MEX.md](BUILD_MEX.md). For the public interfaces and physical input semantics, see [RESULT_FIELD_BOUNDARIES.md](RESULT_FIELD_BOUNDARIES.md).
