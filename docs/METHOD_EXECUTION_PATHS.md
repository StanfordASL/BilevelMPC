# Controller execution paths

| Method | Main numerical path | Applied input |
|---|---|---|
| PH | Fixed steady reference and original lower QP | Reused lower tracking solution |
| P1 | SQP for bilevel reference | Original constrained lower MPC |
| P2 / P2M | Reduced reference-coordinate QP | Original constrained lower MPC |
| PC | Centralized physical-input QP | Direct input (the only nominal bypass) |
| P2h / P2hM | Convex QCQP stability correction | Stabilized physical restoration |
| P2hf / P2hfM | Prepared explicit lower value, anchors, native HF kernels | Stabilized physical restoration |

`law.upper(x)` solves an upper plan; `law.cascade(x)` computes the actual applied first input independently. `law.diagnostics('core')` exposes the reduced-QP model and `law.diagnostics('theory')` exposes theoretical checks. `BmpcReferenceBlocking(core,kind,spec)` constructs blocked reference bases.
