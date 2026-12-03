# Public plan, lower tracking and applied-input records

`upper(x)` publishes a planned stacked input `U` (`Nm x 1`), selected stacked reference `Theta`, predicted state stack `X` (`Nn x 1`) and objective `f`. Its optional `ThetaSt` is the inverse-stationarity reference, which need not match selected `Theta`. For PC, selected `Theta=[]`.

`lower(x,Theta)` publishes the constrained lower-level stacked input `U`, applied first input `u`, selected reference `Theta`, and solver evidence. `cascade(x)` publishes the physically realized stacked input `U` and first applied input `u`, with common fields: `accepted`, `status`, `u`, `U`, `Theta`, `trackingMode`, `referenceBypass`, `p2Certified`, `cascadeError`, `timing_ms`, `stageCost`, `currentLowerValue`, `maxLowerViolation`, `maxUpperViolation`, `evidence`.

Rejected plans have `accepted=false` and no published input or reference (`u=[]`, `U=[]`, `Theta=[]`). Only PC can bypass lower tracking among nominal methods. Stabilized `evidence` distinguishes planned `Uplan` from realized `Uact`. In the simulator, `trajectory.X` and `trajectory.U` are time-series matrices, **not** stacked horizon predictions.
