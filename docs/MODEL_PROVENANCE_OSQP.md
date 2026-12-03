# Quadrotor model provenance

The 12-state, four-input discrete-time plant matrices in `QuadrotorConfig.m`
are adapted from the [OSQP Model Predictive Control example](https://osqp.org/docs/examples/mpc.html)
(`Ad`, `Bd`). The model uses a 0.1-second sampling interval. The matrices
are expressed in MATLAB using a structured representation for `A` and a
numeric array for `B`. The Bilevel MPC costs, constraints, horizon, terminal
certificate and reference-blocking design are separate research choices.

The distributed `data/quadrotor_mb_cache.mat` includes the selected-normal
blocking design and its problem/settings signature, which contains the plant
matrices. No OSQP solver, QDLDL/AMD module or complete OSQP example program
is bundled or required to run Bilevel MPC.

## Upstream attribution and license

OSQP is distributed under the Apache License, Version 2.0; see its
[LICENSE](https://github.com/osqp/osqp/blob/master/LICENSE) and
[NOTICE](https://github.com/osqp/osqp/blob/master/NOTICE).
The applicable upstream attribution is:

> OSQP  
> Copyright (c) 2019 Bartolomeo Stellato, Goran Banjac, Paul Goulart, Stephen Boyd  
> This product includes software developed at Stanford University and at the University of Oxford.

A copy of the [Apache 2.0 license](LICENSE-OSQP.txt) is provided for the
adapted OSQP example material. The repository's [MIT license](../LICENSE)
applies to the Bilevel MPC implementation and its original documentation;
it does not replace the applicable upstream license for reused material.
