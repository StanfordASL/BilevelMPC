# C-MEX kernels

The stabilized `P2h`/`P2hM` methods require the native witness-rollout kernel, and `P2hf`/`P2hfM` additionally require the first-hit kernel; ellipsoid-anchor preparation uses a third MEX module. There is no runtime MATLAB/MEX toggle and no silent fallback to a MATLAB reference implementation.

On a machine with a MATLAB-supported C compiler:

```matlab
setup_BilevelMPC();
mex -setup C;
build_bmpc_hf_mex(true);
build_rowmajor_ellipsoid_mex();
```

`mex_source/` contains platform-independent C sources. MATLAB builds any missing first-hit and witness kernels when constructing either exact P2h/P2hM or feasible P2hf/P2hfM, before feedback. The ellipsoid-anchor kernel is built on demand by its geometry preparation. `diagnose` only reports MEX presence; `Ready` checks toolboxes and active paths, not whether native kernels have already been compiled. Recompile binaries for each platform and MATLAB/ABI combination as needed.

If the first stabilized controller construction fails because a C compiler is
not configured, run `mex -setup C`, select an installed MATLAB-supported C
compiler, and retry. The package directory must be writable so the build can
place binaries in `internal/numerics/`. For an existing binary from another
platform or MATLAB installation, use `build_bmpc_hf_mex(true)` to rebuild the
first-hit and witness kernels; remove an incompatible ellipsoid MEX before
calling `build_rowmajor_ellipsoid_mex()` again. Do not copy compiled binaries
between incompatible platforms.

Controller-side QP fallbacks and acceptance checks are independent of the
backend selection.
