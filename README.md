# LASTFit Part I

```text
 _        _    ____ _____ _____ _ _
| |      / \  / ___|_   _|  ___(_) |_
| |     / _ \ \___ \ | | | |_  | | __|
| |___ / ___ \ ___) || | |  _| | | |_
|_____/_/   \_\____/ |_| |_|   |_|\__|

LAST Group, Tsinghua University
Developed by Zhichao Zhu & Youcheng Xi
```

An MPI-parallel, three-dimensional shock-fitting solver for perfect-gas
hypersonic base flows and receptivity.

LASTFit combines nonlinear Navier-Stokes calculations and
automatic-differentiation-generated linearized Navier-Stokes (AD-LNS)
evolution in a shared moving-shock framework with high-order finite differences.

## Build and Run

Build with Intel MPI, Intel Fortran and MKL using `make` at the repository root.
Run `LastFit1-avx2` from a case directory containing Config.cfg, INIT, JACO,
CheckFiles and RESU_STEADY. Match the number of MPI ranks to npx0 * npz0.

The steady solver selector Select_Kind_Solver accepts three values.

| Value | Method |
| --- | --- |
| 1 | RK4 |
| 2 | DPLUR |
| 3 | GMRES without preconditioning |

Omit Select_Kind_Precon_Solver or set it to 0. Nonzero values are rejected.
DPLUR on a polar grid requires even Nz for the opposite azimuth mapping.
Rebuild in a fresh build directory when switching versions.

Discrete GCL correction is always active. The steady cylinder cases use
analytic initialization or a restart from the corresponding MPI layout.

See [CV50 convergence tests](CV50.md) for RK4, DPLUR and GMRES inputs,
the Intel AVX2 build, Slurm submission and convergence criteria.

## Examples

| Case | Analysis | MPI ranks |
|---|---|---:|
| [Circular cylinder](example/circular_cylinder/) | Steady base flow | 8 |
| [Parabolic leading edge](example/parabolic_nonlinear/) | Nonlinear acoustic response | 1 |
| [Parabolic leading edge, LNS](example/parabolic_lns/) | AD-LNS response | 1 |
| [Blunt cone at incidence](example/blunt_cone_aoa1/) | Three-dimensional base flow | 8 |
| [HIFiRE-5-type elliptic cone](example/hifire5_acoustic/) | Steady / nonlinear acoustic response | 1 / 4 |

Each case contains a configuration, reference grid, and restart or base-flow
inputs. See the [case index](example/README.md) for data scope.
Representative solver output is supplied in `output/` for field inspection.
Postprocessed spectra, harmonic maps and plotting datasets are not distributed.

The case instructions and verification records describe the earlier release.
To reproduce those runs with the matching source and build instructions, use
`git worktree add --detach ../LASTFit-examples 76919fe` and work in that directory.
Check input compatibility before using these data with the current solver.

## Documentation

- [Build and execution](docs/usage.md)
- [Verification status](docs/verification.md)
- [Citation metadata](CITATION.cff)

LASTFit is distributed under the
[BSD-3-Clause license](LICENSE). Record the exact commit when using the code.
Part I covers a calorically perfect gas. Five-species and eleven-species models
and multigrid extensions are planned for Part II, not included here.

Report reproducible problems through [GitHub Issues](https://github.com/zzc-thu/LASTFit-Part-I/issues).
