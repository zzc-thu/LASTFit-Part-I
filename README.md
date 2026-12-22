# LASTFit Part I

**Current solver** - Build the [maintained Part1 source](Part1/README.md) with `cd Part1 && make`. The steady methods are RK4 (1), DPLUR (2) and unpreconditioned GMRES (3).

The root build, examples and instructions below are retained for reproducing the earlier release.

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

Requires a Linux toolchain with GNU Make, MPI Fortran, and BLAS/LAPACK.

```bash
make -C src
```

The executable is `src/SFSolver`. The [usage guide](docs/usage.md) covers
compiler options, isolated run directories, and restart staging.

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

Follow the commands in each case README to copy the configuration and required
restart or base-flow inputs into a separate run directory and launch MPI.
Consult the verification scope before interpreting numerical results.

## Documentation

- [Build and execution](docs/usage.md)
- [Source modules](src/README.md)
- [Verification status](docs/verification.md)
- [Citation metadata](CITATION.cff)

LASTFit is distributed under the
[BSD-3-Clause license](LICENSE). Record the exact commit when using the code.
Part I covers a calorically perfect gas. Five-species and eleven-species models
and multigrid extensions are planned for Part II, not included here.

Report reproducible problems through [GitHub Issues](https://github.com/zzc-thu/LASTFit/issues).
