# Building and running LASTFit Part I

Use GNU Make on Linux with Intel MPI, Intel Fortran and MKL.
The Makefile selects mpiifx when ifx and mpiifx are available and otherwise uses mpiifort.

Build with Intel MPI, Intel Fortran and MKL using `make` at the repository root.
Run `LastFit1` from a case directory containing Config.cfg, INIT, JACO,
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

## Running an isolated case

Set `run_dir` to a fresh directory. Prepare a compatible Config.cfg and the
required input files before starting MPI. Set `ranks` to the configured process count.

```bash
make
solver="$PWD/LastFit1"
mkdir -p "${run_dir:?}"/{INIT,CheckFiles,JACO,RESU,RESU_STEADY,LNSResults,Pert}
cd "$run_dir"
mpirun -np "${ranks:?}" "$solver"
```

## Restart inputs

- Steady continuation (`IF_Continue_Calculate=1`) reads RESU_STEADY and can fall back to RESU if the first flow file is missing.
- A new unsteady run reads the steady field from RESU_STEADY. Continuation requires RESU/restart_meta.dat and matching rank files.
- LNS uses the steady base flow in RESU_STEADY. LNS continuation requires LNSResults/restart_meta.dat and matching rank files.

Keep the mesh and rank decomposition consistent with the checkpoint.
For archived example commands, use the historical src build and guide at commit 76919fe as described in the [README](../README.md).
