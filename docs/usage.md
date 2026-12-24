# Building and running LASTFit Part I

Use GNU Make on Linux with Intel MPI, Intel Fortran and MKL.
The Makefile uses mpiifort with Intel Fortran Classic.

On YCSC, use `make PROFILE=ycsc-avx2` to build `LastFit1-avx2` for the
Intel compute nodes from the AMD login host. Load Intel MPI and Intel Fortran
Classic first. This profile uses `mpiifort -fc=ifort` for `-ip` and level 5
optimization reports. Its objects and reports go into `build-avx2/`.
For single-node scaling on YCSC's 64-core Intel partition, reserve all
64 CPUs in the allocation. Leave the partition's default per-CPU memory
in place (3920 MiB per CPU on the tested partition). The job allocation
and the number of active MPI ranks in a step are separate.

```bash
#!/bin/bash
#SBATCH --partition=q_intel_share
#SBATCH --nodes=1
#SBATCH --ntasks=64
#SBATCH --cpus-per-task=1
#SBATCH --exclusive
set -e
ulimit -s unlimited
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
# Start in the case directory, with P and EXE exported at submission.
srun --exact -N1 -n "${P:?set the block count}" -c1 --cpu-bind=cores "${EXE:?set the absolute path to LastFit1-avx2}"
```

Use one step at a time, one rank per block, with a matching Config.cfg
in each case directory. Validate site-specific MPI launch settings before
timing. An exclusive allocation does not remove physical memory limits.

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

## Time stepping and diagnostics

For steady runs, use `IF_FixedDeltaTime=0` for the CFL schedule or `1` for a
positive finite `FixedDeltaTime` with any of the three methods. DPLUR still
updates its spectral radii and implicit diagonal at each step. Mode `2`
is restricted to steady RK4 with `ModelType=1` and caps the local column
step at twice the global step.

The steady stopping test checks the maximum absolute increment of all five
interior flow components and shock height and velocity against `Converge_Tol`.
A candidate must also have maximum absolute nondimensional RHS at most
`sqrt(spacing(1.0_rk))` on independent flow equations and shock variables.
The four screen diagnostics remain increment averages or RMS values.
GMRES uses two passes of classical Gram-Schmidt with batched inner products
and checks the true relative linear residual after each restart cycle.

For synchronized step timings, export `LASTFIT_SYNC_TIMING=1` before starting
MPI. This enables a barrier and timing-file flush every step. By default
intermediate times are local to rank zero, with a final synchronization.
Use a fresh directory for each repetition. Compare equal grids, step ranges,
output frequencies and solver settings with the same timing mode.

## Steady cylinder runs

Use `IF_Continue_Calculate = 0` for analytic initialization or 1 for
a restart with matching rank files. Discrete GCL correction is always active.
Use a fresh run directory for each test. The solver writes per-step timing
to `step_timing*.csv` and the final status, iteration and maximum elapsed
time across ranks to `convergence.txt`. The timed loop includes periodic
output and excludes any additional final checkpoint. See [CV50](../CV50.md).

## Running an isolated case

Set `run_dir` to a fresh directory. Prepare a compatible Config.cfg and the
required input files before starting MPI. Set `ranks` to the configured process count.

```bash
make
solver="$PWD/LastFit1-avx2"
mkdir -p "${run_dir:?}"/{INIT,CheckFiles,JACO,RESU,RESU_STEADY,LNSResults,Pert}
cd "$run_dir"
mpirun -np "${ranks:?}" "$solver"
```

## Restart inputs

- Steady continuation (`IF_Continue_Calculate=1`) reads RESU_STEADY and can fall back to RESU if the first flow file is missing.
- A new unsteady run reads the steady field from RESU_STEADY. Continuation requires RESU/restart_meta.dat and matching rank files.
- LNS uses the steady base flow in RESU_STEADY. LNS continuation requires LNSResults/restart_meta.dat and matching rank files.

Variable-step unsteady RK4 stores accumulated solver time in version 3
of the metadata. A positive-step checkpoint without this time cannot be
resumed in variable-step mode. Fixed-step and phase-locked runs retain
their original metadata versions. Unsteady forcing accepts `Pert_Type=1..4`
and uses the stage time and stage shock state.

Keep the mesh and rank decomposition consistent with the checkpoint.
For archived example commands, use the historical src build and guide at commit 76919fe as described in the [README](../README.md).
