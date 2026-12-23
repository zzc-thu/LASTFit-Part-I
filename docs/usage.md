# Building and running LASTFit Part I

Use GNU Make on Linux with Intel MPI, Intel Fortran and MKL.
The Makefile selects mpiifx when ifx and mpiifx are available and otherwise uses mpiifort.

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

## Quiet steady cylinder runs

For a steady round cylinder with a homogeneous span and `Nx_head=Nx`, set
`Steady_Run_Mode` in `&InitialSettings`. The default 0 keeps normal output.
Use a fresh directory for each measurement. Modes 1 and 2 suppress field
files, checkpoints, the step clock and diagnostic histories. They still
report startup information and fatal solver errors on the console.

* Mode 1 requires `TotalTimeSteps=20` and always runs 20 successful updates.
  It skips the outer stopping test. Barriers delimit steps 0, 10 and 20
  after initialization. The single line in `timing.txt` contains 20 and the
  maximum rank elapsed seconds for 0-20 and 10-20, respectively.
* Mode 2 keeps both steady stopping tests. The single line in
  `convergence.txt` contains `CONVERGED` or `STEP_LIMIT`, completed steps
  and maximum rank seconds. The step limit is a safety cap.
* Both modes check the final physical state outside the timed section.
  GMRES always keeps its internal true-residual acceptance test.

With `IF_Continue_Calculate=1`, optional `Cylinder_Plane=.true.` selects
a span-independent `plane.bin` instead of rank restart files. Use the same
geometry and stretching as the input plane. This little-endian stream
contains two 32-bit integers (Nx, Ny), then binary64 arrays in Fortran
order for the five conserved components (5,Nx,Ny), shock height (Nx)
and shock velocity (Nx). Each rank selects its global streamwise range
and expands the plane across its local span before the clock starts.
The default is `.false.`.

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

Variable-step unsteady RK4 stores accumulated solver time in version 3
of the metadata. A positive-step checkpoint without this time cannot be
resumed in variable-step mode. Fixed-step and phase-locked runs retain
their original metadata versions. Unsteady forcing accepts `Pert_Type=1..4`
and uses the stage time and stage shock state.

Keep the mesh and rank decomposition consistent with the checkpoint.
For archived example commands, use the historical src build and guide at commit 76919fe as described in the [README](../README.md).
