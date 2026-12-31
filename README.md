# LASTFit Part I

Version 0.1.1

**A three-dimensional shock-fitting solver for perfect-gas hypersonic flows**

Developed by Zhichao Zhu and Youcheng Xi · LAST Group, Tsinghua University

LASTFit computes steady hypersonic base flows and their response to acoustic disturbances. It tracks the bow shock as a moving boundary of the computational domain. The linearized and nonlinear solvers can then use the same fitted base flow to study how incident waves generate disturbances behind the shock.

[Features](#features) · [Build and run](#build-and-run) · [Examples](#examples) · [Post-processing](#post-processing) · [Reference](#reference) · [License](#license)

## Features

- **Shock fitting.** The [shock-fitting routines](src/Module_SFitting.f90) advance the shock surface and couple its motion to the flow. The moving-grid residual includes the grid-volume correction required by the geometric conservation law (GCL).
- **Steady flow.** Choose explicit RK4, implicit DPLUR, or unpreconditioned GMRES to converge a base flow.
- **Receptivity.** The [linearized Navier–Stokes solver](src/Module_LNS.f90) (LNS) uses [automatically differentiated flux routines](src/Complete_Flux_un_d.f90). Compare its response with nonlinear unsteady shock fitting (UnSF) at several forcing amplitudes.
- **Parallel computation.** [MPI domain decomposition](src/Module_Parallel.f90) distributes the structured grid across two coordinate directions. Each rank owns one block.
- **Flow visualization.** The [ParaView writer](src/Module_OutputParaView.f90) exports structured grids and solution fields. The example output directories contain only ParaView structured-grid files (`.pvts` and `.vts`).

## Build and run

### Compile on Linux

~~~bash
git clone -c core.autocrlf=false https://github.com/zzc-thu/LASTFit-Part-I.git
cd LASTFit-Part-I
~~~

#### GNU Fortran and MPI

From the repository root, use GNU Make, an MPI Fortran wrapper configured
for gfortran, and the LP64 LAPACK and BLAS development libraries.

~~~bash
make -j2
~~~

The executable is `./LastFit`. Use `make clean` before changing compilers or
build flags. The GNU build uses preprocessing, Cray pointers and long
free-form source lines. For production cases, set an adequate stack limit
(for example, `ulimit -s unlimited` where allowed). The archived binary
input uses little-endian data and four-byte record markers for sequential
unformatted files.

**GNU/Linux verification.** A clean build on x86-64 Ubuntu 26.04 LTS
with GNU Fortran 15.2.0, Open MPI 5.0.10 and LP64 LAPACK/BLAS compiled
all 35 Fortran sources at `-O2` and linked `LastFit`. On two MPI ranks we
checked GMRES and used the solver's `Read_Para` routine to read all ten
unmodified example configurations, including the 30 × 101 × 40 blunt
cone. Use the rank counts in the [examples table](#examples) for
the full calculations. On a reduced grid with four ranks, uninterrupted
and restarted phase-locked runs produced byte-identical flow and shock
checkpoints.

See the [E2 run guide](example/hifire5/README.md#rerun-e2-unsf) to start
the 192-rank calculation from the supplied steady flow and fitted shock.

#### Intel Fortran and MPI

The commands below use Bash, Intel Fortran Classic (`ifort`), Intel MPI (`mpiifort` and `mpirun`), and oneMKL. Load the Intel toolchain on your system first. The build targets AVX2 processors and links the sequential MKL libraries.

Run the following command from the repository root. The source files are listed in Fortran module dependency order.

~~~bash
(
  set -e
  mkdir -p build
  cd build
  mpiifort -fc=ifort -O3 -diag-disable=10448 -march=core-avx2 -mtune=core-avx2 -align array64byte -ip -qopt-report=5 \
    -fp-model precise -fpp -heap-arrays -convert little_endian \
    ../src/Module_Constant.f90 ../src/Module_Griddistributions.f90 \
    ../src/Calculate_UshkDeri_CV1.f90 ../src/Calculate_UshkDeri_CV2.f90 \
    ../src/Calculate_UshkDeri_CV3.f90 ../src/Calculate_UshkDeri_CV4.f90 \
    ../src/Calculate_UshkDeri_CV5.f90 ../src/Module_Dir.f90 ../src/Update_Variables.f90 \
    ../src/Calculate_AcDeri.f90 ../src/Module_CFD.f90 ../src/Module_Parallel.f90 \
    ../src/util.f90 ../src/Calculate_Flux.f90 ../src/Calculate_TimeSteps.f90 \
    ../src/Complete_Flux_un_d.f90 ../src/Module_FD_1st.f90 ../src/Module_Krylov.f90 \
    ../src/Module_Monitor.f90 ../src/Module_OutputParaView.f90 ../src/Module_RK4.f90 \
    ../src/Module_SFitting.f90 ../src/Module_FD_5th.f90 ../src/Read_Para.f90 \
    ../src/OutputResults.f90 ../src/Calculate_Pert.f90 ../src/Initial_Fields.f90 \
    ../src/Singular_Initial_Fields.f90 ../src/Calculate_Jaco.f90 \
    ../src/Complete_Flux_un.f90 ../src/Initial_Grid.f90 ../src/Module_DPLUR.f90 \
    ../src/Singular_Initial_Grid.f90 ../src/Module_LNS.f90 ../src/main.f90 \
    -qmkl=sequential -o ../LastFit
)
~~~

### Run 50 steps from the cylinder checkpoint

The [Mach 5.73 cylinder](example/circular_cylinder/README.md) provides a complete eight-rank restart at step 275000. The following example copies the flow and shock files into a new run directory and runs the supplied configuration for up to 50 additional steps. It leaves the archived inputs unchanged.

~~~bash
(
  set -e
  case_dir="$PWD/example/circular_cylinder"
  (cd "$case_dir" && sha256sum -c SHA256SUMS)
  run_dir=$(mktemp -d "$PWD/cylinder.XXXXXXXX")
  echo "Run directory: $run_dir"
  mkdir -p "$run_dir"/{INIT,CheckFiles,JACO,RESU,RESU_STEADY,LNSResults,Pert}
  cp ./LastFit "$run_dir/"
  cp "$case_dir/Config.cfg" "$run_dir/"
  cp "$case_dir"/restart/*.{flowsfg,shksfg} "$run_dir/RESU_STEADY/"
  cd "$run_dir"
  ulimit -s unlimited
  export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
  mpirun -np 8 ./LastFit
)
~~~

The screen interval is 50 steps. Check the density, energy, shock-position, and shock-velocity residuals in the terminal. The data-write interval is 5000 steps, so use the [archived cylinder field](example/circular_cylinder/output/Result_275000.pvts) to inspect the flow immediately.

### Configure a run

The executable reads `Config.cfg` from its working directory. Start with the [cylinder configuration](example/circular_cylinder/Config.cfg) and see [Read_Para.f90](src/Read_Para.f90) for the input definitions.

| Setting | Meaning |
| --- | --- |
| `AoS_Deg` | Sweep angle in degrees. The default is zero. |
| `npx0`, `npz0` | Number of blocks in each partitioned direction. Launch `npx0 × npz0` MPI ranks. |
| `IF_Continue_Calculate` | For the steady cylinder, `0` starts from the analytic initialization and `1` reads the checkpoint from `RESU_STEADY/` (with `RESU/` as fallback). |
| `TotalTimeSteps` | Number of iterations to execute in the steady run. |
| `StepsOutputScreen`, `StepsWriteData` | Intervals for residual reporting and field output, respectively. |

Select the steady time-marching method with `Select_Kind_Solver`.

| Value | Method | Implementation |
| --- | --- | --- |
| `1` | Explicit fourth-order Runge–Kutta (RK4) | [Module_RK4.f90](src/Module_RK4.f90) |
| `2` | Implicit DPLUR | [Module_DPLUR.f90](src/Module_DPLUR.f90) |
| `3` | Unpreconditioned GMRES | [Module_Krylov.f90](src/Module_Krylov.f90) |

For GMRES, omit `Select_Kind_Precon_Solver` or set it to `0`. For DPLUR on a polar grid, use an even number of azimuthal points so that each point has an opposite partner.

## Examples

Use the [examples table](#examples) to find the inputs and MPI layouts.
To view a field in ParaView, keep each `.pvts` file with all its `.vts`
pieces. To recover a harmonic response, run the corresponding configuration
and use the sampling window in the case guide. A single snapshot does not
contain a time history.

The [example catalogue](example/README.md) describes the input files, data formats, and provenance of each case. Grid sizes below count physical points.

| Case | Grid | MPI layout | What you can do |
| --- | --- | --- | --- |
| [Circular cylinder](example/circular_cylinder/README.md) | 101 × 61 × 20 | 8 × 1 | Restart the steady calculation and inspect the fitted bow shock at Mach 5.73. |
| [Parabolic leading edge](example/parabolic/README.md) | 181 × 97 × 8 | 16 × 1 | Run LNS and UnSF from the shared steady state and sample periods 12–14. |
| [Blunt cone at 1° incidence](example/blunt_cone_aoa1/README.md) | 30 × 101 × 40 | 2 × 2 | Inspect the Mach 6 nose field or resume GMRES from native flow and shock records at CFL 50. |
| [HIFiRE-5 elliptic cone](example/hifire5/README.md) | 160 × 151 × 160 | 12 × 16 | Run E2, E3 and E4 UnSF and E4 LNS from the shared steady state. |

### Restart files

A fitted checkpoint consists of a flow file (`.flowsfg`) and a shock file (`.shksfg`) for each rank. Keep the pairs from the same step and use the original block layout when restarting.

The [parabolic](example/parabolic/baseflow/restart/) and [HIFiRE-5](example/hifire5/baseflow/restart/) cases store their steady base flows in ZIP archives. Extract all rank pairs into `RESU_STEADY/` in the run directory. All six acoustic configurations start from these files with both continuation flags set to zero. Follow the [parabolic](example/parabolic/README.md) or [HIFiRE-5](example/hifire5/README.md) instructions in a fresh directory for each run.

With `Phase_Locked = .true.`, `Phase_Start_Period` sets the number of complete forcing periods to skip. For a positive value `a` and `Phase_Sample_Periods = b`, the solver samples 32 phases per period over `[a, a+b)`. It still reports cycle changes before the window. Check these diagnostics before comparing a new calculation with the paper. Omitting `Phase_Start_Period` or setting it to `-1` selects the original convergence-based start. Rebuild the executable before using these configurations.

## Post-processing

### Inspect a flow field in ParaView

Open a `.pvts` file in ParaView and select **Apply**. Keep its `.vts` pieces in their original relative locations. ParaView assembles the blocks automatically.

- **Cylinder** — open [Result_275000.pvts](example/circular_cylinder/output/Result_275000.pvts) to view the solution or [Grid_275000.pvts](example/circular_cylinder/grid/Grid_275000.pvts) to view the fitted grid.
- **Blunt cone** — open [Result_00400000.pvts](example/blunt_cone_aoa1/output/Result_00400000.pvts) for the steady field at iteration 400,000. The display repeats the first plane to close the periodic seam. [Nose.pvts](example/blunt_cone_aoa1/grid/Nose.pvts) contains the 30 × 101 × 40 physical grid.
- **Parabolic leading edge** — open the [LNS snapshot](example/parabolic/LNS/output/snapshot/LNSResults_Step_0001117500.pvts) or the [UnSF snapshot](example/parabolic/UnSF/output/snapshot/Pert_Result_Step_0001117500.pvts). Both show the final sample at t/T_f = 13.96875.
- **HIFiRE-5** — see the [four perturbation snapshots](example/hifire5/README.md#perturbation-snapshots) for their exact steps. Only E2 UnSF coincides with the last sample of the paper's HIFiRE-5 windows.

### HIFiRE-5 pressure spectra

The [HIFiRE-5 guide](example/hifire5/README.md) gives the run settings and
sampling windows used for the pressure spectra. The repository provides
the steady restart, configurations and one snapshot per run. To obtain pressure time series,
run the solver and extract wall pressure at fixed stations from each frame.

## Data integrity and scope

To verify the distributed files, run the following command from the repository root with GNU `sha256sum`. Use a checkout that preserves the original line endings.

~~~bash
for case_dir in example/*/; do
  (cd "$case_dir" && sha256sum -c SHA256SUMS) || exit 1
done
~~~

For a reproducible comparison, record the commit (`git rev-parse HEAD`), compiler flags, MPI layout, and configuration alongside your results.

## Contributing

Please use [GitHub Issues](https://github.com/zzc-thu/LASTFit-Part-I/issues) for bug reports and questions. For a numerical issue, include the case, commit, compiler and MPI versions, rank layout, and the first residual or diagnostic that differs from the expected result. A small input that reproduces the behavior helps isolate the cause.

## Reference

The companion manuscript describes the numerical method and the benchmark cases.

> Zhichao Zhu, Youcheng Xi, and Song Fu. *LASTFit Part I: A Three-Dimensional Shock-Fitting Solver for Perfect-Gas Hypersonic Base Flows and Receptivity.*

## License

LASTFit Part I is distributed under the BSD 3-Clause License.

<details>
<summary>Full license text</summary>

~~~text
BSD 3-Clause License

Copyright (c) 2026, The LASTFit Authors
All rights reserved.

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions are met:

1. Redistributions of source code must retain the above copyright notice,
   this list of conditions and the following disclaimer.

2. Redistributions in binary form must reproduce the above copyright notice,
   this list of conditions and the following disclaimer in the documentation
   and/or other materials provided with the distribution.

3. Neither the name of the copyright holder nor the names of its contributors
   may be used to endorse or promote products derived from this software
   without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE
FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY,
OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
~~~

</details>
