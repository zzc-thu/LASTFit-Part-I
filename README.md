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

Use Bash on Linux with Intel MPI, Intel Fortran Classic and MKL on an AVX2-capable CPU.
Run these commands from the repository root in a fresh checkout.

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

Follow the [case instructions](example/README.md) to stage the executable and
inputs in a separate run directory. Use the MPI rank count given by
`npx0 * npz0` and the same partition as the restart files.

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

## Examples

### Manuscript results

| Data | Grid | Contents |
|---|---|---|
| [HIFiRE-5](example/hifire5_production/) | 160 × 151 × 160 | Steady input, E-4 LNS and E-4, E-3, E-2 UnSF samples |
| [Parabolic leading edge](example/parabolic_production/) | 181 × 97 × 8 and 181 × 121 × 8 | Steady input, LNS fields and archived LNS/UnSF profiles |

### Compact examples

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
The production directories above provide selected numerical results separately.

## Data integrity and scope

The examples follow Section 6.2 of the manuscript. Check the distributed
files before staging them. Use a checkout with LF line endings.

~~~bash
for case_dir in example/*/; do
  (cd "$case_dir" && sha256sum -c SHA256SUMS) || exit 1
done
~~~

The compact examples were archived with [revision 5202d2b](https://github.com/zzc-thu/LASTFit-Part-I/tree/5202d2bfa5a214da8082cb5ccf392d744c6c8a8e).
The [verification report](https://github.com/zzc-thu/LASTFit-Part-I/blob/a6e9fddfb1d1d50d472788e753c410bb1b2e419f/docs/verification.md) describes the earlier tests.
File integrity alone does not establish convergence with the current solver.

Report reproducible problems through [GitHub Issues](https://github.com/zzc-thu/LASTFit-Part-I/issues).

## License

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
