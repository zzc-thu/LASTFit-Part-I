# Mach 6 blunt cone at 1° incidence

The spherical nose has 30 streamwise, 101 wall-normal and 40 independent
azimuthal points. The unit nose radius sets the length scale. The Mach number
is 6, the Reynolds number is 10,000 and the isothermal wall is at 294 K for a
free-stream temperature of 79 K. The angle of attack is 1° and the sweep is zero.

## Steady solution

The eight files in [restart](restart/) are the native double-precision
flow and shock records from iteration 400,000 of run 2228519. The four ranks
use a 2 × 2 partition in the streamwise and azimuthal directions. The run used
unpreconditioned GMRES with a Krylov dimension of 10, at most two cycles and
a constant CFL of 50. The mean absolute updates reported at this checkpoint
were 4.94 × 10⁻¹³ for density and 1.04 × 10⁻¹³ for total-energy density.
The root-mean-square updates were 1.92 × 10⁻¹³ for shock position and
1.26 × 10⁻¹³ for shock velocity.

Open [the field](output/Result_00400000.pvts) in ParaView with all four VTS
pieces in the same directory. The coordinates and flow variables come from
the same checkpoint. The last plane repeats the first to close the periodic
seam. The [physical grid](grid/Nose.pvts) contains the 40 independent planes.
Both grids exclude ghost rows.

The arrays `Rho`, `U`, `V`, `W` and `T` use free-stream density, speed
and temperature as reference values. `P` is scaled by free-stream density
times speed squared. `P_over_Pinf` equals 50.4 times `P`. For the meridional
wall pressure, take the first wall-normal layer at zero-based azimuthal
indices 0 (leeward) and 20 (windward). The surface coordinate is
`s/r_n = atan2(abs(y), 1 - x)` on these two meridians. Interpolate each
pressure linearly to 61 evenly spaced points over 0.05 ≤ s/r_n ≤ 1.45
before subtracting the leeward pressure from the windward pressure.

## Run a four-rank steady restart

[Config.cfg](Config.cfg) retains the production settings and reads the
saved state. The `sed` command below shortens only the working copy to a
three-iteration restart check. Omit this line for a full continuation.

After [building LASTFit](../../README.md#build-and-run), run these commands
from the repository root in Bash. Each run uses a separate working directory
because the solver replaces restart records at output.

```bash
(
  set -eu
  case_dir="$PWD/example/blunt_cone_aoa1"
  (cd "$case_dir" && sha256sum -c SHA256SUMS)
  run_dir=$(mktemp -d "$PWD/cone1.XXXXXXXX")
  echo "Run directory: $run_dir"
  mkdir -p "$run_dir"/{INIT,CheckFiles,JACO,RESU,RESU_STEADY,LNSResults,Pert}
  cp ./LastFit "$case_dir/Config.cfg" "$run_dir/"
  cp "$case_dir"/restart/*.{flowsfg,shksfg} "$run_dir/RESU_STEADY/"
  cd "$run_dir"
  sed -i -E '/^ *TotalTimeSteps /s/10000000,/3,/; /^ *StepsOutputScreen /s/100,/1,/; /^ *StepsWriteData /s/10000,/3,/' Config.cfg
  ulimit -s unlimited
  export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
  mpirun -np 4 ./LastFit
)
```

The solver reads both `.flowsfg` and `.shksfg` records for ranks 00000
through 00003 from `RESU_STEADY`. Keep the original 2 × 2 partition.
