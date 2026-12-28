# Blunt cone at 1° incidence

This case covers the spherical nose of a Mach 6 cone with a 5° half-angle.
It ends at the junction with the straight cone, at s/r_n = 1.48353.

## Inspect the archived solution

- Open the [original field](output/Result_00000240.pvts) with its four VTS pieces.
- Open [Nose.pvts](grid/Nose.pvts) for the 30 × 101 × 40 physical grid.
  Removing the polar ghost row and periodic duplicate preserves the saved
  Float32 coordinates. The archived 31 × 101 × 41 field covers the
  spherical nose. The pressure comparison uses 61 interpolated stations
  over 0.05 ≤ s/r_n ≤ 1.45.

## Run a four-rank steady restart

The [configuration](Config.cfg) and [four flow/shock pairs](restart/) are
reconstructions. Use the archived field above to reproduce the paper's plot.
The historical input, double-precision state and iteration history are unavailable.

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
  ulimit -s unlimited
  export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
  mpirun -np 4 ./LastFit
)
```

The steady solver reads `RESU_STEADY/SF_Results00000` through
`SF_Results00003`, each with both extensions. Keep the 2 × 2 partition.
The test advances 20 DPLUR iterations at CFL 0.3. It should print
`Reading flow` and `Reading ShockH and ShockV` before the residuals.
`STEP_LIMIT` in `convergence.txt` means the test reached the specified
iteration limit. Check convergence independently for any further computation.

## How the files were reconstructed

The supplied settings use the nominal nose-radius Reynolds number 10000,
free-stream temperature 79 K, wall temperature 294 K, specific-heat ratio 1.4
and Prandtl number 0.72. The wall ratio 3.72152 matches the rounded wall
temperature in the VTS. The mesh settings reproduce the spherical segment.
The solver, CFL and output intervals were selected for this restart test.

[reconstruct.py](reconstruct.py) checks the four source hashes and recovers
conserved variables from density, Cartesian velocity and pressure. It fits a
shock height along each of 1200 rays using all 101 rounded coordinates.
The pressure and velocity jumps at the shock give an estimate of its speed
along each ray. The writer rebuilds the halo layers and creates little-endian
Float64 Fortran sequential records with four-byte record markers. The solver
recomputes temperatures and mesh geometry when reading the physical state.

To regenerate a separate copy, run `python reconstruct.py --audit` in this
directory with Python 3 and NumPy. The script writes to `restart_rebuilt/`
and refuses to overwrite existing records. Floating-point libraries can
change the last bits of regenerated values. The provided checksums cover
the distributed files.

## Verification

We tested the reconstructed restart files with the solver available at the
time of reconstruction, before version 0.1.1. The tests used four Intel MPI
ranks on Windows, Intel Fortran Classic and a 256 MiB executable stack reserve. At zero steps the exported Float32
density, velocity and pressure matched the archive at all 121200 physical
points. The largest nondimensional temperature difference was 9.54e-7.
A 20-step run followed by a two-step restart agreed with a continuous
22-step run to 2.23e-16 in the physical conserved variables. The maximum
relative change in wall pressure from the archive after 20 steps was
4.47e-4 or less. These checks establish short-run restart continuity.
They do not establish convergence or long-time stability.
