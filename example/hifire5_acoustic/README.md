# HIFiRE-5-Type Elliptic Cone

[Case index](../README.md) | [Usage guide](../../README.md#build-and-run)

Non-axisymmetric three-dimensional steady flow and nonlinear fast-acoustic
response on an elliptic cone.

## Configurations

| Configuration | Analysis | Grid | MPI ranks | Scope |
|---|---|---:|---:|---|
| [Config.cfg](Config.cfg) | Nonlinear acoustic | 90 x 81 x 160 | 4 | Compact example |
| [Config_steady.cfg](Config_steady.cfg) | Steady nonlinear | 90 x 41 x 40 | 1 | Compact example |

The compact configurations use Mach 6, `Re_Ref=10.2e6`, and a 7-degree cone half-angle.
The compact acoustic example specifies `epsilon=5e-4` and `k_infty=15`.
The compact acoustic MPI decomposition is `2 x 2`, matching the supplied
four-rank checkpoint and reference grid.

## Included Data

- [Grids](grid/): separate compact steady and unsteady reference grids.
- [Restart](restart/): four-rank flow/shock checkpoint for the compact setup.
- [Output](output/README.md): representative compact steady field and runtime paths.
- [Checksums](SHA256SUMS): configuration and numerical-file integrity.

## Run

The primary configuration starts a new four-rank acoustic calculation.
The files in `restart/unsteady/` provide the matching
`90 x 81 x 160`, `2 x 2` base-flow input. Copy them
to `RESU_STEADY/` as shown below. Their availability does not establish convergence.
The distributed `Config_steady.cfg` uses a different grid and is not that
base flow. Run these Bash commands from the repository root.

```bash
set -e
test -x ./LastFit  # Build once using the repository README.
case_dir="$PWD/example/hifire5_acoustic"
run_dir="$PWD/run/hifire5_acoustic"
mkdir -p "$run_dir"/{INIT,CheckFiles,JACO,RESU,RESU_STEADY,LNSResults,Pert}
cp ./LastFit "$run_dir/"
cp "$case_dir/Config.cfg" "$run_dir/"
cp "$case_dir"/restart/unsteady/SF_Results*.flowsfg "$run_dir/RESU_STEADY/"
cp "$case_dir"/restart/unsteady/SF_Results*.shksfg "$run_dir/RESU_STEADY/"
(
  cd "$run_dir"
  mpirun -np 4 ./LastFit
)
```

For compact continuation, copy `restart/unsteady/*.flowsfg` and
`restart/unsteady/*.shksfg` into the staged `RESU/` directory, then set
`IF_Continue_Calculate=1` in the staged configuration. Keep `npx0=2` and
`npz0=2`. The supplied checkpoint has no time metadata and is
only a warm start, not a time-continuous acoustic restart. For time-continuous
continuation, copy per-rank `.time` files with the flow/shock files.

For the one-rank steady calculation, stage `Config_steady.cfg` as
`Config.cfg` in a separate run directory and launch one MPI rank:

```bash
set -e
test -x ./LastFit  # Build once using the repository README.
case_dir="$PWD/example/hifire5_acoustic"
run_dir="$PWD/run/hifire5_steady"
mkdir -p "$run_dir"/{INIT,CheckFiles,JACO,RESU,RESU_STEADY,LNSResults,Pert}
cp ./LastFit "$run_dir/"
cp "$case_dir/Config_steady.cfg" "$run_dir/Config.cfg"
(
  cd "$run_dir"
  mpirun -np 1 ./LastFit
)
```

## Data Scope

The compact reference grids, matching restart/base-flow inputs and a
representative compact steady field are distributed. Postprocessed spectra
and harmonic maps are excluded. The compact example does not reproduce the
production-grid spectra.

Iteration limits are research-run settings, not a short runtime guarantee.
See the [verification status](https://github.com/zzc-thu/LASTFit-Part-I/blob/a6e9fddfb1d1d50d472788e753c410bb1b2e419f/docs/verification.md).
