# Parabolic leading edge

[Case index](../README.md) · [Base flow](baseflow/) · [Checksums](SHA256SUMS)

## 181 × 97 × 8 grid, 16 × 1 MPI ranks

[LNS](LNS/Config.cfg) and [UnSF](UnSF/Config.cfg) start from the same
16 [steady flow and shock pairs](baseflow/restart/). Both continuation
flags are zero. Each run skips 11 complete forcing periods and samples
periods 12–14 over [11, 14) at 32 equally spaced phases per period.
The 96 samples run from step 880000 to 1117500 with a stride of 2500.
The step limit is 1120000. The first phase of period 15 is excluded.

## Run from the steady flow

Build `LastFit` and run the following in Bash from the repository root.
Set `variant=UnSF` for the nonlinear calculation. Use `variant=baseflow`
only to continue the steady solution in a separate directory.

~~~bash
(
  set -euo pipefail
  case_dir="$PWD/example/parabolic"
  variant=LNS
  (cd "$case_dir" && sha256sum -c --quiet SHA256SUMS)
  run_dir=$(mktemp -d "$PWD/$variant.XXXXXXXX")
  echo "Run directory: $run_dir"
  mkdir -p "$run_dir"/{INIT,CheckFiles,JACO,RESU,RESU_STEADY,LNSResults,Pert}
  cp "$case_dir/$variant/Config.cfg" "$run_dir/"
  for f in "$case_dir"/baseflow/restart/ranks_*.zip
  do
    unzip -q -n "$f" -d "$run_dir/RESU_STEADY"
  done
  cd "$run_dir"
  ulimit -s unlimited
  export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
  export LASTFIT_CHECKPOINT_ONLY=0
  mpirun -np 16 ../LastFit > solver.log 2>&1
)
~~~

Inspect `phase_sampling_from_*.csv` in the output directory for the
cycle changes and sample steps. Compare the two solutions at matching
phases and wall-normal positions.

## Perturbation snapshots

The [UnSF field](UnSF/output/snapshot/Pert_Result_Step_0001117500.pvts)
and [LNS field](LNS/output/snapshot/LNSResults_Step_0001117500.pvts)
both show the last sample at step 1117500 (13.96875 forcing periods).
Open each PVTS file with its 16 VTS pieces in the same directory.

The archived fields come from runs resumed before the sampling window.
The configurations here start from the steady flow. To recover the first
harmonic, use all 96 samples from each run. With j running from 0 to 95
in time order, sum q[j] exp(−2πi j/32) and multiply by 2/96. Take the
magnitude only after combining the complex coefficients.
