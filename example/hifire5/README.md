# HIFiRE-5 acoustic response

[Case index](../README.md) · [Base flow](baseflow/) · [Checksums](SHA256SUMS)

The production grid has 160 × 151 × 160 points and 12 × 16 MPI ranks.
The four calculations used byte-identical steady flow and shock files.
[baseflow/restart](baseflow/restart/) contains all 192 pairs, grouped by rank.
The base-flow configuration describes the steady setup. The steady input
actually used for the acoustic runs is the archived binary state.

| Configuration | Incident amplitude | Window (periods) | First and last sampled steps | Stride |
|---|---:|---:|---:|---:|
| [E4_LNS](E4_LNS/Config.cfg) | 0.0005 | [15, 18) | 436800–523250 | 910 |
| [E4_UnSF](E4_UnSF/Config.cfg) | 0.0005 | [15, 18) | 218400–261625 | 455 |
| [E3_UnSF](E3_UnSF/Config.cfg) | 0.005 | [12, 15) | 174720–217945 | 455 |
| [E2_UnSF](E2_UnSF/Config.cfg) | 0.05 | [7, 10) | 203840–290290 | 910 |

The table describes the sampling windows used in the paper. Each window
excludes the right endpoint. The repository includes one instantaneous
field per case. It omits the time series and transient checkpoints.
All four configurations start at time zero from the supplied steady
flow and fitted shock. Both transient continuation flags are zero.

Both E4 production runs advanced for 18 forcing periods from the onset
of forcing. For each run, the comparison uses 96 samples at matching
physical times, from `t/T0 = 15` through `17 + 31/32 = 17.96875` in steps
of `1/32`. The fixed-window monitor can stop after the last sample,
one sampling interval before the 18-period step limit. This gives the
complete three-period record used in the paper.

## Perturbation snapshots

Open the PVTS file with all 192 VTS pieces in the same directory. Each
link points to the last complete three-dimensional field archived for
that case. All four fields show phase 31/32 of a forcing period.

| Case | PVTS by step | Time in periods | Relative to the last sample in the paper |
|---|---:|---:|---|
| E4 LNS | [261170](E4_LNS/output/snapshot/LNSResults_Step_0000261170.pvts) | 8.96875 | 9 periods earlier |
| E4 UnSF | [130585](E4_UnSF/output/snapshot/Pert_Result_Step_0000130585.pvts) | 8.96875 | 9 periods earlier |
| E3 UnSF | [145145](E3_UnSF/output/snapshot/Pert_Result_Step_0000145145.pvts) | 9.96875 | 5 periods earlier |
| E2 UnSF | [290290](E2_UnSF/output/snapshot/Pert_Result_Step_0000290290.pvts) | 9.96875 | Last sample |

The E4 fields share the same physical time. Use the sampling windows
above for quantitative comparisons with the paper. A single field
cannot reproduce a spectrum.

## Compute pressure amplitudes from a run

For each station, extract wall pressure at 32 equally spaced phases per
period over three complete periods. Check the actual sampling window in
`phase_progress.log`. Apply a periodic Blackman window to the 96 samples.
Use bins 3, 6 and 9 of the unnormalized discrete Fourier transform for
the first three harmonics, counting the mean as bin 0. Multiply the
magnitude of each coefficient by two and divide by the sum of the
window weights.

## Rerun E2 UnSF

Build `LastFit` first. Run the following Bash commands from the repository
root with 192 MPI ranks available. Allow at least 30 GB for steady files,
96 distributed VTK frames and checkpoints. Use a new run directory.

Change `variant` to `E3_UnSF`, `E4_UnSF` or `E4_LNS` to run the other cases.
Use `baseflow` only to continue the steady solution in a separate directory.

~~~bash
(
  set -euo pipefail
  case_dir="$PWD/example/hifire5"
  variant=E2_UnSF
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
  mpirun -np 192 ../LastFit > solver.log 2>&1
)
~~~

In E2 UnSF, `Phase_Reference_Outlet` enables the incoming acoustic
characteristic correction at subsonic outflow. It uses the steady outlet
as the reference at each RK4 stage. Other cases use the default value of false.

Check `phase_progress.log` for `PHASE_FIXED_START`, the cycle changes
(`PHASE_PERIODIC_CHECK`), 96 `PHASE_OBSERVATION` records and `PHASE_COMPLETE`.
The fixed schedule is independent of the periodicity check.

To resume an interruption, keep the steady input, transient checkpoints,
previous output frames and log together. Use the same decomposition,
time step, outlet treatment and window. Set `IF_Continue_Calculate = 1`
for UnSF or `IF_Continue_LNS = 1` for LNS in the working copy.

## E4 equal-time-step benchmark (Figure 19 and Table 15)

This test measures time to periodic response and the cost of saving one
cycle. The three-cycle production settings above serve the spectral
comparison. Use separate, fresh run directories for the timing test.

Run the Bash block above twice, once with `variant=E4_LNS` and once with
`variant=E4_UnSF`. In each run, insert `vi "$run_dir/Config.cfg"` immediately after the `cp` line. Replace
these six values in the **run-directory copy** before launching MPI.
Keep each key in its original namelist.

~~~fortran
  LNS_dt               = 4.998503309839927e-08,
  LNS_STEPS_MAX        = 524160,
  StepsWriteData       = 910,
  Phase_Start_Period   = -1,
  Phase_Sample_Periods = 1,
  Phase_Stable_Matches = 1,
~~~

Keep `AnalysisType` at 3 for LNS and 2 for UnSF, `Phase_Locked = .true.`
and both continuation flags at zero. Both solvers use `LNS_dt` and
`LNS_STEPS_MAX` on this path. Each period has 32 × 910 = 29,120 steps.
The 18-period limit is a safety cap. Start both runs from the supplied
steady state with the same executable, 192 MPI ranks (12 × 16), rank
placement, thread settings and file system. Run them separately with
field output enabled.

### Read the timers

In `phase_progress.log`, check `PHASE_PERIODIC_CHECK` from cycle 2 onward.
The monitor compares consecutive 32-sample wall-pressure records at 15
probes. It triggers when the maximum relative change in Eq. (43) is at
most 1% and the peak absolute signal reaches at least 0.001 times the
incident amplitude. Let the monitor determine the first passing cycle.
Check for `PHASE_SAMPLING_ENABLED`, 32 `PHASE_OBSERVATION` entries and
`PHASE_COMPLETE`.

For uninterrupted runs, read elapsed seconds including initialization
from the last value of `PHASE_TIMING_PERIODIC_STABLE` for the first pass.
For the first and last observation steps, look up `block_mpi_wall_s` in
`step_timing_from_*_through_*.csv`. These timestamps mark the states
before field output. Subtract the first timestamp from the last for
the 31 intervals between 32 frames. The time in `PHASE_OBSERVATION`
is simulation time. Compute speedup as UnSF elapsed time divided by
LNS elapsed time for the same interval.

| Interval | Reference steps | LNS (hh:mm:ss) | UnSF (hh:mm:ss) | Speedup |
|---|---:|---:|---:|---:|
| Onset to first pass | 0–173810 | 41:01:57 | 76:47:21 | 1.87× |
| Onset to first field | 0–174720 | 41:14:49 | 77:11:34 | 1.87× |
| First to 32nd field | 174720–202930 | 06:41:25 | 12:27:39 | 1.86× |

Both reference runs passed at the last phase of cycle 6 and saved the
first field at the start of cycle 7. Wall times depend on hardware and
I/O. Figure 19 interpolates the first four LNS periods from their total
time and adds the sampling interval measured after a restart at six
periods. A continuous rerun records these intervals directly.
