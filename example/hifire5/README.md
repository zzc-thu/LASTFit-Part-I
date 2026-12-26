# HIFiRE-5 acoustic response

[Case index](../README.md) · [Base flow](baseflow/) · [Checksums](SHA256SUMS)

The production grid has 160 × 151 × 160 points and 12 × 16 MPI ranks.
The four calculations used byte-identical steady flow and shock files.
[baseflow/restart](baseflow/restart/) contains all 192 pairs, grouped by rank.
The base-flow configuration describes the steady setup. The steady input
actually used for the acoustic runs is the archived binary state.

| Record | Incident amplitude | Window (periods) | First and last sampled steps | Stride |
|---|---:|---:|---:|---:|
| [E4_LNS](E4_LNS/output/) | 0.0005 | [15, 18) | 436800–523250 | 910 |
| [E4_UnSF](E4_UnSF/output/) | 0.0005 | [15, 18) | 218400–261625 | 455 |
| [E3_UnSF](E3_UnSF/output/) | 0.005 | [12, 15) | 174720–217945 | 455 |
| [E2_UnSF](E2_UnSF/output/) | 0.05 | [7, 10) | 203840–290290 | 910 |

The windows start at the indicated period and exclude the right endpoint.
Each Config.cfg preserves the original continuation settings. The opening
comments in the two E4 configurations refer to an earlier run. Use the
steps in the NPZ and JSON files for the samples listed here. Restarting
at a sampling boundary also requires the corresponding transient checkpoint.

The [earlier records](https://github.com/zzc-thu/LASTFit-Part-I/tree/c991163bb9305b36ce6f9a47dfb89ef0c80c1b8d/example/hifire5)
cover [6, 9) for both E4 cases and [7, 10) for E3 UnSF.

## Inspect the results

Each NPZ contains 96 samples covering three periods with 32 phases each.
Use NumPy to read the wall coordinates, wall pressure, station pressures,
temperature profiles, wall distances, steps and nondimensional times.
The p_wall arrays use float64 for E4 and E3 and float32 for E2.
The JSON file lists the meridian angles, station positions, time step and
sampling window. Station CSV indices start at zero and follow the two
station axes of p_station. A1 through A3 are pressure amplitudes computed
with a periodic Blackman window and normalization 2/sum(w) over 96 samples.
The three-dimensional volume time series are omitted.

~~~python
import numpy as np
with np.load("E2_UnSF/output/E2_UnSF_samples.npz") as data:
    print(data.files)
    print(data["steps"][[0, -1]])
    print(data["p_wall"].shape, data["t_profiles"].shape)
~~~

## Extract the steady input

From this directory, use a new run directory on a filesystem with enough
space for the uncompressed files.

~~~bash
mkdir -p run/RESU_STEADY
for f in baseflow/restart/*.zip; do unzip -n "$f" -d run/RESU_STEADY || exit 1; done
~~~
