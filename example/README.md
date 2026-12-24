# Example Cases

[Overview](../README.md) | [Build and execution](../README.md#build-and-run) | [Verification](https://github.com/zzc-thu/LASTFit-Part-I/blob/a6e9fddfb1d1d50d472788e753c410bb1b2e419f/docs/verification.md)

The five examples cover steady base flows, nonlinear acoustic response, and
AD-LNS evolution. Configurations, reference grids, restart or base-flow inputs,
and representative solver output are supplied. Run calculations in isolated directories.

## Case Index

### Manuscript results

| Data | Grid | Contents |
|---|---|---|
| [HIFiRE-5](hifire5_production/) | 160 × 151 × 160 | Steady input, E-4 LNS and E-4, E-3, E-2 UnSF samples |
| [Parabolic leading edge](parabolic_production/) | 181 × 97 × 8 and 181 × 121 × 8 | Steady input, LNS fields and archived LNS/UnSF profiles |

### Compact examples

| Case | Analysis | Grid in primary configuration | MPI ranks | Input files for default run |
|---|---|---:|---:|---|
| [Circular cylinder](circular_cylinder/) | Steady nonlinear | 101 x 61 x 20 | 8 | `restart/` to `RESU/` |
| [Parabolic leading edge](parabolic_nonlinear/) | Nonlinear acoustic | 81 x 51 x 8 | 1 | Local restart to `RESU/` and the LNS base flow to `RESU_STEADY/` |
| [Parabolic leading edge, LNS](parabolic_lns/) | AD-LNS | 81 x 51 x 8 | 1 | `restart/` to `RESU_STEADY/` |
| [Blunt cone at incidence](blunt_cone_aoa1/) | Steady nonlinear | 120 x 151 x 40 | 8 | None; checkpoint provided |
| [HIFiRE-5-type elliptic cone](hifire5_acoustic/) | Nonlinear acoustic | 90 x 81 x 160 | 4 | `restart/unsteady/` to `RESU_STEADY/` |

The blunt-cone output is the [30 x 101 x 40 manuscript nose field](blunt_cone_aoa1/output/).
The grid listed above belongs to the separate runnable example.

HIFiRE also includes a one-rank steady configuration with a separate grid.

## Manuscript Section 6.2

- The cylinder uses the benchmark grid dimensions and eight flow and shock file pairs.
- The two compact parabolic examples use 81 x 51 x 8. The figures use 181 x 97 x 8 and the error table uses 181 x 121 x 8.
- The blunt-cone output contains the four-piece 30 x 101 x 40 nose field. Its eight-rank restart belongs to the larger runnable case.
- The [steady HIFiRE configuration](hifire5_acoustic/Config_steady.cfg) uses 90 x 41 x 40 on one rank. The four-rank acoustic input uses 90 x 81 x 160. Neither uses the 160 x 151 x 160 production grid.

## Compact example organization

```text
case/
  Config.cfg       Runtime namelist
  grid/            Reference VTK grid
  restart/         Flow and shock restart data
  output/          Representative solver fields and output documentation
  README.md        Parameters, run commands, and data scope
  SHA256SUMS       Configuration and numerical-file checksums
```

The grid is generated from the configuration. Runtime directory names differ
from this reference-data layout; use the complete commands in the case READMEs.
The `output/` directory contains one representative PVTS dataset with all
referenced VTS pieces. It is not the live output destination for a calculation.

## Integrity and Scope

Each manifest covers the supplied configuration and numerical data, excluding
documentation. Run `sha256sum -c SHA256SUMS` from the selected case directory.
Open grid PVTS headers, with every referenced piece available, to inspect meshes.

The MPI decomposition must match the restart. The supplied inputs are not
complete manuscript reproduction datasets. Preserve them and modify only
staged copies during a run. See the production directories above for the available phase samples and harmonic data.
