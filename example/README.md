# Example cases

[Build and run](../README.md#build-and-run) · [Check file integrity](../README.md#data-integrity-and-scope)

| Case | Steady base flow | LNS | UnSF |
|---|---|---|---|
| [Circular cylinder](circular_cylinder/) | [101 × 61 × 20](circular_cylinder/output/) | — | — |
| [Blunt cone at incidence](blunt_cone_aoa1/) | [120 × 151 × 40 restart](blunt_cone_aoa1/restart/) and [30 × 101 × 40 nose field](blunt_cone_aoa1/output/) | — | — |
| [Parabolic leading edge](parabolic/) | [181 × 97 × 8](parabolic/baseflow/) | [Phase samples and first harmonic](parabolic/LNS/output/) | [Configuration only](parabolic/UnSF/Config.cfg), results pending |
| [HIFiRE-5](hifire5/) | [160 × 151 × 160](hifire5/baseflow/) | [E-4](hifire5/E4_LNS/output/) | [E-4](hifire5/E4_UnSF/output/), [E-3](hifire5/E3_UnSF/output/), [E-2](hifire5/E2_UnSF/output/) |

## Using the data

Open each case for grid dimensions, MPI partitions and file instructions.
The cylinder and cone include staging commands. The acoustic configurations
record the sampling runs. Resuming them requires transient checkpoints
beyond the supplied steady inputs. Keep each run in a separate directory.

Run `sha256sum -c SHA256SUMS` inside each case to verify its configuration
and numerical files. Keep all VTS pieces alongside their PVTS header.
