# Example cases

[Build and run](../README.md#build-and-run) · [Check file integrity](../README.md#data-integrity-and-scope)

| Case | Steady base flow | LNS | UnSF |
|---|---|---|---|
| [Circular cylinder](circular_cylinder/) | [101 × 61 × 20, step 275000](circular_cylinder/output/) | — | — |
| [Blunt cone at incidence](blunt_cone_aoa1/) | [30 × 101 × 40 nose field](blunt_cone_aoa1/output/) and [reconstructed restart](blunt_cone_aoa1/README.md#run-a-four-rank-steady-restart) | — | — |
| [Parabolic leading edge](parabolic/) | [181 × 97 × 8](parabolic/baseflow/) | [Instantaneous field](parabolic/LNS/output/snapshot/LNSResults_Step_0001117500.pvts) | [Instantaneous field](parabolic/UnSF/output/snapshot/Pert_Result_Step_0000957500.pvts) |
| [HIFiRE-5](hifire5/) | [160 × 151 × 160](hifire5/baseflow/) | [E-4](hifire5/E4_LNS/output/snapshot/LNSResults_Step_0000261170.pvts) | [E-4](hifire5/E4_UnSF/output/snapshot/Pert_Result_Step_0000130585.pvts), [E-3](hifire5/E3_UnSF/output/snapshot/Pert_Result_Step_0000145145.pvts), [E-2](hifire5/E2_UnSF/output/snapshot/Pert_Result_Step_0000290290.pvts) |

The LNS and UnSF links open individual PVTS headers. See the
[parabolic](parabolic/README.md#perturbation-snapshots) and
[HIFiRE-5](hifire5/README.md#perturbation-snapshots) guides for input
configurations and the timing of each snapshot relative to the paper.

## Using the data

Open each case for grid dimensions, MPI partitions and file instructions.
The cylinder includes a native restart. The cone includes a reconstructed
steady restart for a four-rank test. All six [parabolic](parabolic/README.md)
and [HIFiRE-5](hifire5/README.md) LNS and UnSF configurations start from
the corresponding steady restart and select the paper's sampling window.
Use a separate directory for each run.

Run `sha256sum -c SHA256SUMS` inside each case to verify the supplied files. Keep all VTS pieces alongside their PVTS header.
