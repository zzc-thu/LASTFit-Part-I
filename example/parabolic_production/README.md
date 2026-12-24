# Parabolic leading edge

## 181 × 97 × 8 grid, 16 × 1 MPI ranks

- [Base flow](baseflow/) contains 16 flow and shock pairs shared by LNS
  and UnSF, the grid coordinates and steady wall and shock profiles.
  Extract the pairs into a fresh run directory with
  `unzip -n baseflow/restart/ranks_000-015.zip -d run/RESU_STEADY`.
- [LNS](LNS/output/) covers 96 phases from step 880000 through 1117500,
  at intervals of 2500 steps. Open [the final PVTS](LNS/output/snapshot/LNSResults_Step_0001117500.pvts)
  with all 16 VTS pieces alongside it. LNS_H1.vtk and harmonic.npz contain
  the first harmonic. The CSV files include the sampling events, wall history,
  surface response and temperature profiles.
- [UnSF](UnSF/Config.cfg) contains the setup for the 97-point calculation.
  No verified response on this grid was available for this release.

The configurations record the original runs, including continuation controls.
A continuation needs additional transient files. See the compact [LNS](../parabolic_lns/)
and [UnSF](../parabolic_nonlinear/) examples for standalone staging instructions.

## 181 × 121 × 8 grid, archived comparison

The manuscript error table uses separate [LNS](LNS/archive_181x121x8/temperature_profiles.csv)
and [UnSF](UnSF/archive_181x121x8/temperature_profiles.csv) records.
Compare the amplitude_f0_in_stored_T_units column at the same station and
normal distance. Each series contains 226 common points per station.
The LNS and UnSF sampling intervals are 0.018 and 0.020 respectively.
UnSF_new is a second archive with interval 0.010. Each phase is relative
to its own first sample. The absolute phase between records is unknown.
