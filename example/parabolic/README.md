# Parabolic leading edge

[Case index](../README.md) · [Base flow](baseflow/) · [Checksums](SHA256SUMS)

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
- [UnSF](UnSF/Config.cfg) uses the same grid and steady input. Only the configuration is included. Results are pending.

The configurations retain the original continuation controls. Resuming a transient run requires its matching checkpoint.
