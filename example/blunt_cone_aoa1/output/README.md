# Archived spherical nose field

Open [Result_00000240.pvts](Result_00000240.pvts) with the four VTS pieces in this folder.
This is the steady field used for the manuscript mesh and wall-pressure comparison
at 1 degree incidence. The physical grid has 30 × 101 × 40 points. The stored
31 × 101 × 41 layout includes a polar ghost row and a repeated azimuthal plane.
Only the spherical nose is covered. The comparison uses 61 interpolated stations
over 0.05 ≤ s/r_n ≤ 1.45.

The [runnable example](../README.md) uses a separate 120 × 151 × 40 grid and
eight ranks. Keep its configuration, grid and restart together. The four-piece
visualization archive cannot restart that calculation. The original nose run's
complete input and convergence history have not been recovered.
