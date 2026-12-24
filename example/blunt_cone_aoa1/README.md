# Blunt cone at 1° incidence

The manuscript compares wall pressure on the spherical nose of a Mach 6,
5° half-angle cone. The archived field ends at the junction with the straight
cone, at s/r_n = 1.48353.

- Open the [original steady field](output/Result_00000240.pvts) with all four VTS pieces in the same directory.
- Open the [30 × 101 × 40 physical grid](grid/Nose.pvts) to inspect the fitted coordinates separately.

The grid was extracted from the archived field by removing the polar ghost row
and the duplicate azimuthal plane. All physical coordinates retain their original
Float32 values. The [field notes](output/README.md) describe the comparison interval.

The original Config.cfg and matching flow and shock restart records are unavailable.
This archive supports post-processing only. The visualization files lack the full
double-precision restart state.
