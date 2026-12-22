# LASTFit Part 1

Build with Intel MPI, Intel Fortran and MKL using make in this directory.
Run LastFit1 from a case directory containing Config.cfg, INIT, JACO,
CheckFiles and RESU_STEADY. Match the number of MPI ranks to npx0 * npz0.

The steady solver selector Select_Kind_Solver accepts three values.

| Value | Method |
| --- | --- |
| 1 | RK4 |
| 2 | DPLUR |
| 3 | GMRES without preconditioning |

Omit Select_Kind_Precon_Solver or set it to 0. Nonzero values are rejected.
DPLUR on a polar grid requires even Nz for the opposite azimuth mapping.
Rebuild in a fresh build directory when switching versions.

The repository-level src tree is the historical CPC revision. This directory
is self-contained. Do not mix its object files with that tree.
