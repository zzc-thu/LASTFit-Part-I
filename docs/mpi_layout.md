# MPI layout and metric halo checks

[Usage guide](usage.md) | [Verification](verification.md)

## Choosing a layout

Each MPI rank owns one block. In `Config.cfg`, keep positive `npx0` and
`npz0` for a fixed streamwise by spanwise layout. Their product must equal the
number of MPI ranks. Use that same layout and rank order when loading a
rank-local restart. The solver does not redistribute restart files.

For a regular extruded grid (`ModelType=1`), set both values to zero to choose
the layout at startup, for example with a fresh flow or a shared plane input.
A single zero is invalid. Other grid types still require an explicit layout.

```fortran
  npx0 = 0,
  npz0 = 0,
```

The selector enumerates factor pairs of the MPI size. Each local block needs
at least twice the halo width in x for the edge stencil and one halo width
in z. The existing remainder split keeps widths within one point along each
direction. Read the chosen layout and minimum and maximum physical points
per rank in the startup log.

The score multiplies the largest local x-z area by a face-length estimate.
For a pair `px × pz`, the x contribution is `(px - 1) * Nz`. A periodic
z split adds `pz * (Nx + overlap * px)` for `pz > 1`, allowing for a mix of
face-only and corner-forwarding transfers. With a single z partition, periodic
copies stay local. The score omits constant factors shared by the candidates.
It estimates communication and load imbalance. Placement, bandwidth and
solver-specific costs can change the fastest layout. Compare fixed layouts
on the target system when tuning a run.

For 1201 × 401 × 200 points and a halo width of three, the selector gives

| MPI ranks | x × z partitions | Local x points | Local z points |
| ---: | ---: | ---: | ---: |
| 1 | 1 × 1 | 1201 | 200 |
| 4 | 4 × 1 | 300–301 | 200 |
| 16 | 16 × 1 | 75–76 | 200 |
| 32 | 16 × 2 | 75–76 | 100 |
| 64 | 16 × 4 | 75–76 | 50 |

## Metric exchange contract

On the regular grid the metric curl exchanges the two inputs needed for
each x or z derivative together. Directional derivatives read face halos.
The output exchange batches the three x components, extends the physical
x boundaries and then publishes the full periodic z slabs, including corners.
The batched exchanges reuse the existing five-variable buffers. The grid
velocity derivatives reuse the valid input halos in both the nonlinear and
linearized paths. The pole path retains its original boundary handling.

## Regression

Build the solver first. With Intel MPI and the default build directory,
use the same compiler wrapper as the solver. For example, from the repository
root with `mpiifx` available, run

```bash
make FC=mpiifx
mpiifx -Ibuild tests/metric_halo.f90 $(find build -name '*.o' ! -name main.o) \
  -qmkl=sequential -o build/metric_halo
for n in 1 4 6; do
  mpiexec -n "$n" ./build/metric_halo || exit 1
done
```

The test checks the layout table without allocating the large grid. It
compares the complete arrays after each batched transfer with scalar
exchanges on 49 × 31 × 13 points. A sentinel in the unused halo detects
unintended writes. The cases cover local periodic copies, identical low
and high periodic neighbors, and distinct periodic neighbors on uneven
blocks. For solver timing use a separate, uninstrumented executable and
compare global elapsed time over the same steps. For each method report
speedup `T1 / Tp` and efficiency `T1 / (p * Tp)` for p MPI ranks.
