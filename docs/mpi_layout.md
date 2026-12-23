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

## Selecting the geometry formulation

Rank 0 reads `LASTFIT_GCL` at startup, prints the choice and broadcasts it.
Leave it unset or set it to `1` for the default discrete curl metrics described
below. Set it to `0` to evaluate the derivatives of `r = S + n H g` by the
chain rule. Other values abort startup. No change to `Config.cfg` is needed.

With `0`, grid initialization prepares the wall and stretching derivatives.
During geometry updates, ranks exchange the shock height and speed and
their surface derivatives, including the corner values needed to reconstruct
local volume metrics. The moving-grid flux and volume rate are retained.
The residual, its directional derivative and the LNS time step use the
same choice. The chain rule does not enforce the discrete metric identities.
Expect truncation differences between the two modes even with identical
inputs. Compare partitions within each mode separately.

For a case configured for four ranks, use `LASTFIT_GCL=0 mpiexec -n 4 ./LastFit1`
in Bash or set `$env:LASTFIT_GCL = '0'` before launching MPI in PowerShell.
Set the value back to `1` for the reference run. Start each run in a fresh
copy of the same case to avoid reusing the other run's restart files.

## Streamwise RK4 stage exchange

Rank 0 reads `LASTFIT_RK_X` once and broadcasts the setting. Use `0`
(default) for the full halo path. Use `1` to limit metric and primitive
work to the points consumed by the RK4 right-hand side. With discrete GCL,
this keeps full halos for the two volume divergences and sends only the
shock-plane values of the remaining metrics needed for the normal.
Use `2` to additionally overlap the two streamwise split-flux exchanges
with independent directional derivatives. Finish each exchange before
reusing its packed buffers. MPI progress and timing depend on the platform.

These options apply only to private RK4 stages with Model 1, a single
spanwise partition, multiple streamwise partitions and at least five
streamwise points per partition (Nx >= 5 * npx0). Published geometry
and other layouts retain full halos. Select `LASTFIT_GCL` independently.
For example, use `LASTFIT_RK_X=2 LASTFIT_GCL=1 mpiexec -n 4 ./LastFit1`
for a case configured for four ranks along the streamwise direction.

## Metric exchange contract

For a regular grid, synchronize the shock height and velocity before
constructing the coordinates. The wall and stretching data are already
available on the required faces. Keep the affine extension of the raw z
coordinate across the periodic seam. Only its derivatives are periodic.

The three spatial curls share the y and z coordinate derivatives. A stage
that needs only the curls exchanges the transverse faces of these derivatives.
When the caller requests the full coordinate gradient, the solver publishes
all three components for each direction, including corners. Each curl
publishes three outputs together, first in x, then in z after extending the
physical x boundaries. This order forwards valid corners.

On a fixed z extrusion (`ModelType=1`), `Initial_Grid` sets `WallNormalZ=0`.
All ranks pass `fixed_z=.true.` to the primal and tangent geometry routines.
The z grid velocity, its tangent and the z coordinate tangent then vanish
even for three-dimensional shock perturbations. Keep the discrete derivatives
of z. Both moving-grid curls and the fourth time-metric component can reuse
their input faces. For grids with z motion, pass `fixed_z=.false.` on every
rank to retain the product exchanges and all z motion terms.

Only the shock normal rate consumes the last two eta components of the
metric time derivative. On regular grids `at(:,Ny,:,4:5)` and its tangent
are defined on the padded shock surface only. The surface derivatives use
the same stencils and x end closures as the volume derivatives. Do not read
these two components at other j indices. The pole path keeps its original
volume derivatives, parity rules and exchange order.

When `npz0=1`, periodic copies stay local. With two regular z partitions,
the low and high neighbors coincide. A single `MPI_Sendrecv` sends both
slabs for each metric, scalar, flow or DPLUR rate exchange. The receive
datatype places them in the opposite ghosts. The two source slabs may
overlap on short blocks. Both copies are sent, so pairing reduces call
count without reducing payload. With more than two z partitions the two
neighbors are distinct and each receives its own slab.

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
mpiexec -n 4 ./build/metric_halo 9
mpiexec -n 4 ./build/metric_halo 6
```

The test checks the layout table without allocating the large grid. It
compares the complete arrays after each batched transfer with scalar
exchanges on 49 × 31 × 13 points. A sentinel in the unused halo detects
unintended writes. The cases cover local periodic copies, identical low
and high periodic neighbors, and distinct periodic neighbors on uneven
blocks. The extra runs check partially and fully overlapping send slabs.
The test also checks interleaved flow components, the single DPLUR rate
layer, and surface derivatives against volume results for schemes 1 and 5.
For each scheme, the fixed z path must match the general path with zero
z motion for both primal and tangent metrics, with and without a request
for the full primal coordinate gradient.

For solver timing use a separate, uninstrumented executable and
compare global elapsed time over the same steps. For each method report
speedup `T1 / Tp` and efficiency `T1 / (p * Tp)` for p MPI ranks.

## Checking the chain-rule tangent

The test compares the analytic directional derivative of the geometry
with a centered difference on the padded grid, including the polar path.

```bash
mpiifx -Ibuild tests/chain_metrics.f90 $(find build -name '*.o' ! -name main.o) \
  -qmkl=sequential -o build/chain_metrics
LASTFIT_GCL=0 mpiexec -n 4 ./build/chain_metrics 1
LASTFIT_GCL=0 mpiexec -n 4 ./build/chain_metrics 4
```
