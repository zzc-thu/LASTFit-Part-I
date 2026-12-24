# Circular cylinder at step 275000

The manuscript uses the Mach 5.73 steady solution on a 101 × 61 × 20 grid
with Re = 2050. The [archived configuration](Config.cfg) uses GMRES without
preconditioning, a CFL ramp from 0.6 to 50 and an 8 × 1 MPI partition.

- [Restart files](restart/) contain the original eight double-precision flow and shock pairs.
- [Grid](grid/Grid_275000.pvts) contains the fitted coordinates at step 275000.
- [Base flow](output/Result_275000.pvts) contains pressure, temperature, density and velocity components.

The two ParaView datasets are single-piece Float32 exports of the same checkpoint.
The export joins the eight ranks after dropping halo cells. The centerline shock
stand-off distance in the checkpoint is 0.48513448 in reference-length units.

## Continue from the checkpoint

The archived configuration starts from scratch. Its iteration limit is 5000001.
To continue, build [LastFit](../../README.md#build-and-run) and run the commands
below from the repository root. Only the staged configuration changes.

~~~bash
set -e
case_dir="$PWD/example/circular_cylinder"
(cd "$case_dir" && sha256sum -c SHA256SUMS)
run_dir=$(mktemp -d "$PWD/cylinder.XXXXXXXX")
mkdir -p "$run_dir"/{INIT,CheckFiles,JACO,RESU,RESU_STEADY,LNSResults,Pert}
cp ./LastFit "$run_dir/"
sed -E 's/^([[:space:]]*IF_Continue_Calculate[[:space:]]*=[[:space:]]*)0,/\11,/' "$case_dir/Config.cfg" > "$run_dir/Config.cfg"
cp "$case_dir"/restart/*.{flowsfg,shksfg} "$run_dir/RESU/"
(cd "$run_dir" && mpirun -np 8 ./LastFit)
~~~
