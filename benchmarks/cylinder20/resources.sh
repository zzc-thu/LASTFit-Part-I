#!/bin/bash
# Read-only inventory, no allocation or queued jobs. Works without the solver package.
set -uo pipefail
p=${PARTITION:-q_intel_share}
me=$(id -un)
echo "=== $(date)  user=$me  partition=$p ==="
scontrol show partition "$p" -o
echo 'COUNT STATE CPUS SOCKETS:CORES:THREADS MEM_MiB FEATURES'
sinfo -N -h -p "$p" -o '%T %c %z %m %f' | sort | uniq -c
echo '=== Account and limits (some sites restrict visibility) ==='
sacctmgr -nP show assoc where user="$me" format=Account,Partition,QOS,MaxJobs,MaxSubmit,MaxWall,GrpTRES 2>&1 | head -20
squeue -u "$me" -o '%.12i %.16P %.10T %.6D %.6C %.12M %R' | head -20
echo '=== Scheduler dry runs, no jobs submitted ==='
rc=0
for nodes in 1 2 4 8; do
  part=$p
  t=${JOB_TIME:-00:30:00}
  if [[ $nodes == 1 ]]; then t=${REF_TIME:-06:00:00}; fi
  echo "--- $part  nodes=$nodes  time=$t ---"
  sbatch --test-only -p "$part" -N "$nodes" -n "$((64*nodes))" \
    --ntasks-per-node=64 --cpus-per-task=1 --hint=nomultithread \
    --exclusive -t "$t" --wrap='true' 2>&1 || rc=1
done
echo '1 rank per node estimated GiB: RK4 125.4, GMRES 207.3. One-node 64-rank GMRES deferred.'
echo 'Idle counts fluctuate. A dry run cannot guarantee acceptance, queue priority or memory fit.'
exit "$rc"
