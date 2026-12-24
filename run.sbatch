#!/bin/bash
#SBATCH --exclusive
set -euo pipefail
name=${1:?}
case "$name" in RK4|DPLUR|GMRES) ;; *) exit 2 ;; esac
[[ $PWD == */"$name" && ${SLURM_JOB_PARTITION:?} == q_intel_share &&
   ${SLURM_JOB_NUM_NODES:?} == 1 && ${SLURM_NTASKS:?} == 8 && ${SLURM_CPUS_PER_TASK:-1} == 1 ]]
id=${SLURM_JOB_ID:?}
[[ $id =~ ^[0-9]+$ && ! -e convergence.txt && ! -e job.txt ]]
root=$(dirname -- "$PWD")
# Shared aliases for tools looking for out_JOBID.log and err_JOBID.log.
ln -s "slurm-$id.out" "out_$id.log"
ln -s "slurm-$id.err" "err_$id.log"
printf 'CASE=%s JOB=%s HOST=%s GRID=101x61x20 MPI=8 (8x1) OUTPUT_EVERY=50\n' "$name" "$id" "$SLURM_JOB_NODELIST"
cd -- "$root"
sha256sum --quiet -c SHA256SUMS
sha256sum --quiet -c binary.sha256
source ./env.sh
ulimit -s unlimited
printf 'BASE=%s BINARY=%s METRICS=discrete-GCL RK_X=%s STACK=%s\n' "$(<GIT_COMMIT)" "$(cut -d' ' -f1 binary.sha256)" "$LASTFIT_RK_X" "$(ulimit -s)"
cd -- "$name"
export SLURM_EXPORT_ENV=ALL
srun --mpi=pmi2 --exact --kill-on-bad-exit=1 --nodes=1 --ntasks=8 --ntasks-per-node=8 \
    --cpus-per-task=1 --cpu-bind=cores --distribution=block:block "$root/LastFit1-avx2" </dev/null
read -r status steps seconds <convergence.txt
[[ $status == CONVERGED || $status == STEP_LIMIT ]]
[[ $steps =~ ^[0-9]+$ ]] && (( steps>0 && steps<=5000001 )) || exit 3
printf '%s %s 1 %s\n' "$id" "$SLURM_JOB_PARTITION" "$SLURM_JOB_NODELIST" >job.tmp
mv -- job.tmp job.txt
cat convergence.txt
cd -- "$root"
bash collect.sh
if [[ $status == STEP_LIMIT ]]; then echo "$name reached the step limit without convergence" >&2; exit 10; fi
