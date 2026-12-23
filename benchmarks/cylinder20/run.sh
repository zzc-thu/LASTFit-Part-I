#!/bin/bash
#SBATCH --partition=q_intel_share
#SBATCH --exclusive
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
set -euo pipefail
mode=${1:-start}
if [[ $mode == worker || $mode == segment ]]; then cd -- "${SLURM_SUBMIT_DIR:?}"; else cd -- "$(dirname -- "$0")"; fi
root=$PWD
out=$root/results
mkdir -p "$out"
if [[ $mode == worker && $2 =~ ^n2_16x4(_r[23])?$ ]]; then
  rc=0
  order="wide compact"
  if [[ $2 == *_r2 ]]; then order="compact wide"; fi
  for layout in $order; do
    if [[ $layout == wide ]]; then
      bash "$root/run.sh" segment "$2" "$3" "$4" "$5" "$6" || rc=1
    else
      bash "$root/run.sh" segment "sock${2#n}" "$3" "$4" compact "$6" || rc=1
    fi
  done
  exit "$rc"
fi
case $mode in
  priority)
    [[ $# == 3 ]] || { echo "bash run.sh priority G1_JOBID G3_JOBID"; exit 2; }
    sha256sum --quiet -c SHA256SUMS
    exec python3 priority.py "$2" "$3";;
  resources) exec bash resources.sh;;
  usage) exec bash usage.sh;;
  status|watch) exec python3 report.py "$mode";;
  plot) python3 report.py status; exec python3 plot.py;;
  plan) cat groups.tsv; exit 0;;
  worker|segment|all|first|start|n1|n2|n4|n8|highmem|check|retry) ;;
  *) echo 'bash run.sh [resources|check|start|all|first|priority G1_ID G3_ID|n1|n2|n4|n8|highmem|plan|status|watch|usage|plot|retry GROUP]' >&2; exit 2;;
esac
if [[ $mode == worker || $mode == segment ]]; then
  g=$2; nodes=$3; n=$4; mapping=$5; list=$6
  j=${SLURM_JOB_ID:?}
  run=$out/$g/$j
  mkdir -p "$out/$g"; mkdir "$run"
  trap 'rc=$?; if [[ ! -e $run/finished ]]; then echo "worker exit $rc" > "$run/failed"; fi; python3 "$root/report.py" export || true' EXIT
  echo "$SLURM_JOB_NODELIST $SLURM_JOB_PARTITION $g $list" > "$run/job.txt"
  source ./env.sh
  sha256sum --quiet -c binaries.sha256
  sha256sum --quiet -c SHA256SUMS
  [[ $SLURM_JOB_NUM_NODES == "$nodes" && $((n%nodes)) == 0 ]]
  unset SLURM_NTASKS SLURM_NPROCS SLURM_NTASKS_PER_NODE SLURM_TASKS_PER_NODE SLURM_MEM_PER_CPU SLURM_MEM_PER_GPU
  distribution="$mapping:cyclic"
  if [[ $mapping == compact ]]; then distribution=block:block; fi
  launch(){
    srun --mem=0 --mpi=pmi2 --exact --kill-on-bad-exit=1 -N "$nodes" -n "$n" \
      --ntasks-per-node="$((n/nodes))" -c 1 --distribution="$distribution" --cpu-bind=verbose,cores \
      bash "$root/launch.sh" "$1" >startup.tmp 2>binding.log
  }
  mkdir "$run/probe"; cd "$run/probe"; touch started
  launch "$root/triad"
  sort -n rank.* > placement.txt
  python3 "$root/report.py" probe "$g" "$j" probe
  touch "$run/probe.ok"
  bad=0
  for m in ${list//,/ }; do
    echo "$(date) $g $j $m"
    mkdir "$run/$m"; cd "$run/$m"
    cp "$root/cases/${g}_$m/Config.cfg" Config.cfg
    ln -s "$root/plane.bin" plane.bin
    touch started
    if launch "$root/LastFit1-avx2" && sort -n rank.* >placement.txt && python3 "$root/report.py" validate "$g" "$j" "$m"; then
      touch done
    else
      echo "step or validation failed, see $g/$j/$m and $g-$j.log" >failed; bad=1
    fi
    python3 "$root/report.py" export || true
  done
  touch "$run/finished"
  exit "$bad"
fi
if [[ $mode == retry ]]; then
  [[ $# == 2 && $2 =~ ^[A-Za-z0-9_]+$ ]] || { echo "bash run.sh retry GROUP"; exit 2; }
  retry=${2/#sock2_/n2_}
fi
exec 9>"$out/.submit.lock"
flock -n 9 || { echo 'Another submission in progress'; exit 1; }
sha256sum --quiet -c SHA256SUMS
python3 -c 'import sys; assert sys.version_info >= (3,6)'
if [[ $mode != check ]]; then
  source ./env.sh
  if [[ ! -s binaries.sha256 ]]; then
    echo "Building LastFit1-avx2 and bandwidth probe (results/build.log)"
    make -j4 PROFILE=ycsc-avx2 >"$out/build.log" 2>&1 || { tail -40 "$out/build.log"; exit 1; }
    mpiifort -fc=ifort -O3 -march=core-avx2 -fp-model precise -o triad triad.f90 >>"$out/build.log" 2>&1 || { tail -30 "$out/build.log"; exit 1; }
    sha256sum LastFit1-avx2 triad plane.bin SHA256SUMS >binaries.sha256.tmp
    mv binaries.sha256.tmp binaries.sha256
  fi
  sha256sum --quiet -c binaries.sha256
fi
declare -A tailid=()
errors=0; found=0
# Preserve lane order across reconnects and interrupted submissions.
queued=$(squeue -h -u "$(id -un)" -o '%i')
if [[ -s $out/submitted.tsv ]]; then
  while read -r old g nodes n list lane; do
    if grep -qx "$old" <<<"$queued"; then tailid[$lane]=$old; fi
  done <"$out/submitted.tsv"
fi
while read -r g nodes n mapping list phase; do
  lane=n$nodes
  if [[ $phase == highmem ]]; then lane=highmem; fi
  # Let the two one-rank references start independently on separate nodes.
  if [[ $g == ref_GMRES ]]; then lane=refGMRES; fi
  if [[ $mode == retry ]]; then
    [[ $g == "$retry" ]] || continue
    if [[ -s $out/$g.id ]]; then
      old=$(cat "$out/$g.id")
      if grep -qx "$old" <<<"$queued"; then echo "$old still active"; exit 1; fi
      retry_ok=0
      for m in ${list//,/ }; do
        if [[ ! -e $out/$g/$old/$m/done ]]; then retry_ok=1; fi
        if [[ $g =~ ^n2_16x4(_r[23])?$ && ! -e $out/sock${g#n}/$old/$m/done ]]; then retry_ok=1; fi
      done
      if (( !retry_ok )); then echo "$g already complete"; exit 1; fi
    fi
  else
    if [[ $mode == all || $mode == first || $mode == check ]]; then
      if [[ $mode == first && $g =~ _r[23]$ ]]; then continue; fi
      [[ $lane != highmem ]] || continue
    elif [[ $mode == start ]]; then
      [[ $nodes -le 2 && $lane != highmem ]] || continue
    else
      [[ $mode == "$lane" || ( $mode == n1 && $lane == refGMRES ) ]] || continue
    fi
    if [[ -s $out/$g.id ]]; then continue; fi
  fi
  found=1
  part=q_intel_share
  if [[ $phase == highmem ]]; then
    part=${HIGHMEM_PARTITION:?Specify a compatible two-socket 64-core Intel 8358 partition}
  fi
  opts=(-J "C2_$g" -p "$part" -N "$nodes" -n "$((nodes*64))" --ntasks-per-node=64
        --chdir="$root" --output="$out/$g-%j.log")
  # q_intel_share accepts its per-CPU memory default for full-node jobs.
  # Requesting all installed memory here passed --test-only but failed on submission.
  if [[ $phase == highmem ]]; then opts+=(--mem="${HIGHMEM_REQUEST:-320G}"); fi
  wall=${JOB_TIME:-}
  if [[ $g == ref_* ]]; then wall=${REF_TIME:-$wall}; fi
  if [[ -n $wall ]]; then opts+=(-t "$wall"); fi
  args=("$root/run.sh" worker "$g" "$nodes" "$n" "$mapping" "$list")
  echo "$g  nodes=$nodes  ranks=$n   $list"
  if [[ $mode == check ]]; then
    sbatch --test-only "${opts[@]}" "${args[@]}" </dev/null || errors=1
    continue
  fi
  if [[ -n ${tailid[$lane]:-} ]]; then opts+=("--dependency=afterany:${tailid[$lane]}"); fi
  if ! receipt=$(sbatch --parsable "${opts[@]}" "${args[@]}" </dev/null 2> >(tee -a "$out/submit.log" >&2)); then
    echo "Submission stopped at $g. Previous job IDs saved. Rerun after correcting the request." | tee -a "$out/submit.log" >&2
    exit 1
  fi
  id=${receipt%%;*}
  [[ $id =~ ^[0-9]+$ ]] || { echo "Check squeue before submitting again: $receipt"; exit 1; }
  echo "$id" >"$out/$g.id.tmp"
  mv "$out/$g.id.tmp" "$out/$g.id"
  printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$id" "$g" "$nodes" "$n" "$list" "$lane" | tee -a "$out/submitted.tsv"
  tailid[$lane]=$id
done <groups.tsv
if [[ $mode == retry && $found == 0 ]]; then echo 'Unknown group'; exit 2; fi
flock -u 9
if [[ $mode == check ]]; then exit "$errors"; fi
[[ -s $out/submitted.tsv ]] || { echo 'No job receipts. Check results and squeue before submitting again.' >&2; exit 1; }
if [[ ${NO_WATCH:-0} == 1 ]]; then exit 0; fi
exec python3 report.py watch
