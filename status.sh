#!/bin/bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
export LC_ALL=C
date
queue=$(squeue -h -u "$(id -un)" -o '%i|%T|%M|%R' 2>/dev/null) || queue=''
printf '%-7s %-10s %-13s %-12s %-9s %-12s %-12s %-12s %-12s %s\n' METHOD JOBID STATE TIME STEPS RHO RHOE SHOCK_H SHOCK_V NODE_OR_REASON
for name in RK4 DPLUR GMRES; do
    id=-; state=NOT_SUBMITTED; elapsed=-; loc=-; stats='- - - - -'
    if [[ -s $name/submitted.id ]]; then
        id=$(<"$name/submitted.id")
        row=$(awk -F'|' -v id="$id" '$1==id {print;exit}' <<<"$queue")
        if [[ -n $row ]]; then
            IFS='|' read -r _ state elapsed loc <<<"$row"
        else
            if [[ -s $name/job.txt && -s $name/convergence.txt ]]; then read -r state _ <"$name/convergence.txt"; else state=CHECK_LOG; fi
        fi
        log="$name/slurm-$id.out"
        if [[ -s $log ]]; then
            stats=$(tail -n 100 "$log" | awk 'NF==5 && $1~/^[0-9]+$/ {r=$0} END{print (r?r:"- - - - -")}')
        fi
    fi
    read -r step a b c d <<<"$stats"
    if [[ $step != - ]]; then
        printf -v a '%.4e' "$a"
        printf -v b '%.4e' "$b"
        printf -v c '%.4e' "$c"
        printf -v d '%.4e' "$d"
    fi
    printf '%-7s %-10s %-13s %-12s %-9s %-12s %-12s %-12s %-12s %s\n' "$name" "$id" "$state" "$elapsed" "$step" "$a" "$b" "$c" "$d" "$loc"
    if [[ -s $name/convergence.txt && -s $name/job.txt ]]; then
        read -r result count seconds <"$name/convergence.txt"
        printf '        %-10s %s  final step %s  solver wall %.3f s\n' "$name" "$result" "$count" "$seconds"
    elif [[ $state == CHECK_LOG ]]; then
        echo "        Check $name/slurm-$id.err and sacct -j $id"
    fi
done
