#!/bin/bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
export LC_ALL=C
exec 8>.collect.lock
flock 8
{
    echo 'method,ranks,npx,npz,status,steps,seconds,job,partition,nodes,host'
    while read -r name m n x z; do
        [[ -s $name/job.txt && -s $name/convergence.txt ]] || continue
        read -r job part nodes host <"$name/job.txt"
        read -r status steps seconds <"$name/convergence.txt"
        echo "$m,$n,$x,$z,$status,$steps,$seconds,$job,$part,$nodes,$host"
    done <cases.tsv
} >summary.tmp
mv -f -- summary.tmp summary.csv
