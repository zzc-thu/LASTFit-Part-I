#!/bin/bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
bash collect.sh
shopt -s nullglob
files=(summary.csv GIT_COMMIT Makefile SHA256SUMS BASE_SHA256SUMS cases.tsv README.md CV50.md *.sh run.sbatch)
for f in build.log submitted.tsv binary.sha256; do
    if [[ -f $f ]]; then files+=("$f"); fi
done
for name in RK4 DPLUR GMRES; do
    files+=("$name/Config.cfg" "$name"/*.txt "$name"/*.id "$name"/slurm-*.out "$name"/slurm-*.err "$name"/preflight*.log "$name"/submit*.err)
done
archive="CV24_results_$(date +%Y%m%d_%H%M%S).tar.gz"
tar -czf "$archive" -- "${files[@]}"
echo "$archive"
