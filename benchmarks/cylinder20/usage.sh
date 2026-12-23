#!/bin/bash
# Slurm MaxRSS on a step is the largest individual task, not the sum per node.
set -euo pipefail
cd -- "$(dirname -- "$0")"
[[ -s results/submitted.tsv ]] || { echo 'No submissions'; exit 0; }
ids=$(cut -f1 results/submitted.tsv | paste -sd, -)
sacct -P -j "$ids" --format=JobID,State,ExitCode,Elapsed,AllocCPUS,NNodes,ReqMem,MaxRSS,MaxRSSNode,NodeList | tee results/accounting.psv
