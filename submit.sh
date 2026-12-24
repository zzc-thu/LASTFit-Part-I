#!/bin/bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
root=$PWD
export LC_ALL=C
mode=${1:-submit}
[[ $mode == prepare || $mode == submit ]] || exit 2
exec 9>.submit.lock
flock -n 9 || { echo 'CV24 submission is in progress' >&2; exit 1; }
names=(RK4 DPLUR GMRES)
sha256sum --quiet -c SHA256SUMS
source ./env.sh
if [[ -s binary.sha256 ]] && grep -q "  LastFit$" binary.sha256; then
    sha256sum --quiet -c binary.sha256
else
    echo "Compiling LASTFit (base $(<GIT_COMMIT)) with Intel AVX2. See build.log"
    if ! make -B -j4 >build.log 2>&1; then tail -n 60 build.log >&2; exit 1; fi
    [[ -x LastFit ]]
    flags=$(sed -n 's/^FFLAGS = //p' Makefile)
    count=$(grep -Fc -- "mpiifort -fc=ifort $flags -c " build.log || true)
    sources=(src/*.f90)
    if [[ $count != ${#sources[@]} ]]; then
        echo "Check build.log: matched $count of ${#sources[@]} compilation commands" >&2
        exit 1
    fi
    echo "$count files compiled with $flags"
    sha256sum LastFit >binary.sha256
fi
options(){
    opts=(-p q_intel_share -J "CV24_$1" -N 1 -n 8 --ntasks-per-node=8
          --cpus-per-task=1 --hint=nomultithread --chdir="$root/$1"
          --output="$root/$1/slurm-%j.out" --error="$root/$1/slurm-%j.err"
          "$root/run.sbatch" "$1")
}
for name in "${names[@]}"; do
    [[ -d $name && ! -L $name && -f $name/Config.cfg && ! -L $name/Config.cfg ]]
    if [[ -s $name/submitted.id ]]; then
        [[ $(<"$name/submitted.id") =~ ^[0-9]+$ ]] || exit 2
        continue
    fi
    [[ ! -e $name/submit.pending && ! -e $name/convergence.txt && ! -e $name/job.txt ]] ||
        { echo "Review existing files in $name before submitting" >&2; exit 3; }
    options "$name"
    if ! sbatch --test-only "${opts[@]}" >"$name/preflight.log" 2>&1; then
        cat "$name/preflight.log" >&2
        exit 4
    fi
done
if [[ $mode == prepare ]]; then echo "Build and Slurm preflight passed."; exit 0; fi
for name in "${names[@]}"; do
    if [[ -s $name/submitted.id ]]; then
        echo "Keeping CV24_$name $(<"$name/submitted.id")"
        continue
    fi
    options "$name"
    if ! sbatch --parsable "${opts[@]}" >"$name/submit.pending" 2>"$name/submit.err"; then
        cat "$name/submit.err" >&2
        mv -- "$name/submit.pending" "$name/submit.failed"
        exit 11
    fi
    receipt=$(<"$name/submit.pending")
    id=${receipt%%;*}
    [[ $id =~ ^[0-9]+$ ]] || { echo "Inspect $name/submit.pending" >&2; exit 12; }
    printf '%s\n' "$id" >"$name/submitted.id.tmp"
    mv -- "$name/submitted.id.tmp" "$name/submitted.id"
    mv -- "$name/submit.pending" "$name/receipt.txt"
    printf '%s\tCV24_%s\t8\t%s\n' "$id" "$name" "$root/$name" | tee -a submitted.tsv
done
echo "Check with: bash status.sh"
