#!/bin/bash
# Load the same compiler and MPI libraries at build and run time.
set -eo pipefail
set +u
if ! type module >/dev/null 2>&1; then
    for f in /etc/profile.d/modules.sh /etc/profile.d/lmod.sh /usr/share/Modules/init/bash; do
        if [[ -r $f ]]; then source "$f"; break; fi
    done
fi
module purge
module load amd/gcc_compiler/11.3.0
module load "${LASTFIT_INTEL_MODULE:-amd/intel_compiler/2024u1}"
set -u
ulimit -s unlimited
export LC_ALL=C OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE MKL_NUM_THREADS=1 MKL_DYNAMIC=FALSE I_MPI_PIN=0
unset LASTFIT_SYNC_TIMING LASTFIT_STEADY_RESUME LASTFIT_CHECKPOINT_ONLY
if ! srun --mpi=list 2>&1 | grep -E '^[[:space:]]*pmi2[[:space:]]*$' >/dev/null; then
    echo 'Slurm PMI2 is required' >&2; exit 2
fi
if [[ -z ${I_MPI_PMI_LIBRARY:-} ]]; then
    prefix=$(dirname "$(dirname "$(readlink -f "$(command -v srun)")")")
    for lib in "$prefix"/{lib,lib64,lib/slurm,lib64/slurm,lib/x86_64-linux-gnu}/libpmi2.so{,.0}; do
        if [[ -r $lib ]]; then I_MPI_PMI_LIBRARY=$lib; break; fi
    done
fi
if [[ ${I_MPI_PMI_LIBRARY:-} != /* || ! -r ${I_MPI_PMI_LIBRARY:-} ]]; then
    echo 'Set I_MPI_PMI_LIBRARY to the absolute path of the Slurm libpmi2.so' >&2; exit 2
fi
export I_MPI_PMI_LIBRARY

export LASTFIT_GCL=1 LASTFIT_RK_X=2
