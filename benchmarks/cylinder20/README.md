# Cylinder20 strong scaling on Intel 8358

Use a clean committed checkout. Supply the existing Cylinder20 plane.bin and plane.json in INPUT. The grid is 1201 × 401 × 200, with GCL enabled. The input plane is checked against a fixed SHA-256. Run from the repository root.

    python3 benchmarks/cylinder20/pack.py INPUT MPI_tests

Upload Cylinder20_3M.tar.gz to MPI_tests on the cluster. Use bash, Slurm, flock, Python 3.6+ and the Intel MPI / ifort modules in env.sh. Run the following in MPI_tests.

    tar -xzf Cylinder20_3M.tar.gz
    cd Cylinder20_3M
    bash run.sh resources
    bash run.sh check
    bash run.sh all

The resources and check commands use Slurm test-only requests. The all command builds the two binaries once, submits the standard 1, 2, 4 and 8 node groups, then monitors them. For limited resources use start (1 and 2 nodes) or n1, n2, n4, n8 separately. Each node count uses its own afterany chain so a failed group cannot suppress later groups. Independent chains can overlap if resources allow. Existing receipts are skipped on resubmission. For an inactive failed group use bash run.sh retry GROUP. Old attempt directories are preserved and the report switches to the new attempt.

Use bash run.sh watch to reconnect, status to refresh once, usage for Slurm accounting and plot for figures (Matplotlib 3.3+). Ctrl+C during monitoring leaves queued and running jobs alone. The monitor covers every submitted group in this experiment. Keep previous versions separate. Copy results/median.csv and plot.py with the same relative paths to plot offline. Keep the whole working directory in place until all jobs and any restarts have finished.

## Optional HF50 priority mode

Only use this mode on the intended cluster when interruption and recomputation from the last saved step are acceptable. Replace the two arguments with the original G1 and G3 job numbers in that order. Run this command in place of all.

    bash run.sh priority G1_JOBID G3_JOBID

The launcher first submits the standard tests. It counts idle Intel nodes and the user's CPU usage against a site-specific planning limit of 2560 CPUs. It considers only HF50_G1 (2 nodes) and HF50_G3 (5 nodes) on q_intel_share, and selects the smallest eligible allocation covering the estimated shortfall for the largest pending group. Other users, reservations, account limits and scheduling priority can still delay the tests. No AMD job can be selected.

Before scancel, priority.py checks the original job, directory, restart settings, logs and every flow and shock file. It copies the HF50 executable and state into results/hf_resume, verifies checksums, adjusts remaining steps and queues a held restart with afterany dependencies on the original job and active tests. It releases that restart after the original leaves the queue. Saved steps are recorded in offset.txt. Iterations since the last checkpoint must be recomputed. Dependencies include the current batch only, including failed jobs. Later retries are separate. If validation or a scheduler command fails, inspect squeue, results/hf_resume/*/id, offset.txt and released before intervening. Release a held restart only after verifying that its original has stopped, its state is complete and there is no duplicate restart. Do not remove the original or the restart directory.

## Comparisons

Each run uses 20 steps, samples four residual components every 5 steps and times the last 10 steps separately. All methods share one binary. The comparison holds method, preconditioning, input, step count and solver options fixed across layouts. The timing covers a fixed number of steps and cannot establish time to convergence.

- plan.tsv enumerates ranks, node counts, repetitions, mapping and estimated memory per node. The requested 1×1 baseline uses one node. The 2×2 and 4×1 cases span 1, 2 and 4 nodes. The 4×4, 16×1, 8×8 and 64×1 cases span 1, 2, 4 and 8 nodes.
- The 16×4 sweep has three repetitions. On two nodes the same allocation runs 16+16 and 32+0 ranks per socket. Additional layouts allow comparisons at fixed ranks per node. Host, CPU and socket are recorded inside each rank and checked against the bandwidth probe.
- The triad probe uses a warm-up and five samples. bandwidth.csv gives the median logical GB/s per host and per rank. This measures available streaming bandwidth under the placement. Solver performance can also change with cache, MPI and load imbalance.
- summary.csv and median.csv report T10, speedup T1/Tp, E10 = 100 T1/(p Tp), E4 = 400 T4/(p Tp) with a two-node 2×2 reference, allocation efficiency and a separate fixed-density comparison. Missing references stay blank. Inspect residual checks and repeat ranges before interpreting speedups. No 90% threshold is imposed on measured values.
- One-node DPLUR and one-node 64-rank GMRES are excluded from standard submissions on memory estimates. They remain in the plan for an optional matching Intel 8358 high-memory partition via HIGHMEM_PARTITION and bash run.sh highmem (420G requested by default). Do not substitute a different CPU for a missing single-rank reference. Memory estimates extrapolate from smaller runs and should be checked with sacct.
