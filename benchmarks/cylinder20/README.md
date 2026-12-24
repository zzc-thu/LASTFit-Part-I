# Cylinder20 strong scaling for RK4 and GMRES on Intel 8358

## Run on the cluster

Upload just C20_2M_once.sh to MPI_tests as a binary transfer. Use Bash, GNU coreutils, tar, Slurm, flock, Python 3.6+ and the Intel MPI / ifort modules specified in env.sh. In MPI_tests run

    bash C20_2M_once.sh

The launcher checks the embedded archive and files, creates Cylinder20_2M, builds the solver and bandwidth probe once, submits the standard groups and opens the live monitor. Keep this folder in place through the end of all jobs and restarts. The separate Cylinder20_2M.tar.gz contains the same files. To use that alternative, extract the archive, enter Cylinder20_2M and run bash run.sh all. Use one copy throughout.

    bash C20_2M_once.sh watch
    bash C20_2M_once.sh status
    bash C20_2M_once.sh plot

The monitor refreshes every 10 seconds. It shows live elapsed time, step, T10 and efficiency by solver. On short terminals the other rows rotate around the reference and active rows. Ctrl+C detaches while monitoring. The status command prints all submitted groups once. The plot command requires Matplotlib 3.3+ and writes PNG and PDF figures. For offline plots copy results/median.csv and plot.py with their relative paths intact.

## Scope and scheduling

- Default all runs 83 tests in 42 Slurm jobs. RK4 has 44 runs and GMRES has 39. For a shorter first pass use bash C20_2M_once.sh first to run the 65 distinct configurations in 34 jobs. Running all afterwards adds the 18 remaining repetitions in 8 jobs. Completed and queued groups with submission receipts are skipped. Use bash C20_2M_once.sh retry GROUP for an inactive failed group. Retrying a group repeats all its steps and preserves its old attempt directory.
- Both 1×1 baselines use one active physical core on one exclusive node. They are submitted first, independently. Each node count uses an afterany chain, with the GMRES reference in its own allocation. Independent chains can overlap. All standard jobs use q_intel_share. Default submissions leave every other job alone.
- Each standard job reserves all 64 physical cores per node with the partition's default memory per CPU. On q_intel_share, adding --mem=0 to sbatch passed a dry run but failed at submission. The srun steps keep --mem=0 within the granted allocation and launch only the planned ranks.
- The launcher stops on the first rejected submission and saves the scheduler error in results/submit.log. Check squeue and results/submitted.tsv before resuming with the same command. The monitor starts automatically after successful submission. Keep using the original launcher and directory for an active run.
- Optional resources and check modes use Slurm test-only requests. They give estimates and do not enqueue jobs. The start mode selects 1 and 2 nodes. Individual modes n1, n2, n4 and n8 select one node count. Use usage for accounting and plan for group details.
- Run the commands below inside Cylinder20_2M when using run.sh directly.

## Optional HF50 priority mode

Only use this mode on the intended cluster when interruption and recomputation from the last saved step are acceptable. Replace the two arguments with the original G1 and G3 job numbers in that order. Run this command in place of all.

    bash run.sh priority G1_JOBID G3_JOBID

The launcher first submits the standard tests. It counts idle Intel nodes and the user's CPU usage against a site-specific planning limit of 2560 CPUs. It considers only HF50_G1 (2 nodes) and HF50_G3 (5 nodes) on q_intel_share, and selects the smallest eligible allocation covering the estimated shortfall for the largest pending group. Other users, reservations, account limits and scheduling priority can still delay the tests. No AMD job can be selected.

Before scancel, priority.py checks the original job, directory, restart settings, logs and every flow and shock file. It copies the HF50 executable and state into results/hf_resume, verifies checksums, adjusts remaining steps and queues a held restart with afterany dependencies on the original job and active tests. It releases that restart after the original leaves the queue. Saved steps are recorded in offset.txt. Iterations since the last checkpoint must be recomputed. Dependencies include the current batch only, including failed jobs. Later retries are separate. If validation or a scheduler command fails, inspect squeue, results/hf_resume/*/id, offset.txt and released before intervening. Release a held restart only after verifying that its original has stopped, its state is complete and there is no duplicate restart. Do not remove the original or the restart directory.

## Comparisons

Each run uses 20 steps, samples four residual components every 5 steps and times the last 10 steps separately. Both methods share one binary. The grid is 1201 × 401 × 200, with discrete GCL and LASTFIT_RK_X=2. Runs start from the analytic field. T10 measures the difference between synchronized timestamps at steps 20 and 10. Final restart files are written outside the timed loop. Allow several GiB per run for these files. Compare only within this version. The comparison holds method, preconditioning, input, step count and solver options fixed across layouts. The timing covers a fixed number of steps and cannot establish time to convergence.

- plan.tsv enumerates ranks, node counts, repetitions, mapping and estimated memory per node. The requested 1×1 baseline uses one node. The 2×2 and 4×1 cases span 1, 2 and 4 nodes. The 4×4, 16×1, 8×8 and 64×1 cases span 1, 2, 4 and 8 nodes subject to the memory limits below.
- The 16×4 sweep has three repetitions. On two nodes the same allocation runs 16+16 and 32+0 ranks per node across the two sockets. Additional layouts allow comparisons at fixed ranks per node. Host, CPU and socket are recorded inside each rank and checked against the bandwidth probe.
- The triad probe uses a warm-up and five samples. bandwidth.csv gives the median logical GB/s per host and per rank. This measures available streaming bandwidth under the placement. Solver performance can also change with cache, MPI and load imbalance.
- summary.csv and median.csv report T10, speedup T1/Tp, E10 = 100 T1/(p Tp), E4 = 400 T4/(p Tp) with a two-node 2×2 reference, allocation efficiency and a separate fixed-density comparison. E10 stays blank until the corresponding measured 1×1 time is available. It is then recomputed for completed tests. Inspect residual checks and repeat ranges before interpreting speedups. No 90% threshold is imposed on measured values.
- Only the five one-node, 64-rank GMRES runs are deferred on memory estimates. These are 8×8, 64×1 and three runs of 16×4. Both single-core baselines are included. The five deferred cases require a compatible high-memory Intel 8358 partition via HIGHMEM_PARTITION and bash run.sh highmem (320G requested by default). Estimates extrapolate from smaller runs and should be checked with sacct.

## Rebuild the distribution

Use a clean committed checkout. From the repository root run

    python3 benchmarks/cylinder20/pack.py MPI_tests
