# Running on Slurm

Last updated: December 31, 2026

Submit from the repository root on a shared filesystem. The array index
is the dataset ID. Each task runs one R process. Load the compiler and R
modules available on your cluster and install the packages in the
[README](../README.md) in that R environment. The example uses GCC and R on Palmetto.

```sh
module load gcc/12.3.0
module load r/4.4.0
export NNGT_OUTPUT_DIR="$PWD/results"
Rscript --vanilla simulation/run.R check all
```

Use the same source files, settings, R version, and output directory for each stage.
Pass any locally required account or partition options directly to `sbatch`.
The script contains no account, username, fixed node list or private path.

## Check one array task

```sh
sbatch --array=1 simulation/slurm/array.sh data M1
```

After it completes, inspect the Slurm log and
`$NNGT_OUTPUT_DIR/manuscript/M1/dataset_00001/dataset.rds`.
Fitting and bootstrap jobs also generate missing datasets automatically.

## Original fits

Each of the following commands submits an array of 500 dataset IDs. The
example allows up to 500 concurrent tasks per array. Adjust the resource
requests and limits to the allocation. Submit the required methods for each
of M1, M2 and M3. The example shows M1.

```sh
sbatch --array=1-500%500 simulation/slurm/array.sh fit M1 NN
sbatch --array=1-500%500 simulation/slurm/array.sh fit M1 L1
sbatch --array=1-500%500 simulation/slurm/array.sh fit M1 L2
sbatch --array=1-500%500 --mem=8G simulation/slurm/array.sh fit M1 GAM
sbatch --array=1-500%500 --mem=12G simulation/slurm/array.sh fit M1 BART
```

For M4, run each loss for `M4-balanced`, `M4-moderate` and `M4-extreme`.

```sh
sbatch --array=1-500%500 simulation/slurm/array.sh fit M4-balanced unweighted
sbatch --array=1-500%500 simulation/slurm/array.sh fit M4-balanced weighted
```

## NN bootstrap

Each array element processes one dataset and runs the selected replicates
sequentially. Start with a small range to estimate wall time. Increase or
decrease the range to fit the queue limit. For each model, cover 1 through
100 exactly once. These examples cover the first ten replicates of M1.

```sh
sbatch --array=1-500%500 simulation/slurm/array.sh bootstrap M1 1 5
sbatch --array=1-500%500 simulation/slurm/array.sh bootstrap M1 6 10
```

To resume a failed range, repeat the command for the affected IDs. For
example, to retry datasets 7 and 21 for replicates 1–5, use

```sh
sbatch --array=7,21 simulation/slurm/array.sh bootstrap M1 1 5
```

Completed prediction files are checked and skipped. Use a separate output
root if the simulation code or settings change. Each replicate starts with
fresh NN weights and can run independently of the original fit. The jobs
write one prediction file per replicate under the dataset's `NN/bootstrap/` directory.
