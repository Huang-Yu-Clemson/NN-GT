# Neural Network Models for Group Testing Data

Simulation code for Section 3 of *Neural Network Models for Group Testing Data*.
The scripts generate synthetic Dorfman testing data, fit the regression
models and save predicted infection probabilities on a common grid.
The repository contains only source code and documentation.

| Paper | Simulation | Commands |
| --- | --- | --- |
| Section 3.1 | Generate M1, M2 and M3 datasets | `data` |
| Sections 3.1–3.2 | Fit NN, GLM-L1, GLM-L2, GAM and BART | `fit` |
| Section 3.1 | Refit NN on resampled pools for M1–M3 | `bootstrap` |
| Section 3.3 | Fit weighted and unweighted networks at three imbalance levels | `fit` |

The default `manuscript` profile implements the revised method. Use
`NNGT_PROFILE=snapshot` to compare the archived implementation choices.
**These settings can give different estimates.** See the
[reproduction guide](docs/REPRODUCIBILITY.md) for the differences,
simulation design, random seeds and method credits.

## Quick start

Use R with a C++14 compiler and the development tools required by Rcpp.
On Windows, use the Rtools release matching your R version. Run the commands
below from the repository root. In R, install the packages for the parts you need.

```r
# NN, L1, L2 and both M4 fits
install.packages(c("Rcpp", "RcppArmadillo"))

# Additional packages for GAM and BART
install.packages(c("coda", "msm", "mvtnorm", "ltsa", "geoR", "Matrix", "dbarts"))
```

A small example needs only Rcpp and RcppArmadillo.

```sh
Rscript --vanilla simulation/run.R check NN
Rscript --vanilla simulation/run.R demo
```

To run all five methods, both M4 losses and the NN bootstrap, run the
following commands after installing the additional packages.

```sh
Rscript --vanilla simulation/run.R check all
Rscript --vanilla simulation/run.R demo all
```

The demo uses two datasets, 400 training and 100 validation observations, three bootstrap replicates, and a reduced number of training epochs. In the default `manuscript` profile, the NN and GLM implementations use exact enumeration in the E-step. The extended demo (`demo all`) additionally uses shortened MCMC chains for the GAM and BART benchmarks. Demo outputs are saved in `results/demo-manuscript/` and are intended solely for verifying the installation and workflow.

## Run the study

Each command below uses **one full-size dataset**. Dataset IDs range from 1
to 500. A fit automatically generates the shared dataset when needed. Use the
optional `data` command to check the input before fitting.

```sh
Rscript --vanilla simulation/run.R data M1 1
Rscript --vanilla simulation/run.R fit M1 NN 1
Rscript --vanilla simulation/run.R fit M1 L1 1
Rscript --vanilla simulation/run.R fit M1 L2 1
Rscript --vanilla simulation/run.R fit M1 GAM 1
Rscript --vanilla simulation/run.R fit M1 BART 1
Rscript --vanilla simulation/run.R bootstrap M1 1 1 100
Rscript --vanilla simulation/run.R fit M4-moderate weighted 1
Rscript --vanilla simulation/run.R fit M4-moderate unweighted 1
```

| Scenario | Methods | NN bootstrap |
| --- | --- | --- |
| `M1`, `M2`, `M3` | `NN`, `L1`, `L2`, `GAM`, `BART` | 1–100 per dataset |
| `M4-balanced`, `M4-moderate`, `M4-extreme` | `weighted`, `unweighted` | None |

For the full study, repeat across all dataset IDs and scenarios. The
[Slurm guide](docs/SLURM.md) gives array commands and examples for Palmetto.
A bootstrap command accepts an inclusive range. For example,
`bootstrap M2 7 21 30` fits replicates 21–30 of dataset 7 under M2.

## Simulation outputs

By default, the full run writes to `results/manuscript/`. Set
`NNGT_OUTPUT_DIR` to a shared absolute path to change the results root.
Reusing a completed fit verifies its predictions. Changing the simulation
code, configuration or R version requires a fresh results root.

| Generated path under a profile | Contents |
| --- | --- |
| `M1/dataset_00001/dataset.rds` | Shared simulated training and validation pools, grid and RNG state |
| `M1/dataset_00001/NN/fit.rds` | Original model and EM trace. Bayesian fits store posterior means and diagnostics |
| `M1/dataset_00001/NN/predictions.csv` | Point ID, covariates, `Real_p` and original `pred_p` |
| `M1/dataset_00001/NN/bootstrap/boot_00001.csv` | Same prediction columns, one NN refit per file, no bootstrap weights |

## Code map

- [simulation/run.R](simulation/run.R) dispatches commands. Run it without arguments for help.
- [simulation/R/config.R](simulation/R/config.R) defines sample sizes, tuning parameters and profiles.
- [simulation/R](simulation/R/) contains the design, EM, pool resampling, benchmark adapters and result handling.
- [simulation/src](simulation/src/) contains the compiled likelihood, posterior and NN code.
- [simulation/vendor](simulation/vendor/) contains the group-testing benchmark source used by the adapters.
- [simulation/slurm/array.sh](simulation/slurm/array.sh) runs one dataset per array element.
