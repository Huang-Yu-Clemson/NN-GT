# Neural Network Models for Group Testing Data

[![Award](https://img.shields.io/badge/ENAR%202026-Distinguished%20Student%20Paper%20Award-gold.svg)](https://www.enar.org/enar-distinguished-student-paper-awards)

**[Yu Huang](mailto:yhuang3@clemson.edu)**<sup>1</sup>, **[Muhammad Yaseen](mailto:myaseen@clemson.edu)**<sup>1</sup>, **[Joshua M. Tebbs](mailto:tebbs@stat.sc.edu)**<sup>2</sup>, **[Christopher R. Bilder](mailto:chris@chrisbilder.com)**<sup>3</sup>, and **[Christopher S. McMahan](mailto:mcmaha2@clemson.edu)**<sup>1</sup>

<sup>1</sup> School of Mathematical & Statistical Sciences, Clemson University, Clemson, SC 29634, USA<br>
<sup>2</sup> Department of Statistics, University of South Carolina, Columbia, SC 29208, USA<br>
<sup>3</sup> Dr. Lynn Ying-Shiang Lin Department of Statistics, Kansas State University, Manhattan, KS 66506, USA

Last updated: December 31, 2026

## Overview

Group testing is a cost-effective strategy for infectious disease screening. However, estimating individual infection probabilities from group testing data is challenging because true individual infection statuses are generally unobserved and both pooled and individual tests are subject to misclassification.

We develop a flexible neural network regression method that automatically captures nonlinear associations and complex interactions among covariates while accounting for imperfect testing. Our model-fitting strategy treats individual infection statuses as latent variables and uses an expectation-maximization (EM)-type algorithm with an exact E-step and a validation-guided training step. We also accommodate imbalanced covariate data through a weighted loss function and provide uncertainty quantification through a pool-level bootstrap procedure.

This repository contains the R and C++ code for the simulation studies described in Section 3 of the manuscript, including data generation, model fitting, bootstrap resampling, and comparisons with generalized linear models (GLMs), generalized additive models (GAMs), and Bayesian additive regression trees (BART).

| Paper | Simulation | Commands |
| --- | --- | --- |
| Section 3.1 | Generate M1, M2 and M3 datasets | `data` |
| Sections 3.1–3.2 | Fit NN, GLM-L1, GLM-L2, GAM and BART | `fit` |
| Section 3.1 | Refit NN on resampled pools for M1–M3 | `bootstrap` |
| Section 3.3 | Fit weighted and unweighted networks at three imbalance levels | `fit` |

The [reproduction guide](docs/REPRODUCIBILITY.md) describes the simulation design, random seeds, estimation methods, and benchmark sources. To change the study settings, start with [simulation/config.R](simulation/config.R).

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

Both demos use two datasets per scenario, with 400 training and 100 validation subjects each. The NN has three hidden layers of eight units, four epochs per M-step, and up to three EM iterations. Each M1–M3 dataset has three NN bootstrap refits.

- `demo` runs M1 with NN, GLM-L1, and GLM-L2.
- `demo all` runs all six scenarios. It also uses short MCMC chains for GAM and BART, with 10 knots for GAM and 10 trees for BART.

The NN and GLMs use exact enumeration in the E-step. Demo results go to `results/demo-manuscript/` and are intended for checking the installation and workflow.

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

The full study writes to `results/manuscript/`. Set `NNGT_OUTPUT_DIR` to change the parent directory for both study and demo runs. Each scenario has a `protocol.rds` file recording the settings, source file checksums, and R version. Use a fresh output directory when these change.

For example, dataset 1 under M1 uses the following files.

| Path under `results/manuscript/M1/dataset_00001/` | Contents |
| --- | --- |
| `dataset.rds` | Shared training and validation pools, prediction grid, and random number generator state |
| `NN/fit.rds`, `L1/fit.rds`, `L2/fit.rds` | Fitted parameters, EM trace, and run details for each method |
| `GAM/fit.rds`, `BART/fit.rds` | Posterior mean predictions, chain diagnostics, seeds, and convergence flag |
| `NN/predictions.csv` | Grid point ID, covariates, true infection probability (`Real_p`), and fitted probability (`pred_p`) |
| `NN/bootstrap/boot_00001.csv` | The same columns for a single NN bootstrap refit. Only predictions and grid information are saved. |

Each method has its own `predictions.csv`. All methods within a scenario use the same 500 prediction points. M4 results are grouped by imbalance level and loss function.

## Repository structure

```text
NN-GT/
├── README.md
├── docs/
│   ├── REPRODUCIBILITY.md
│   └── SLURM.md
└── simulation/
    ├── run.R
    ├── config.R
    ├── R/
    │   ├── models.R
    │   ├── generate_data.R
    │   ├── group_testing.R
    │   ├── prediction_grid.R
    │   ├── fit_NN.R
    │   ├── fit_GLM.R
    │   ├── fit_GAM.R
    │   ├── fit_BART.R
    │   ├── bootstrap.R
    │   ├── diagnostics.R
    │   └── utils.R
    ├── src/
    │   ├── group_testing.cpp
    │   └── neural_network.cpp
    ├── vendor/
    │   ├── gam/
    │   └── bart/
    └── slurm/
        └── array.sh
```

## Code map

Start with [run.R](simulation/run.R) to see how each command works. For the proposed method, follow [fit_NN.R](simulation/R/fit_NN.R) to the shared EM loop in [group_testing.R](simulation/R/group_testing.R) and the network updates in [neural_network.cpp](simulation/src/neural_network.cpp).

| Task | Source files |
| --- | --- |
| Choose a scenario and set parameters | [config.R](simulation/config.R) |
| Define the true probabilities and covariate distributions | [models.R](simulation/R/models.R) |
| Generate and reuse the training and validation datasets | [generate_data.R](simulation/R/generate_data.R) |
| Simulate Dorfman testing and run the common EM steps | [group_testing.R](simulation/R/group_testing.R) |
| Construct the prediction grid and true probabilities | [prediction_grid.R](simulation/R/prediction_grid.R) |
| Fit the neural network or GLMs | [fit_NN.R](simulation/R/fit_NN.R), [fit_GLM.R](simulation/R/fit_GLM.R) |
| Fit the Bayesian benchmarks and assess convergence | [fit_GAM.R](simulation/R/fit_GAM.R), [fit_BART.R](simulation/R/fit_BART.R), [diagnostics.R](simulation/R/diagnostics.R), [vendor](simulation/vendor/) |
| Resample pools and refit the NN | [bootstrap.R](simulation/R/bootstrap.R) |
| Compile C++ functions, validate inputs, and save results | [utils.R](simulation/R/utils.R) |
| Evaluate conditional probabilities and likelihoods, and train the NN | [group_testing.cpp](simulation/src/group_testing.cpp), [neural_network.cpp](simulation/src/neural_network.cpp) |
| Submit one dataset per Slurm array task | [array.sh](simulation/slurm/array.sh), [Slurm guide](docs/SLURM.md) |
