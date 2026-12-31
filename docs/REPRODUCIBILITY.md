# Reproducing the simulation study

Last updated: December 31, 2026

## Workflow

Run the commands in the [README](../README.md) from the repository root.
All datasets are generated from seeds. The study settings are defined in [config.R](../simulation/config.R).

1. `data` calls `load_dataset()` in [generate_data.R](../simulation/R/generate_data.R).
   If the dataset is missing, `generate_dataset()` builds both partitions
   and saves the prediction grid and random number generator state with them.
2. `fit` loads the same dataset, runs the requested estimator, and saves
   its fit and prediction table. The command can also generate the dataset.
3. `bootstrap` draws new samples of training and validation pools and calls
   the same `fit_nn()` function for each replicate. It can run independently
   of `fit`. M4 compares two loss functions without bootstrap refits.

Each scenario records the settings, source checksums, and R version in
`protocol.rds`. Rerunning a command checks existing prediction tables and
fills in missing outputs. A new results directory is required after source
or setting changes. R versions, compilers, and linear algebra libraries can
affect numerical results.

## Data generation

Each scenario uses 500 datasets. Within a dataset, 20,000 training and 5,000
validation subjects are generated in separate blocks so an entire master pool
always belongs to a single partition. Nonoverlapping pools have four members.
Positive pools receive four individual retests. Pooled and individual
sensitivities are 0.95 and 0.98. Specificities are 0.98 and 0.99.

For M1–M3, X1 is uniform on (-pi/2, pi/2) and X2, X3, X4 are independent
Bernoulli(0.5) variables. The log odds are

```text
M1   -3.5 + 0.5 X1 + 0.25 X2 + 0.75 X3 + X4
M2   -2.5 + 0.6 X1 (-1.25 + 0.5 X2 + X3 + 2 X4)
M3   -2.5 + sin(1.5 X1) (-1.5 + 0.75 X2 + X3 + 1.75 X4)
M4   -4 + 3 sin(pi X1 / 100 + pi / 4)
```

The M4 study uses a single covariate. The low-range proportions for the
balanced, moderate and extreme scenarios are 0.2, 0.02 and 0.002. Within
each partition, the simulation fixes the number of draws on
(0, 20) at `round(delta * n)`, draws the rest on (20, 100), rounds values
to integers and shuffles them. This rounding produces ties for the
inverse-frequency weights. The weighted gradient uses reciprocal training
counts normalized to mean one. Both losses use the same sample and initial
random state.

[Prediction grids](../simulation/R/prediction_grid.R) have 500 rows.
For M1–M3, X1 spans [-pi/2, pi/2] in equal steps and the rows cycle through
the eight binary combinations of X2–X4, with X2 changing fastest.
For M4, X1 spans [0, 100] in equal steps. Each table includes `test_id`,
the covariates, `Real_p`, and `pred_p`. Rows with the same `test_id` within
a scenario represent the same covariates across methods, datasets, and refits.

## Neural networks and GLMs

[fit_NN.R](../simulation/R/fit_NN.R) and [fit_GLM.R](../simulation/R/fit_GLM.R)
supply their own M-step and prediction functions to `fit_em()` in
[group_testing.R](../simulation/R/group_testing.R). The E-step enumerates
all 16 possible infection configurations of each four-person master pool.
The likelihood includes the pooled test and any individual retests.

The NN always considers the starting parameters at epoch zero. Later epochs
are eligible only when the unweighted training objective H strictly improves
over epoch zero, including when training uses a weighted gradient. The
eligible epoch with the highest validation log-likelihood supplies the
parameters for the next EM iteration. Ties retain the earliest eligible epoch.

GLM-L1 uses an intercept and four main effects. GLM-L2 adds all six pairwise
interactions. Both GLMs use logistic regression with the conditional
infection probabilities as targets in the M-step.

The NN has three ReLU hidden layers of 50 units and one sigmoid output.
Biases start at zero. The first weight matrix uses variance 1/50 and
subsequent matrices use 2 divided by the preceding layer width. The
full-batch learning rate is 0.01, with 2,000 epochs per M-step for M1–M3
and 20,000 for M4. The EM stopping criterion uses the absolute relative
change in the observed training log-likelihood with tolerance 1e-5. NN
predictions use the final EM iterate. GLM fits retain the iterate with the
highest training likelihood. All methods fit the same training pools.
Only the NN uses the validation pools for epoch selection.

## Random seeds and pool-level bootstrap

- The Mersenne-Twister seed for generating dataset `d` is `d`. Original NN
  weights use the RNG state saved immediately after dataset generation.
- In M1–M3 a single initial probability is drawn from Uniform(0.01, 0.15)
  using seed `600000 + d` and reused within the dataset. M4 starts at 0.05.
- A replicate `b` uses L'Ecuyer-CMRG seed `500 * (d - 1) + b`. The study
  uses `b = 1,...,100` for each dataset.
- Each bootstrap draw samples whole master pools with replacement separately
  within training and validation. All retests follow their pool. Repeated
  pools receive new individual and assay IDs. A separate random stream
  initializes fresh NN weights for each refit.
- Each refit saves predicted probabilities together with the point identifiers,
  covariates and true infection probabilities. The bootstrap files contain
  no model parameters.

## Flexible benchmarks and source credits

**GAM** follows Liu, McMahan, Tebbs, Gallagher and Bilder, *Generalized
additive regression for group testing data*. The Gaussian predictive process
uses a single smooth on X1 with 100 knots, an intercept and linear effects
for X2–X4. Two chains each discard 3,000 iterations and keep 1,500 draws
with thinning interval five. The [GAM wrapper](../simulation/R/fit_GAM.R)
evaluates the supplied grid, handles known assay accuracy and uses a sparse
design for repeated X1 values. The supplied predictive draw rule is retained.

**BART** follows St. Ville, McMahan, Bible, Tebbs and Bilder, *Bayesian
Additive Regression Trees for Group Testing Data*. Two 200-tree chains each
run for 6,000 iterations, retaining the final 3,000. The
[local BART source](../simulation/vendor/bart/) uses the supplied latent
status updates. The [BART wrapper](../simulation/R/fit_BART.R) loads C++
routines relative to the project directory. Both benchmarks use the known
assay accuracies and average posterior predictions across chains.

BART seed offsets for M1–M3 are 3500000, 3300000 and 3100000. GAM offsets are
3600000, 3400000 and 3200000. Add `100 * dataset_id + chain_id` to the offset.
Both methods predict at all 500 grid points. For convergence diagnostics,
[diagnostics.R](../simulation/R/diagnostics.R) selects 12 distinct points
from the grid using the 2nd, 50th, and 98th percentile ranks of each covariate
and of the sum of standardized covariates. The maximum R-hat point estimate
must be at most 1.05 and the minimum per-chain effective sample size must
be at least 50. The corresponding limits for GAM parameters are 1.10 and 20.
Each Bayesian `fit.rds` retains the chain diagnostics and a `converged` flag.
Short demo chains are designed for software checks and cannot establish
convergence. The supplied third-party files retain their authorship and
any applicable original terms. No new license is assigned to those sources.
