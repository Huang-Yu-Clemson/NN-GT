# Reproducing the simulation study

## Which settings to use

`manuscript` is the default. It implements the revised description in
Sections 2 and 3. The `snapshot` option retains the earlier simulation
choices listed below for comparison. Both generate data directly from
seeds. No saved input from a particular cluster is needed.

| Component | `manuscript` | `snapshot` |
| --- | --- | --- |
| NN epoch selection | Keep epoch zero eligible. Admit updates only if unweighted H strictly improves over epoch zero. Maximize validation log-likelihood over these candidates | Maximize validation log-likelihood over epoch zero and all updates |
| M4 E-step | Exact enumeration | 5,000 Gibbs sweeps per EM iteration, averaged as in the imbalance scripts |
| M4 prediction grid | 500 locations for each fit | 5,000 for unweighted moderate and extreme imbalance, 500 otherwise |

Both profiles fit GLM-L2 with four main effects and all six pairwise
interactions. The intercept is fitted separately. Earlier full-interaction
fits used a different design and require refitting for this specification.

The comparison profile preserves these settings in a shared implementation.
The simulation scripts and input generation have been reorganized. It is
not a guarantee of bitwise agreement across R versions, compiler settings or
linear algebra libraries. The two profiles save predictions in separate directories.

```sh
# Bash. The profile is part of the output path.
NNGT_PROFILE=snapshot Rscript --vanilla simulation/run.R demo
```

In PowerShell, set `$env:NNGT_PROFILE = "snapshot"` before running Rscript.
Set it back to `"manuscript"` to use the default.

## Data generation and fitting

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
M4   -4 + 3 sin(pi X / 100 + pi / 4)
```

The M4 study uses a single covariate. The low-range proportions for the
balanced, moderate and extreme scenarios are 0.2, 0.02 and 0.002. Within
each partition, the original simulation code fixes the number of draws on
(0, 20) at `round(delta * n)`, draws the rest on (20, 100), rounds values
to integers and shuffles them. This rounding produces ties for the
inverse-frequency weights. The weighted gradient uses reciprocal training
counts normalized to mean one. Both losses use the same sample and initial
random state. The exploratory continuous-X2 experiment is outside the
paper's M4 design and is excluded.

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
- A replicate `b` uses L'Ecuyer-CMRG seed `500 * (d - 1) + b`. The stride
  retains the original seed mapping. The study uses `b = 1,...,100`.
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
with thinning interval five. The [local adapter](../simulation/vendor/gam/)
evaluates the supplied grid, handles known assay accuracy and uses a sparse
design for repeated X1 values. The supplied predictive draw rule is retained.

**BART** follows St. Ville, McMahan, Bible, Tebbs and Bilder, *Bayesian
Additive Regression Trees for Group Testing Data*. Two 200-tree chains each
run for 6,000 iterations, retaining the final 3,000. The
[local BART source](../simulation/vendor/bart/) uses the supplied latent
status updates. The wrapper loads C++ routines relative to the project
instead of changing the working directory. Both benchmarks use the known
assay accuracies and average posterior predictions across chains.

BART seed offsets for M1–M3 are 3500000, 3300000 and 3100000. GAM offsets are
3600000, 3400000 and 3200000. Add `100 * dataset_id + chain_id` to the offset.
Predictive diagnostics use a maximum R-hat of 1.05 and a minimum per-chain
effective sample size of 50. GAM parameter thresholds are 1.10 and 20.
Each Bayesian `fit.rds` retains the chain diagnostics and a `converged` flag.
Short demo chains are designed for software checks and cannot establish
convergence. The supplied third-party files retain their authorship and
any applicable original terms. No new license is assigned to those sources.
