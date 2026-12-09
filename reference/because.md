# Run a Bayesian Structural Equation Model (Because)

Fits a Bayesian Structural Equation Model (SEM) using JAGS, NIMBLE, or
NumPyro. Supports multiscale (hierarchical) data, custom covariance
structures (phylogenetic, spatial, etc.), missing data imputation, and
d-separation global fit testing.

## Usage

``` r
because(
  equations,
  data,
  id_col = NULL,
  structure = NULL,
  engine = "jags",
  monitor = "interpretable",
  nimble_samplers = NULL,
  n.chains = NULL,
  n.iter = NULL,
  n.burnin = NULL,
  n.thin = NULL,
  adapt_delta = 0.95,
  max_treedepth = 10,
  DIC = TRUE,
  WAIC = FALSE,
  n.adapt = NULL,
  quiet = FALSE,
  verbose = FALSE,
  dsep = FALSE,
  dsep_max_obs = 10000,
  variability = NULL,
  family = NULL,
  distribution = NULL,
  latent = NULL,
  latent_method = "correlations",
  standardize_latent = TRUE,
  fix_latent = "loading",
  prior_scale_fixed = NULL,
  parallel = FALSE,
  n.cores = NULL,
  cl = NULL,
  ic_recompile = FALSE,
  random = NULL,
  levels = NULL,
  multiscale = NULL,
  hierarchy = NULL,
  link_vars = NULL,
  fix_residual_variance = NULL,
  priors = NULL,
  reuse_models = NULL,
  expand_ordered = FALSE,
  structure_multi = NULL,
  structure_levels = NULL,
  aggregate_crossscale = NULL,
  ...
)
```

## Arguments

- equations:

  A list of R formulas describing the structural model. Each formula
  represents a causal path (e.g., `Y ~ X1 + X2`). Categorical predictors
  are automatically handled.

- data:

  A data frame containing all variables. For **multiscale models**, this
  must be a named list of data frames (one per scale/level).

- id_col:

  Character string for the column identifying units (e.g. species
  names).

- structure:

  Optional covariance structure (e.g., a phylogenetic tree or spatial
  matrix) for modeling correlated residuals.

- engine:

  Bayesian backend: `"jags"` (default), `"nimble"`, or `"numpyro"`. The
  default priors differ between engines: for example, the residual SD of
  a Gaussian response has a `Uniform(0, 100)` prior with JAGS and NIMBLE
  and a `HalfNormal(2)` prior with NumPyro. See
  [`vignette("07_custom_priors", package = "because")`](https://because-pkg.github.io/articles/07_custom_priors.md)
  for all defaults.

- monitor:

  Monitoring mode (e.g. "interpretable", "all", or "minimal").

- nimble_samplers:

  Optional named list of user-specified samplers for NIMBLE.

- n.chains:

  Number of independent MCMC chains (default = 3).

- n.iter:

  Total MCMC iterations per chain (default = 12500 for
  `"jags"`/`"nimble"`, 2000 for `"numpyro"`).

- n.burnin:

  Number of burn-in/warmup iterations (default = 20% of `n.iter` for
  `"jags"`/`"nimble"`, 50% of `n.iter` for `"numpyro"`).

- n.thin:

  Thinning interval for MCMC chains (default = 10 for
  `"jags"`/`"nimble"`, 1 for `"numpyro"`).

- adapt_delta:

  Target acceptance probability for the NUTS sampler (NumPyro only,
  default = 0.95). Increase towards 1 (e.g., `0.99`) for complex
  posteriors with funnel geometry or many competing variance components.
  Higher values slow sampling but improve mixing.

- max_treedepth:

  Maximum tree depth for the NUTS sampler (NumPyro only, default = 10).
  Increase to 12 or 14 if you see many divergent transitions or very low
  n.eff.

- DIC:

  Logical; if `TRUE`, calculates the Deviance Information Criterion
  (JAGS only).

- WAIC:

  Logical; if `TRUE`, calculates the Watanabe-Akaike Information
  Criterion.

- n.adapt:

  Number of iterations for the adaptation phase.

- quiet:

  Logical; if `TRUE`, suppresses status messages and progress bars.

- verbose:

  Logical; if `TRUE`, prints detailed debugging information.

- dsep:

  Logical; if `TRUE`, performs d-separation tests to evaluate the global
  fit of the DAG against the data. Highly recommended for causal
  validation.

- dsep_max_obs:

  (Diagnostic Optimization) Maximum number of observations used for any
  single d-separation test (default = 10,000). For massive datasets,
  this provides a significant speedup without losing structural
  diagnostic power. Set to `Inf` to disable subsampling.

- variability:

  Optional named character vector specifying the type of residual
  variance (e.g., "fixed", "random").

- family:

  A named character vector specifying the distribution for each response
  (e.g., `c(Y = "poisson", M = "gaussian")`). Supports "gaussian"
  (default), "poisson", "binomial", "bernoulli", "ordinal",
  "multinomial", "negbinomial", "zip", and "zinb".

- distribution:

  Alias for `family` (deprecated).

- latent:

  Optional character vector of latent (unmeasured) variables.

- latent_method:

  Method for handling latent variables ("correlations" for MAG or
  "explicit").

- standardize_latent:

  Logical; if `TRUE`, standardizes latent variables to unit variance.

- fix_latent:

  How to fix the scale of latent variables ("loading" or "variance").

- prior_scale_fixed:

  Numeric; NumPyro engine only. Standard deviation of the normal priors
  on intercepts and slopes. If `NULL` (default), 2.5 for Gaussian and
  negative binomial responses and 1 for other families. Ignored by JAGS
  and NIMBLE, whose defaults can be changed with `priors`.

- parallel:

  Logical; if `TRUE`, runs MCMC chains in parallel across CPU cores.
  Automatically set to `TRUE` if `n.cores > 1` is explicitly specified
  by the user.

- n.cores:

  Number of CPU cores for parallel execution. When omitted,
  automatically detects allocated cores from HPC scheduler variables
  (`SLURM_CPUS_PER_TASK`, `PBS_NP`, `NSLOTS`, `LSB_DJOB_NUMPROC`, Linux
  cgroups) before falling back to `detectCores() - 1`. For `multiPhylo`
  ensembles in NumPyro, up to `n.cores` chains across multiple trees are
  executed simultaneously in parallel waves.

- cl:

  Optional pre-existing cluster for parallel execution.

- ic_recompile:

  Logical; if `TRUE`, recompiles the model for DIC/WAIC calculation.

- random:

  Optional formula for **global random intercepts** (e.g., `~(1|Site)`).
  Deprecated in favor of inline specification: `Y ~ X + (1|Site)`.

- levels:

  (Hierarchical) Optional named list mapping variables to their home
  levels. If omitted, `because` will attempt to auto-detect levels based
  on column availability.

- multiscale:

  (Multiscale/Hierarchical) A string defining the nesting structure
  (e.g., `"site > individual"`). Semicolons separate parallel branches
  (e.g., `"site > obs; species > obs"`). Formerly called `hierarchy`.

- hierarchy:

  Alias for `multiscale` (deprecated).

- link_vars:

  (Hierarchical) A named character vector specifying the columns used to
  link data frames across levels (e.g., `c(site = "SiteID")`).

- fix_residual_variance:

  Optional named vector fixing residual variances to known values.

- priors:

  Optional list of custom priors for model parameters. Supported for
  `engine = "jags"` and `engine = "nimble"` only; supplying `priors`
  with `engine = "numpyro"` is an error.

- reuse_models:

  Optional list of previously fitted models to speed up d-separation
  tests.

- expand_ordered:

  Logical; if `TRUE`, expands ordered factors using monotonic effects.

- structure_multi:

  Logical; if `TRUE`, handles multiple covariance structures.

- structure_levels:

  Mapping of variables to covariance structure levels.

- aggregate_crossscale:

  Optional. Set to `"all"` to aggregate all cross-scale d-sep tests
  (evaluating coarse-scale conditional independencies by aggregating
  fine-scale data via group means), or provide a numeric vector
  specifying specific test indices to aggregate. By default, paths
  between a fine-scale and coarse-scale variable are flattened with
  hierarchical random effects instead.

- ...:

  Additional arguments passed to structure preparation methods (e.g.,
  for `multiPhylo` phylogenetic structures in `because.phybase`:
  `tree_method = "ensemble"` (the default) or `"dcat"`, where `n.chains`
  sets the number of independent MCMC chains run per tree).

## Value

An object of class `"because"` containing:

- samples:

  MCMC samples (mcmc.list).

- parameter_map:

  Data frame mapping parameter names to model variables.

- model:

  Model code (BUGS string for JAGS/NIMBLE, or Python code for NumPyro).

- summary:

  Summary of posterior samples.

- dsep_results:

  List of d-separation test results (if dsep=TRUE).

- DIC:

  Deviance Information Criterion (if DIC=TRUE).

- WAIC:

  Watanabe-Akaike Information Criterion (if WAIC=TRUE).

## Checkpoints (NumPyro engine)

A checkpoint is a copy of the posterior draws saved to disk partway
through a fit. If something fails after the file is written (for
example, running out of memory during WAIC, or while large `multiPhylo`
ensemble results are passed from Python to R), the draws can be loaded
from the file instead of re-running the MCMC. A checkpoint only helps
with failures after its file is written: a failure during sampling still
loses the run.

Checkpoints are off by default. Turn them on with
`options(because.checkpoint = TRUE)` before calling `because()` with
`engine = "numpyro"`. Each fit then writes two files:

- a `.npz` file, written by `because_py` right after sampling, before
  WAIC is calculated and before the draws are passed to R (`because_py`
  1.0.1 writes it after WAIC). Load it in Python with `numpy.load()`.

- an `.rds` file with the draws as an `mcmc.list`, written once they are
  in R, before the summaries and convergence diagnostics are computed.
  Load it with [`readRDS()`](https://rdrr.io/r/base/readRDS.html).

Each fit writes to new files in a temporary folder, never to the working
directory. Unless `quiet = TRUE`, a message gives each file's path. R
deletes its temporary folder when the session ends, so copy the `.rds`
file elsewhere to keep it. The `.npz` file goes to the system temporary
folder, which the operating system cleans up from time to time.
Checkpoints hold only the posterior draws, not a full `because` object;
to keep a finished fit, use `saveRDS(fit, "my_fit.rds")`.

## Examples

``` r
if (FALSE) { # \dontrun{
# 1. Simple Path Model
df <- data.frame(Y = rnorm(100), M = rnorm(100), X = rnorm(100))
eqs <- list(M ~ X, Y ~ M + X)
fit <- because(eqs, data = df, dsep = TRUE)
summary(fit)

# 2. Multiscale Model (Auto-detection)
# Suppose we have year-level data and individual-level data
year_df <- data.frame(Year = 1:5, Temp = rnorm(5))
ind_df  <- data.frame(Year = rep(1:5, each=10), Mass = rnorm(50))
data_list <- list(yr = year_df, ind = ind_df)

# Mass depends on Temp (cross-scale link via Year)
fit_h <- because(
  equations  = list(Mass ~ Temp),
  data       = data_list,
  multiscale = "yr > ind",
  link_vars  = c(yr = "Year")
)

# 3. Random Intercepts (lme4-style)
# Note: Grouping variables (Site) must be in the data
df$Site <- rep(1:10, each=10)
fit_re <- because(list(Y ~ X + (1|Site)), data = df)
} # }
```
