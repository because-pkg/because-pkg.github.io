# Custom Priors and Mechanistic Constraints

## Introduction

One of the strengths of Bayesian modeling is the ability to incorporate
prior knowledge into your analysis. In the `because` package, we
generally use “uninformative” or weakly informative priors by default to
let the data speak for itself. However, there are many cases where you
might want to inject specific information:

1.  **Mechanistic Knowledge**: You know a parameter (like a growth rate)
    must be positive or lies within a biologically feasible range.
2.  **Previous Studies**: You have estimates from a previous
    meta-analysis or experiment that you want to use as a starting
    point.
3.  **Measurement Error**: You know the measurement error of an
    instrument and want to fix or constrain the residual variance.

This vignette demonstrates how to use the `priors` argument in
[`because()`](https://because-pkg.github.io/reference/because.md) to
override default priors and inject your own mechanistic constraints.

## Example 1: Comparing Default and Custom Priors

For this example, let’s simulate **Absolute Growth Rate** in **grams per
day (g/day)** for hypothetical juvenile birds responding to ambient
temperature.

``` r

library(because)

set.seed(42)
N <- 30
# Ambient temperature in Celsius (Mean 20C)
Temp_Raw <- rnorm(N, mean = 20, sd = 5)

# Center it so '0' represents the mean (20C).
# This ensures the intercept represents growth at average conditions,
# rather than at 0°C (where the bird would be frozen solid!).
Temp_Centered <- Temp_Raw - 20

# True relationship:
# Baseline growth at mean temp is 10 g/day.
# Every degree of warming above mean adds 0.5 g/day.
Growth_g_day <- 0.5 * Temp_Centered + 10 + rnorm(N, sd = 2)

df <- data.frame(Temp_Centered, Growth_g_day)
```

### Default Model

Let’s fit a standard model first. By default, `because` assigns **weakly
informative** Gaussian priors (`dnorm(0, 0.01)`) to the intercepts
(`alpha`) and slopes (`beta`) of Gaussian responses. This corresponds to
a Standard Deviation of 10. Responses with a link function (Poisson,
binomial, negative binomial, ordinal, …) get `dnorm(0, 1)` (SD = 1)
instead, because their coefficients are on the log or logit scale. These
anchors are broad enough to be uninformative for scientific data while
preventing the numerical instability and convergence failure (Rhat \>
1.1) often seen with extremely “flat” priors in complex hierarchical
models.

For Gaussian response variables, the **residual standard deviation**
gets a half-uniform prior: `sigma ~ dunif(0, 100)`, from which the
precision is derived as `tau <- 1 / (sigma * sigma)`.

> **Important Note on Variable Scaling & Prior Truncation:**  
> These default priors are designed under the standard convention in
> structural equation modeling that **continuous variables are
> standardized (mean = 0, SD = 1)** prior to fitting, ensuring that path
> coefficients represent comparable standardized effect sizes.
>
> - **On standardized data** (\text{SD} \approx 1), an upper ceiling of
>   100 on standard deviations is 100 times larger than the data
>   variance, making it completely flat and non-informative.
> - **On unstandardized data** with large variances (e.g., body mass in
>   grams, \text{SD} \> 20), an upper bound of 100 could inadvertently
>   truncate the posterior.
>
> To safeguard against this, `because` automatically inspects empirical
> variances and issues an informative diagnostic warning if large
> unstandardized continuous variables are passed without custom priors.
> When working with unstandardized data, you should either standardize
> your variables (e.g., using
> [`scale()`](https://rdrr.io/r/base/scale.html)) or supply
> scale-adapted custom priors (e.g.,
> `sigma_Growth_g_day_res = "dunif(0, 500)"`).

``` r

fit_default <- because(
    equations = list(Growth_g_day ~ Temp_Centered),
    data = df
)

summary(fit_default)
```

### Custom Prior Model

Now, suppose we have strong prior knowledge from scaling theory or
previous literature: 1. **Intercept (Alpha)**: At **mean temperatures**
(20°C), metabolic constraints suggest growth should be around **10
g/day**. 2. **Slope (Beta)**: We expect a positive effect of
temperature, likely around **0.5 g/day/°C**.

The parameter names usually follow this convention:

**Intercepts**: `alpha_{Response}` (e.g., `alpha_Growth_g_day`)

**Slopes**: `beta_{Response}_{Predictor}` (e.g.,
`beta_Growth_g_day_Temp_Centered`)

**Residual SD (Gaussian):** `sigma_{Response}_res` (e.g.,
`sigma_Growth_g_day_res`) — this is what you override in `priors` for
Gaussian responses.

**Residual precision (derived):** `tau_res_{Response}` — set
automatically from `sigma`; do not set directly unless you need a legacy
dgamma override.

``` r

# Define our custom priors
my_priors <- list(
    # Strong prior on intercept: Mean 10, Precision 100 (SD = 0.1)
    alpha_Growth_g_day = "dnorm(10, 100)",

    # Informative prior on slope: Mean 0.5, Precision 400 (SD = 0.05)
    beta_Growth_g_day_Temp_Centered = "dnorm(0.5, 400)"
)

fit_custom <- because(
    equations = list(Growth_g_day ~ Temp_Centered),
    data = df,
    priors = my_priors
)

summary(fit_custom)
```

Notice how the credible intervals for the custom model will be tighter
and centered closer to our priors, especially if the data were sparse
(small N).

### Visualizing the Impact

We can plot the posterior estimates together to see the “shrinkage”
effect of our informative priors.

``` r

# We can use the helper function plot_posterior() to compare models.
# By passing a list of models, they are overlaid on the same plot.
# The 'parameter' argument uses partial matching (regex), so "Growth_g_day"
# will match both the intercept (alphaGrowth_g_day) and the slope (beta_Growth_g_day...).

plot_posterior(
    model = list("Default" = fit_default, "Custom" = fit_custom),
    parameter = "Growth_g_day"
)
```

## Example 2: Mechanistic Constraints

In many biological contexts, a negative effect is not just unlikely, it
is **physically impossible**.

For example, consider the relationship between **Body Mass** and
**Metabolic Rate** (Kleiber’s Law; Kleiber, 1932). A larger animal
simply cannot consume *less* energy than a smaller one (a negative
slope), all else equal. The physics of life requires costs to scale
positively with mass (West et al., 1997).

However, if our sample size is small and measurement error is huge, we
might accidentally estimate a negative slope. We can prevent this by
enforcing a positive prior.

``` r

# Simulate data following Kleiber's Law: MR = a * Mass^0.75
# Taking logs: log(MR) = log(a) + 0.75 * log(Mass)
set.seed(42)
Mass <- runif(30, 10, 100)
# True scaling exponent is 0.75
# We add enough noise that the estimated slope might be negative by chance
Log_Mass <- log(Mass)
Log_MR <- 1.5 + 0.75 * Log_Mass + rnorm(30, sd = 2.5)

df_kleiber <- data.frame(Log_Mass, Log_MR)

# Prior: The scaling exponent (slope) must be positive
# Physics dictates that metabolic cost increases with mass.
positive_prior <- list(
    beta_Log_MR_Log_Mass = "dnorm(0, 1) T(0, )"
)

# 1. Fit Default Model (Unconstrained) - Log-Log regression
fit_default_kleiber <- because(
    equations = list(Log_MR ~ Log_Mass),
    data = df_kleiber
)

# 2. Fit Mechanistic Model (Constrained)
fit_mech_kleiber <- because(
    equations = list(Log_MR ~ Log_Mass),
    data = df_kleiber,
    priors = positive_prior
)

# Compare Estimates
summary(fit_default_kleiber)
summary(fit_mech_kleiber)

# Visualize: Unconstrained vs. Truncated
plot_posterior(
    list(Unconstrained = fit_default_kleiber, Mechanistic = fit_mech_kleiber),
    parameter = "beta_Log_MR_Log_Mass",
    density_args = list(Mechanistic = list(from = 0))
)
```

## Example 3: Informing Residual Variance Components

We usually estimate the residual standard deviation (`sigma_e`) from the
data. However, you might have prior knowledge about the expected noise
level — for example, a laboratory instrument with known precision, or a
measurement protocol with a documented coefficient of variation.

> \[!NOTE\] **Distinction from `variability` argument**: The
> `variability` argument in
> [`because()`](https://because-pkg.github.io/reference/because.md) is
> designed for **Measurement Error** in predictors (Error-in-Variables)
> or when you have repeated measures per individual.
>
> Custom priors on `sigma_e_*`, shown below, are for providing
> information about the **Residual Variance** of the *response* variable
> (which includes both Process Error and unrecognised Observation
> Error).

> \[!TIP\] **Which name to use?** `because` puts the prior for Gaussian
> residual error on the **standard deviation** scale:
> `sigma_{Response}_res ~ dunif(0, 100)`, and derives the precision as
> `tau_res_{Response} <- 1 / (sigma_{Response}_res * sigma_{Response}_res)`.
> To change it, give a prior for `sigma_{Response}_res` (the name you
> see in [`summary()`](https://rdrr.io/r/base/summary.html));
> `sigma_e_{Response}` is accepted as a shorter alias and is used in the
> example below. Both keep the standard-deviation scale.

For example, if field protocol experience tells you that measurement
noise in growth measurements is typically 1–3 g/day, you can constrain
the prior on `sigma_e` accordingly:

``` r

# Simulate small, noisy dataset
set.seed(42)
N_small <- 15
Temp_Small <- rnorm(N_small, 20, 5)
# Actual residual SD = 3 (quite noisy)
Growth_Small <- 0.5 * Temp_Small + rnorm(N_small, sd = 3)
df_small <- data.frame(Growth_g_day = Growth_Small, Temp_Centered = Temp_Small - 20)

# 1. Default Model
# dunif(0, 100) on sigma_e: completely open to any residual SD up to 100.
# With only 15 observations the posterior will be wide.
fit_default_var <- because(
    equations = list(Growth_g_day ~ Temp_Centered),
    data = df_small,
    quiet = TRUE
)

# 2. Constrained Model
# Prior knowledge: residual SD should be small, around 1 g/day.
# dunif(0, 2) restricts sigma_e to [0, 2], strongly informative.
variance_prior <- list(
    sigma_e_Growth_g_day = "dunif(0, 2)"
)

fit_constrained_var <- because(
    equations = list(Growth_g_day ~ Temp_Centered),
    data = df_small,
    priors = variance_prior,
    quiet = TRUE
)

# Visualize: The constrained posterior for sigma will be shifted left (towards 1) and sharper
plot_posterior(
    list(Default = fit_default_var, Constrained = fit_constrained_var),
    parameter = "sigma"
)
```

> \[!NOTE\] **Priors on the precision**: a prior given for the precision
> itself, e.g. `priors = list(tau_res_Growth_g_day = "dgamma(1, 1)")`,
> is used verbatim instead of the standard-deviation prior. The older
> name `tau_e_{Response}` is **not** recognised: a prior given under
> that name is ignored, so use `tau_res_{Response}`.

## Default Priors Reference

It is important to know what you are overriding. `because` aims to use
**weakly informative** defaults that provide minimal regularization
while allowing the data to dominate the posterior. The defaults differ
between engines: custom priors (this vignette) work with JAGS and NIMBLE
only, and NumPyro uses its own defaults, listed in the last column for
comparison. With NumPyro, `prior_scale_fixed` sets the SD of the
intercept and slope priors; it has no effect with JAGS or NIMBLE.

JAGS and NIMBLE write normal priors as `dnorm(mean, precision)`; the
NumPyro column uses `Normal(mean, SD)`.

| Parameter | Name in the model | JAGS / NIMBLE default | NumPyro default |
|:---|:---|:---|:---|
| Intercept, Gaussian response | `alpha_{Response}` | `dnorm(0, 0.01)` (SD = 10) | `Normal(0, 2.5)` |
| Intercept, other families | `alpha_{Response}` | `dnorm(0, 1)` (SD = 1) | `Normal(0, 1)`; negative binomial `Normal(0, 2.5)` |
| Slope, Gaussian response | `beta_{Response}_{Predictor}` | `dnorm(0, 0.01)` (SD = 10) | `Normal(0, 2.5)` |
| Slope, other families | `beta_{Response}_{Predictor}` | `dnorm(0, 1)` (SD = 1) | `Normal(0, 1)`; negative binomial `Normal(0, 2.5)` |
| Residual SD, Gaussian | `sigma_{Response}_res` | `dunif(0, 100)` | `HalfNormal(2)`; with random effects or a structure, the total SD is `HalfNormal(2)` and is split between components by a `Beta(2, 2)` (two components) or `Dirichlet(2, ...)` proportion |
| Residual precision, Gaussian | `tau_res_{Response}` | derived: `1 / sigma^2` | not used |
| Random-effect / structure precision, Gaussian | `tau_u_{Response}_{Group}` | `dgamma(1, 1)` | share of the total SD (row above) |
| Random-effect / structure precision, other families | `tau_u_{Response}_{Group}` | `dgamma(10, 10)` | SD: `HalfNormal(1)` for Poisson, binomial and negative binomial; `HalfNormal(2)` otherwise |
| Random-effect / structure SD | `sigma_{Response}_{Group}` | derived: `1 / sqrt(tau_u)` | sampled (see above) |
| Phylogenetic signal | `lambda...` (e.g. `lambdaY`, `lambda_Y_phylo`) | derived: share of variance from the structure | derived from the variance proportion |
| Zero-inflation probability | `psi_{Response}` | `dunif(0, 1)` | logit scale: `Normal(0, 2)` |
| Ordinal cutpoints | `cutpoint_raw_{Response}` | `dnorm(0, 0.1)` (SD = 3.2); later cutpoints add [`exp()`](https://rdrr.io/r/base/Log.html) of the next draw | first `Normal(0, 5)`, then `Exponential(1)` increments |
| Negative binomial size | `r_{Response}` | `dgamma(2, 0.1)` | `Gamma(2, 0.1)` |

> **Precision vs Variance**: JAGS uses precision \tau = 1/\sigma^2. A
> prior of `dnorm(0, 0.01)` means a normal distribution with mean 0 and
> precision 0.01, which corresponds to a variance of 100 (SD = 10). This
> is uninformative for most standardized biological effects but remains
> numerically stable during adaptation.

> **Checking the defaults**: the table describes the current defaults;
> the authoritative source is the model code itself.
> [`because_model()`](https://because-pkg.github.io/reference/because_model.md)
> returns it without running MCMC (see the end of this vignette).

## Parameter Names Reference

To use custom priors, you need to know the exact internal name of the
parameter in the JAGS code.

Common patterns:

- `alpha_{Response}`: Intercept
- `beta_{Response}_{Predictor}`: Regression coefficient
- `sigma_{Response}_res`: Residual standard deviation for Gaussian
  responses — **use this key (or its alias `sigma_e_{Response}`) in
  `priors` to override the default `dunif(0, 100)`**
- `tau_res_{Response}`: Residual precision (derived from the SD; a prior
  given under this name replaces the SD prior)
- `tau_u_{Response}_{Group}`: Precision of a random effect or covariance
  structure
- `lambda...` (e.g. `lambdaY`, `lambda_Y_phylo`): Phylogenetic signal
  (0–1), derived from the variance components
- `r_{Response}`: Negative Binomial size / dispersion parameter
  (defaults to weakly informative `dgamma(2, 0.1)`)
- `psi_{Response}`: Zero-inflation probability (defaults to
  `dunif(0, 1)`)

If you are unsure, generate the model code without running any MCMC and
look up the names:

``` r

model_check <- because_model(
    equations = list(Growth_g_day ~ Temp_Centered),
    quiet = TRUE
)

# Print the JAGS model code
cat(model_check$model)
```

For a model you have already fitted, the same code is in
`fit$model_code`.

> **Check the spelling**: a prior whose name does not match a parameter
> in the model is ignored without a warning. Compare your names with the
> model code above.

## References

Gelman, A., Carlin, J. B., Stern, H. S., Dunson, D. B., Vehtari, A., &
Rubin, D. B. (2013). *Bayesian Data Analysis* (3rd ed.). Chapman &
Hall/CRC.

Kleiber, M. (1932). Body size and metabolism. *Hilgardia*, 6(11),
315–353.

McElreath, R. (2020). *Statistical Rethinking: A Bayesian Course with
Examples in R and Stan* (2nd ed.). CRC Press.

West, G. B., Brown, J. H., & Enquist, B. J. (1997). A general model for
the origin of allometric scaling laws in biology. *Science*, 276(5309),
122–126. <https://doi.org/10.1126/science.276.5309.122>
