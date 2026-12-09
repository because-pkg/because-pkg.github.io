# Causal Interventions for Structural Equation Models

Simulates the effect of interventions using Pearl's do-operator.
Supports atomic interventions (setting a variable to a fixed value),
shift interventions (adding a constant to the natural value), and
stochastic interventions (drawing from a distribution).

`because_do()` is the same function under a name that cannot clash with
[`dplyr::do()`](https://dplyr.tidyverse.org/reference/do.html). `do()`
works on `because` fits whichever of the two packages was attached last.

This method implements Pearl's do-operator for Bayesian Structural
Equation Models fitted with `because`. It topologically propagates
interventions downstream through the causal graph to simulate outcomes
under the intervention.

## Usage

``` r
do(object, ...)

because_do(object, ...)

# S3 method for class 'because'
do(object, ..., ndraws = NULL, re_formula = NULL, raw_scale = FALSE)

# S3 method for class 'because_counterfactual'
summary(object, ...)
```

## Arguments

- object:

  An object of class `because_counterfactual` returned by `do()`.

- ...:

  Additional arguments (ignored).

- ndraws:

  Integer; number of posterior draws to simulate. Defaults to all draws.

- re_formula:

  Formula; determines which random effects to condition on. Defaults to
  `NULL` (conditional on estimated groups, e.g., historical sites). Set
  to `NA` for marginal predictions over new, unmeasured groups.

- raw_scale:

  Logical; if `TRUE`, the engine will automatically detect variables
  that were z-scored using
  [`scale()`](https://rdrr.io/r/base/scale.html) prior to model fitting.
  It will unscale the data, apply your intervention on the raw metric,
  and then re-scale it back to the z-metric before propagating the
  counterfactual. Defaults to `FALSE`. **Important Note**: Base R's
  `data.frame(X = scale(X))` will silently strip the scaling attributes
  required for this feature to work. To preserve them, you must assign
  the scaled column to an existing data frame, e.g., `df$X <- scale(X)`.

## Value

Intervened data or simulated draws.

An object of class `because_counterfactual` (a list) containing
`[ndraws x N_obs]` matrices for each endogenous variable under the
intervention.

A data.frame summarizing the expected value and credible intervals for
each variable.

## Interventions, not unit-level counterfactuals

`do()` answers interventional questions: what the response would look
like, on average and with its uncertainty, if a variable were set or
shifted for the observations in the data. Exogenous variables (those
without an equation) keep their observed values; every other variable
that is not intervened on is drawn afresh from its posterior predictive
distribution, including new residual noise. It does not hold each
observation's own residuals fixed (Pearl's abduction step), so the
result is not the counterfactual *for that particular observation*;
per-observation values in the returned matrices should not be read that
way. Averages and contrasts across observations (as reported by
[`summary()`](https://rdrr.io/r/base/summary.html)) are the intended
use. The class name `because_counterfactual` is kept for compatibility.

## Warning on Scaled Data

If you scaled your data (e.g., z-scoring) prior to fitting the model to
obtain comparable path coefficients, **interventions must be specified
on the scaled metric** unless you set `raw_scale = TRUE`. For example,
if Temperature was z-scored,
`do(fit, Temp = ~ . + 1.5, raw_scale = FALSE)` increases Temperature by
**1.5 standard deviations**, not 1.5 degrees.

Furthermore, applying **percentage shifts** (e.g., `Temp = "+5%"`) to
z-scored data will multiply the z-scores by 1.05. Because the mean of
z-scored data is 0, this stretches the variance but does *not* shift the
mean (since 0 \* 1.05 = 0). Always carefully consider the scale of your
variables when designing interventions, and utilize `raw_scale = TRUE`
if you wish to intervene on the original metric.

## Examples

``` r
if (FALSE) { # \dontrun{
# Fit a simple mediation model
df <- data.frame(X = rnorm(100), M = rnorm(100), Y = rnorm(100))
fit <- because(list(M ~ X, Y ~ M + X), data = df)

# 1. Hard intervention: set X to exactly 15 everywhere
res_hard <- do(fit, X = 15)
mean(res_hard$Y)

# 2. Shift intervention: increase X by 5 from its baseline
res_shift <- do(fit, X = ~ . + 5)

# 3. Stochastic shift: increase X by 5, with variance
res_stoch <- do(fit, X = ~ rnorm(n, mean = . + 5, sd = 0.5))
} # }
```
