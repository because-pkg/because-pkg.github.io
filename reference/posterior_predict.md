# Posterior Predictive Samples

Generic function for generating posterior predictive draws from a fitted
model. For `because` model objects, see `posterior_predict.because`,
which returns an `[ndraws x N_obs]` matrix of simulated response values.
These draws are the basis for
[`pp_check`](https://because-pkg.github.io/reference/pp_check.md).

This function generates simulated data (\\y\_{rep}\\) from the posterior
distribution of a fitted `because` model. These draws are used for
posterior predictive checks (PPC) and model validation.

## Usage

``` r
posterior_predict(object, ...)

# S3 method for class 'because'
posterior_predict(
  object,
  resp = NULL,
  newdata = NULL,
  ndraws = NULL,
  re_formula = NULL,
  conditional = "auto",
  condition_on = NULL,
  ...
)
```

## Arguments

- object:

  A `because` fit object.

- ...:

  Additional arguments (currently ignored).

- resp:

  Character string; the name of the response variable to predict. If
  `NULL`, takes the first response variable in the model.

- newdata:

  Optional data frame of new observations to predict. It needs the
  columns the response's predictors are built from (the original
  variables: dummy columns, interactions and powers such as `I(x^2)` are
  rebuilt from them); the response column is not needed. Categorical
  variables must use levels present in the fitted data. One prediction
  is returned per row. A missing predictor is an error: values are never
  taken from the fitted data. For random effects whose group effects
  were monitored (e.g. `u_Y_G`), rows are matched to their group by the
  grouping column; a group not in the fitted data, or a missing grouping
  column, gets a new group effect drawn from the fitted group
  distribution. Otherwise the group variance is added to the predictive
  spread. A list of data frames (hierarchical data) uses the fitted data
  for anything it lacks. If `NULL` (default), predictions are for the
  fitted data.

- ndraws:

  Integer; number of posterior draws to use. Defaults to all draws.

- re_formula:

  Formula or `NA`; determines which random effects to include. If `NULL`
  (default), all random effects are included (conditional prediction).
  If `NA`, no random effects are included (marginal prediction).

- conditional:

  Logical or `"auto"`; whether to condition predictions on correlated
  companion variables (e.g. from latent variable blocks or induced
  residual covariances). If `"auto"` (default), automatically conditions
  when the response variable shares induced residual correlations with
  other observed variables. If `FALSE`, draws purely
  marginal/unconditional predictions from the response equation alone.

- condition_on:

  Optional character vector of companion variable names to explicitly
  condition on. If `NULL` and `conditional` is active, defaults to all
  companion variables in `object$induced_correlations`.

## Value

A matrix of posterior predictive draws.

A matrix of dimensions `[ndraws x N_obs]` containing simulated response
values.

## Examples

``` r
if (FALSE) { # \dontrun{
df <- data.frame(Y = rnorm(100), X = rnorm(100))
fit <- because(list(Y ~ X), data = df)

# Draw 200 posterior predictive samples for Y
yrep <- posterior_predict(fit, resp = "Y", ndraws = 200)
dim(yrep)  # [200 x 100]

# Marginal prediction (no random effects)
yrep_marg <- posterior_predict(fit, resp = "Y", ndraws = 200, re_formula = NA)
} # }
```
