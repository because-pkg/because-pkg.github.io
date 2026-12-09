# Predict Method for because Model Fits

Computes posterior predictions, fitted values, and credible intervals
for a fitted `because` model.

## Usage

``` r
# S3 method for class 'because'
predict(
  object,
  resp = NULL,
  newdata = NULL,
  summary = TRUE,
  probs = c(0.025, 0.975),
  ndraws = NULL,
  re_formula = NULL,
  ...
)
```

## Arguments

- object:

  A `because` fit object.

- resp:

  Character string; name of the response variable to predict. If `NULL`,
  defaults to the first response variable.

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

- summary:

  Logical; if `TRUE` (default), returns a data frame with summary
  statistics (`Estimate`, `Est.Error`, `Q2.5`, `Q97.5`). If `FALSE`,
  returns the raw draws matrix from
  [`posterior_predict`](https://because-pkg.github.io/reference/posterior_predict.md).

- probs:

  Numeric vector of length 2; quantiles for summary intervals. Defaults
  to `c(0.025, 0.975)`.

- ndraws:

  Integer; number of posterior draws to use. Defaults to all draws.

- re_formula:

  Formula or `NA`; determines which random effects to include. See
  [`posterior_predict`](https://because-pkg.github.io/reference/posterior_predict.md)
  for details.

- ...:

  Additional arguments passed to
  [`posterior_predict`](https://because-pkg.github.io/reference/posterior_predict.md).

## Value

If `summary = TRUE`, a data frame containing:

- Estimate:

  Posterior mean prediction

- Est.Error:

  Posterior standard deviation

- Q2.5:

  Lower credible limit

- Q97.5:

  Upper credible limit

If `summary = FALSE`, an `[ndraws x N_obs]` matrix of posterior draws.
