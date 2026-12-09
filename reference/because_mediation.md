# Automated Mediation Analysis

Decomposes the total effect of an exposure on an outcome into direct and
indirect pathways by tracing paths in the fitted DAG and multiplying
posterior coefficients.

## Usage

``` r
because_mediation(fit, exposure, outcome, prob = 0.95)
```

## Arguments

- fit:

  A fitted object from
  [`because()`](https://because-pkg.github.io/reference/because.md).

- exposure:

  Character string; the name of the exposure variable.

- outcome:

  Character string; the name of the outcome variable.

- prob:

  Numeric; probability mass for the credible interval (default 0.95).

## Value

A list containing:

- `paths`: A data frame summarizing each path (Path string, Mean, SD,
  CI).

- `summary`: A data frame summarizing Total, Direct, and Total Indirect
  effects.

- `samples`: A matrix of posterior samples for each path and the total
  effect.

## Details

This function reconstructs the causal graph from the `parameter_map`
stored in the fit object. It uses `igraph` to find all simple paths from
`exposure` to `outcome`. For each path, it identifies the corresponding
regression coefficients (`beta_...`) and computes their product across
all MCMC samples.

**Note:** The product of coefficients (\\\beta_1 \times \beta_2\\) is
the indirect effect only when every equation on the path is linear: a
Gaussian response with an identity link, and no interaction or
polynomial term that involves a variable on the path. With a log or
logit link (Poisson, binomial, negative binomial, ordinal, ...) the
product is on the link scale and is not the natural indirect effect on
the response scale; it can differ a lot and even change sign.
Interaction and polynomial terms are left out of the product. In both
cases a warning is given. For such models, compare interventions on the
response scale with
[`do()`](https://because-pkg.github.io/reference/do.md) instead, or see
[`vignette("04_mediation", package = "because")`](https://because-pkg.github.io/articles/04_mediation.md).

## Examples

``` r
if (FALSE) { # \dontrun{
# Assuming a dataset 'df' exists with variables X, M, and Y
equations <- list(M ~ X, Y ~ M + X)
fit <- because(equations, data = df)
med_results <- because_mediation(fit, exposure = "X", outcome = "Y")
print(med_results$summary)
} # }
```
