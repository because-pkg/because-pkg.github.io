testthat::test_that("count log-means are capped at 20, not 10, in the model code", {
  for (fam in c("poisson", "negbinomial", "zip", "zinb")) {
    m <- because_model(list(Y ~ X), family = stats::setNames(list(fam), "Y"), quiet = TRUE)
    code <- paste(m$model, collapse = "\n")
    testthat::expect_true(grepl("exp(max(-20, min(20, ", code, fixed = TRUE), info = fam)
    testthat::expect_false(grepl("min(10, ", code, fixed = TRUE), info = fam)
  }
})

testthat::test_that("JAGS Poisson fit recovers a mean above exp(10)", {
  testthat::skip_on_cran()
  testthat::skip_if_not_installed("rjags")
  set.seed(4)
  d <- data.frame(X = rnorm(80))
  d$Y <- rpois(80, exp(12 + 0.3 * d$X)) # every count is above exp(10) = 22026
  fit <- because(list(Y ~ X), data = d, family = c(Y = "poisson"),
                 n.iter = 1000, n.chains = 2, quiet = TRUE)
  est <- fit$summary$statistics[c("alpha_Y", "beta_Y_X"), "Mean"]
  testthat::expect_equal(unname(est), c(12, 0.3), tolerance = 0.02)
})

testthat::test_that("zero-inflated Poisson models build and fit with JAGS", {
  testthat::skip_on_cran()
  testthat::skip_if_not_installed("rjags")
  set.seed(1)
  d <- data.frame(X = rnorm(200))
  d$Y <- ifelse(runif(200) < 0.3, 0, rpois(200, exp(1 + 0.5 * d$X)))
  fit <- because(list(Y ~ X), data = d, family = c(Y = "zip"),
                 n.iter = 1000, n.chains = 2, quiet = TRUE)
  est <- fit$summary$statistics[c("alpha_Y", "beta_Y_X", "psi_Y"), "Mean"]
  testthat::expect_equal(unname(est), c(1, 0.5, 0.3), tolerance = 0.25)
})
