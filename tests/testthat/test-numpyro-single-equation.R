test_that("NumPyro keeps predictors in a single-equation model", {
    skip_on_cran()
    skip_if_not_installed("reticulate")
    skip_if_not(
        reticulate::py_module_available("because.api"),
        "because_py backend not installed"
    )

    set.seed(1)
    X <- rnorm(100)
    Y <- 1 + 2 * X + rnorm(100)

    # A single equation used to reach Python as a bare str, which because_py
    # iterated character by character, silently dropping beta_Y_X.
    fit <- because(
        list(Y ~ X),
        data = data.frame(X = X, Y = Y),
        engine = "numpyro",
        n.iter = 600,
        quiet = TRUE
    )

    params <- colnames(as.matrix(fit$samples))
    expect_true("beta_Y_X" %in% params)
    expect_false(any(c("alpha_X", "sigma_X") %in% params))
    expect_equal(median(as.matrix(fit$samples)[, "beta_Y_X"]), 2, tolerance = 0.15)
})
