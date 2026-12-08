test_that("custom priors with engine = 'numpyro' give an informative error", {
    df <- data.frame(X = rnorm(20), Y = rnorm(20), Z = rnorm(20))

    # Custom priors are not yet implemented for NumPyro; they used to be
    # dropped silently, so the model ran with the default priors.
    expect_error(
        because(
            list(Y ~ X, Z ~ X),
            data = df,
            engine = "numpyro",
            priors = list(beta_Y_X = "dnorm(5, 10000)"),
            quiet = TRUE
        ),
        "Custom priors are not yet supported with engine = 'numpyro'"
    )
})
