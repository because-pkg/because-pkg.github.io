test_that("do() rejects interventions on variables that are not in the model", {
    skip_on_cran()
    skip_if_not_installed("rjags")

    set.seed(1)
    df <- data.frame(X = rnorm(40))
    df$Y <- 0.5 * df$X + rnorm(40)
    fit <- because(list(Y ~ X), data = df, n.iter = 500, quiet = TRUE, DIC = FALSE)

    # A misspelled name used to be ignored, returning the baseline as if intervened
    expect_error(do(fit, Xx = 5), "not found in the model: Xx")
    expect_error(do(fit, 5), "must be named")
    expect_s3_class(do(fit, X = 1), "because_counterfactual")
})

test_that("do() on a because fit also works through dplyr::do()", {
    # dplyr::do() and because::do() are different generics; whichever package
    # is attached last masks the other, so the method is registered for both.
    skip_if_not_installed("dplyr")
    expect_true(is.function(utils::getS3method("do", "because", envir = asNamespace("dplyr"))))
})
