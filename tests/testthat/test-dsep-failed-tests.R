test_that("summary() reports d-sep tests that failed to run instead of crashing", {
    fit <- structure(
        list(
            dsep = TRUE,
            dsep_tests = list(Y ~ X, Z ~ X),
            dsep_results = list(
                list(error = "model failed to compile", test_eq = Y ~ X),
                NULL
            ),
            parameter_map = NULL,
            samples = NULL
        ),
        class = "because"
    )

    s <- summary(fit)
    expect_equal(s$failed, "Y ~ X")
    expect_output(print(s), "1 test\\(s\\) failed to run")
})
