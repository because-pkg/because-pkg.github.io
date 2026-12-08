test_that("NumPyro fits random intercepts and recovers their SD", {
    skip_on_cran()
    skip_if_not_installed("reticulate")
    skip_if_not(
        reticulate::py_module_available("because.api"),
        "because_py backend not installed"
    )

    set.seed(42)
    G <- 30
    n <- 10
    g <- rep(seq_len(G), each = n)
    X <- rnorm(G * n)
    Z <- rnorm(G * n)
    Y <- 1 + 0.3 * X + rnorm(G, 0, 1.5)[g] + rnorm(G * n)

    # Grouping variables used to reach Python only as 'group_<name>', so
    # because_py failed with "Grouping variable '<name>' not found in data".
    # Check factor, character and non-1-based integer codes.
    for (grp in list(factor(g), paste0("id", g), g + 2000L)) {
        fit <- because(
            list(Y ~ X + (1 | Group), Z ~ X),
            data = data.frame(Y = Y, X = X, Z = Z, Group = grp),
            engine = "numpyro",
            n.iter = 800,
            quiet = TRUE
        )
        draws <- as.matrix(fit$samples)
        expect_true("sigma_Y_Group" %in% colnames(draws))
        ci <- stats::quantile(draws[, "sigma_Y_Group"], c(0.025, 0.975))
        expect_true(ci[1] < 1.5 && ci[2] > 1.5)
    }
})
