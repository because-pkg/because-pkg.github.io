test_that("the because_py dev override is off unless BECAUSE_PY_DEV_DIR is set", {
    old <- Sys.getenv("BECAUSE_PY_DEV_DIR", unset = NA)
    Sys.unsetenv("BECAUSE_PY_DEV_DIR")
    on.exit(if (!is.na(old)) Sys.setenv(BECAUSE_PY_DEV_DIR = old), add = TRUE)

    expect_null(.ensure_numpyro_ensemble_support())
})

test_that("NumPyro fits write no checkpoint files to the working directory", {
    skip_on_cran()
    skip_if_not_installed("reticulate")
    skip_if_not(
        reticulate::py_module_available("because.api"),
        "because_py backend not installed"
    )

    wd <- tempfile("because-wd-")
    dir.create(wd)
    old_wd <- setwd(wd)
    on.exit({
        setwd(old_wd)
        unlink(wd, recursive = TRUE)
    }, add = TRUE)

    set.seed(1)
    df <- data.frame(X = rnorm(50), Z = rnorm(50))
    df$Y <- 0.5 * df$X + rnorm(50)
    fit <- because(list(Y ~ X, Z ~ X), data = df, engine = "numpyro",
                   n.iter = 400, quiet = TRUE)

    expect_s3_class(fit, "because")
    # The R checkpoint is now opt-in. The Python-side .npz checkpoint is fixed
    # in because_py; with an older because_py this expectation fails.
    expect_length(list.files(wd, pattern = "checkpoint"), 0)
})
