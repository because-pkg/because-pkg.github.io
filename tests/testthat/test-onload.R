test_that(".onLoad does not override a Python chosen with RETICULATE_PYTHON", {
    skip_if_not_installed("reticulate")
    skip_if(reticulate::py_available(initialize = FALSE), "Python already initialised")

    # A fake because_env, so that .onLoad has something it would switch to
    root <- tempfile("venvs")
    dir.create(file.path(root, "because_env", "bin"), recursive = TRUE)
    file.create(file.path(root, "because_env", "bin", "python"))

    old <- Sys.getenv(c("RETICULATE_PYTHON", "WORKON_HOME"), unset = NA)
    on.exit({
        for (v in names(old)) {
            if (is.na(old[[v]])) Sys.unsetenv(v) else do.call(Sys.setenv, stats::setNames(list(old[[v]]), v))
        }
        unlink(root, recursive = TRUE)
    })
    Sys.setenv(WORKON_HOME = root)

    Sys.setenv(RETICULATE_PYTHON = "/user/chosen/python")
    .onLoad(NULL, "because")
    expect_identical(Sys.getenv("RETICULATE_PYTHON"), "/user/chosen/python")

    # Without a user choice, because_env is still picked up
    Sys.unsetenv("RETICULATE_PYTHON")
    .onLoad(NULL, "because")
    expect_identical(
        normalizePath(Sys.getenv("RETICULATE_PYTHON")),
        normalizePath(file.path(root, "because_env", "bin", "python"))
    )
})
