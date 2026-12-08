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

test_that("options(because.checkpoint) controls both the R and the Python checkpoint", {
    skip_on_cran()
    skip_if_not_installed("reticulate")
    skip_if_not(
        reticulate::py_module_available("because.api"),
        "because_py backend not installed"
    )
    bpy_version <- reticulate::import("because.api")$`__version__`
    skip_if(utils::compareVersion(bpy_version, "1.0.1") < 0,
            "needs because_py >= 1.0.1, which returns the checkpoint path")

    set.seed(2)
    df <- data.frame(X = rnorm(40))
    df$Y <- 0.5 * df$X + rnorm(40)
    fit_quick <- function() {
        because(list(Y ~ X), data = df, engine = "numpyro",
                n.iter = 300, quiet = FALSE)
    }
    messages_of <- function(expr) {
        msgs <- character(0)
        withCallingHandlers(
            utils::capture.output(expr),
            message = function(m) {
                msgs <<- c(msgs, conditionMessage(m))
                invokeRestart("muffleMessage")
            }
        )
        msgs
    }
    checkpoint_paths <- function(msgs, what) {
        hits <- grep(paste0("^", what, " draws checkpointed to "), msgs, value = TRUE)
        trimws(sub(".* checkpointed to ", "", hits))
    }

    old <- options(because.checkpoint = TRUE)
    on.exit(options(old), add = TRUE)

    msgs <- messages_of(fit_quick())
    rds <- checkpoint_paths(msgs, "MCMC")
    npz <- checkpoint_paths(msgs, "because_py")
    on.exit(unlink(c(rds, npz)), add = TRUE)
    expect_length(rds, 1)
    expect_length(npz, 1)
    expect_true(file.exists(rds))
    expect_true(file.exists(npz))
    expect_s3_class(readRDS(rds), "mcmc.list")

    # Switching the option off in the same session also stops the Python file.
    options(because.checkpoint = FALSE)
    msgs_off <- messages_of(fit_quick())
    expect_length(grep("checkpointed to", msgs_off), 0)
})
