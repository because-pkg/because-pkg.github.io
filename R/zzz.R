if (getRversion() >= "2.15.1") {
    utils::globalVariables(c(
        "Estimate",
        "LowerCI",
        "Test",
        "UpperCI",
        "edge_id",
        "edge_label",
        "edge_type",
        "label_display",
        "model_label",
        "occ_species",
        "significant",
        "weight_abs",
        "xend",
        "xmax",
        "xmin",
        "y",
        "yend",
        "ymax",
        "ymin",
        "Estimate",
        "LowerCI",
        "Test",
        "UpperCI", # repeated for clarity if needed
        "name",
        "name",
        "type",
        "Label",
        "Lower",
        "Path",
        "Significant",
        "Upper",
        "curvature",
        "dx",
        "dy",
        "to",
        "returnType",
        "BVIF",
        "Bin_Num",
        "Fitted",
        "Lower80",
        "Lower95",
        "Median_SD",
        "Observed",
        "Residual",
        "Response",
        "Term",
        "Theoretical",
        "Upper80",
        "Upper95",
        "compound_group",
        "group",
        "mag_exogenous_vars"
    ))
}

# Internal environment for storing dynamic functions (e.g. for NIMBLE)
# to avoid polluting the global environment and satisfy CRAN requirements.
.because_env <- new.env(parent = emptyenv())

# Update these two variables whenever you release a new because_py backend!
.target_numpyro_version <- "1.0.0"
.notify_numpyro_update <- TRUE

.onLoad <- function(libname, pkgname) {
  # Point reticulate to because_env BEFORE Python is initialized.
  # use_virtualenv() is too late once RStudio (or another package) has already
  # started Python.  Setting RETICULATE_PYTHON here - at namespace load time -
  # ensures because_env's interpreter wins even in RStudio sessions.
  if (requireNamespace("reticulate", quietly = TRUE)) {
    # Only act if Python has not been initialised yet, and never override a
    # Python the user has chosen with RETICULATE_PYTHON / RETICULATE_PYTHON_ENV.
    user_choice <- nzchar(Sys.getenv("RETICULATE_PYTHON")) ||
      nzchar(Sys.getenv("RETICULATE_PYTHON_ENV"))
    if (!user_choice && !reticulate::py_available(initialize = FALSE)) {
      # Prefer virtualenv, fall back to conda
      venv_python <- file.path(
        reticulate::virtualenv_root(), "because_env", "bin", "python"
      )
      if (file.exists(venv_python)) {
        Sys.setenv(RETICULATE_PYTHON = venv_python)
      } else if (reticulate::condaenv_exists("because_env")) {
        conda_python <- tryCatch(
          reticulate::conda_python(envname = "because_env"),
          error = function(e) ""
        )
        if (nzchar(conda_python) && file.exists(conda_python)) {
          Sys.setenv(RETICULATE_PYTHON = conda_python)
        }
      }
    }
  }

  # Pre-configure XLA_FLAGS with detected CPU cores so JAX initializes with multi-device support
  current_xla <- Sys.getenv("XLA_FLAGS", "")
  if (!grepl("--xla_force_host_platform_device_count", current_xla)) {
    cores <- tryCatch(.detect_available_cores(), error = function(e) 4L)
    Sys.setenv(XLA_FLAGS = trimws(paste(current_xla, sprintf("--xla_force_host_platform_device_count=%d", cores))))
  }
}

.onAttach <- function(libname, pkgname) {
  # Print the current R package version
  pkg_version <- utils::packageVersion(pkgname)
  packageStartupMessage(sprintf("This is because v%s", pkg_version))

  if (.notify_numpyro_update) {
    # Only notify users who actually have the reticulate environment set up
    if (requireNamespace("reticulate", quietly = TRUE)) {
      if (reticulate::virtualenv_exists("because_env") || reticulate::condaenv_exists("because_env")) {

        # Check if the user already installed this specific update
        config_dir <- tools::R_user_dir("because", which = "config")
        receipt_file <- file.path(config_dir, paste0("numpyro_receipt_", .target_numpyro_version, ".txt"))

        if (!file.exists(receipt_file)) {
          packageStartupMessage(
            "----------------------------------------------------------------------\n",
            sprintf(" NOTE: NumPyro backend (because_py) v%s is available!\n", .target_numpyro_version),
            " Run `install_because_numpyro()` to upgrade and get the latest features.\n",
            "----------------------------------------------------------------------"
          )
        }
      }
    }
  }
}

# Internal helper called by install_because_numpyro() to silence the message
.write_numpyro_update_receipt <- function() {
  config_dir <- tools::R_user_dir("because", which = "config")
  if (!dir.exists(config_dir)) {
    dir.create(config_dir, recursive = TRUE, showWarnings = FALSE)
  }
  receipt_file <- file.path(config_dir, paste0("numpyro_receipt_", .target_numpyro_version, ".txt"))
  file.create(receipt_file, showWarnings = FALSE)
}
