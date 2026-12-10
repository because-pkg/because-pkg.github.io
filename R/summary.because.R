#' Summary for Because Model
#'
#' Summarizes the output of a Because model run.
#'
#' @param show_internal Logical. If \code{TRUE}, shows internal parameters created for
#'   deterministically defined nodes (e.g., \code{beta_..._det_...}). Defaults to \code{FALSE}.
#' @param show_nodes Logical. If \code{TRUE}, shows latent node values (e.g., \code{Age[1]}).
#'   Defaults to \code{FALSE} to prevent clutter when \code{monitor="all"}.
#' @param show_random Logical. If \code{TRUE}, shows random effect estimates (e.g., \code{u_...}).
#'   Defaults to \code{FALSE}.
#' @param prob Numeric. The credibility interval probability mass. Defaults to 0.95.
#' @param rope Optional ROPE specification. Can be \code{NULL} (default), \code{TRUE} (uses principled
#'   family defaults: \code{c(-0.10, 0.10)} for Gaussian, \code{c(-0.05, 0.05)} for Poisson/NegBin,
#'   \code{c(-0.18, 0.18)} for Binomial/Ordinal/Multinomial), a numeric vector of length 2
#'   (e.g., \code{c(-0.1, 0.1)}), or a named list specifying custom intervals by family
#'   (e.g., \code{list(poisson = c(-0.05, 0.05))}), by response variable, or by parameter name.
#'   If provided, calculates the proportion of posterior samples falling inside the ROPE (\code{P_ROPE}).
#' @param object A \code{because} object.
#' @param ... Additional arguments passed to \code{\link[coda]{summary.mcmc}}.
#'
#' @details
#' When \code{rope} is specified (or \code{rope = TRUE}), the function calculates \code{P_ROPE},
#' the proportion of posterior draws falling within the Region of Practical Equivalence.
#' By default, principled family-specific defaults are applied:
#' \itemize{
#'   \item \strong{Gaussian}: \code{c(-0.10, 0.10)}, representing \eqn{\pm 0.10 \times \text{SD}}
#'     for standardized continuous traits (Kruschke 2018).
#'   \item \strong{Poisson & Negative Binomial}: \code{c(-0.05, 0.05)}, representing an approximate
#'     \eqn{\pm 5\%} relative change in expected count (\eqn{\text{IRR} \in [0.95, 1.05]}).
#'   \item \strong{Binomial, Ordinal, & Multinomial}: \code{c(-0.18, 0.18)}, representing
#'     \eqn{\pm 0.10 \times (\pi / \sqrt{3})} on the latent logistic scale
#'     (Odds Ratio \eqn{\text{OR} \in [0.83, 1.20]}; Gelman et al. 2008; Makowski et al. 2019).
#' }
#'
#' @references
#' Kruschke, J. K. (2018). Rejecting or accepting parameter values in Bayesian estimation.
#' \emph{Advances in Methods and Practices in Psychological Science}, 1(2), 270–280. \doi{10.1177/2515245918771304}
#'
#' Makowski, D., Ben-Shachar, M. S., & Lüdecke, D. (2019). bayestestR: Describing effects
#' and their uncertainty, existence and significance within the Bayesian framework.
#' \emph{Journal of Open Source Software}, 4(40), 1541. \doi{10.21105/joss.01541}
#'
#' Gelman, A., Jakulin, A., Pittau, M. G., & Su, Y. S. (2008). A weakly informative
#' default prior distribution for logistic and other regression models.
#' \emph{The Annals of Applied Statistics}, 2(4), 1360–1383. \doi{10.1214/08-AOAS191}
#'
#' @return A summary object containing statistics for the monitored parameters.
#'   If \code{dsep = TRUE} was used in \code{because}, the summary focuses on
#'   the conditional independence tests.
#'
#' @examples
#' \dontrun{
#' fit <- because(list(Y ~ X), data = my_data)
#'
#' # Standard summary
#' summary(fit)
#'
#' # Show latent states and random effects
#' summary(fit, show_nodes = TRUE, show_random = TRUE)
#' }
#'
#' @export
summary.because <- function(
    object,
    show_internal = FALSE,
    show_nodes = FALSE,
    show_random = FALSE,
    prob = 0.95,
    rope = NULL,
    ...
) {
    # Calculate quantiles based on prob
    lower_prob <- (1 - prob) / 2
    upper_prob <- 1 - lower_prob
    quantiles_req <- c(lower_prob, 0.5, upper_prob)
    
    # Helper to format percentages like coda does
    format_pct <- function(p) {
        paste0(format(100 * p, trim = TRUE, digits = max(2, getOption("digits"))), "%")
    }
    lower_name <- format_pct(lower_prob)
    med_name <- format_pct(0.5)
    upper_name <- format_pct(upper_prob)
    is_std <- isTRUE(attr(object, "standardized")) || inherits(object, "because_standardized")

    # If this was a d-sep run, we want to format the output specifically
    if (!is.null(object$dsep) && (isTRUE(object$dsep) || is.list(object$dsep))) {
        # Check if dsep results were pre-computed by a backend engine (e.g., numpyro)
        if (is.list(object$dsep) && !is.null(object$dsep$results)) {
            res_df <- object$dsep$results
            if (!is.null(object$dsep_results) && (!is.null(rope) || prob != 0.95)) {
                p_rope_vals <- rep(NA_real_, nrow(res_df))
                for (i in seq_len(nrow(res_df))) {
                    param_name <- res_df$Parameter[i]
                    test_label <- res_df$Test[i]
                    resp_name <- sub("\\s*_\\|\\|_.*", "", test_label)
                    fam_i <- if (!is.null(object$family) && resp_name %in% names(object$family)) object$family[[resp_name]] else "gaussian"
                    sub_s <- .find_dsep_param_draws(object$dsep_results, param_name, idx_hint = i)
                    if (!is.null(sub_s)) {
                        if (prob != 0.95) {
                            res_df$LowerCI[i] <- round(unname(stats::quantile(sub_s, lower_prob, na.rm = TRUE)), 3)
                            res_df$UpperCI[i] <- round(unname(stats::quantile(sub_s, upper_prob, na.rm = TRUE)), 3)
                        }
                        if (!is.null(rope)) {
                            r_interval <- resolve_rope_for_param(param_name, resp = resp_name, fam = fam_i, rope_spec = rope, standardized = is_std)
                            p_rope_vals[i] <- mean(sub_s > r_interval[1] & sub_s < r_interval[2])
                        }
                    }
                }
                if (!is.null(rope)) {
                    res_df$P_ROPE <- paste0(format(round(100 * p_rope_vals, 2), nsmall = 2, trim = TRUE), "%")
                }
            }
            out <- list(
                type = "dsep",
                results = res_df,
                standardized = is_std
            )
            class(out) <- "summary.because"
            return(out)
        }
        
        tests <- object$dsep_tests
        map <- object$parameter_map
        dsep_results <- object$dsep_results

        # Create a results table
        results_df <- data.frame(
            Test = character(),
            Parameter = character(),
            Estimate = numeric(),
            LowerCI = numeric(),
            UpperCI = numeric(),
            Rhat = numeric(),
            Rhat_max = numeric(),
            n.eff = numeric(),
            Scale = character(),
            stringsAsFactors = FALSE
        )

        # Check if results are available
        if (is.null(dsep_results)) {
            warning("No d-separation test results found in model object.")
            return(invisible(NULL))
        }

        # Tests whose sub-model failed to run (they carry $error, no samples)
        failed_tests <- unlist(lapply(dsep_results, function(r) {
            if (is.list(r) && !is.null(r$error)) {
                paste(deparse(r$test_eq), collapse = " ")
            } else {
                NULL
            }
        }))

        # Use lapply for linear performance instead of iterative rbind
        results_list <- lapply(seq_along(dsep_results), function(i) {
            res_i <- dsep_results[[i]]

            # Skip if result is missing or the test failed to run
            if (is.null(res_i) || !is.null(res_i$error)) {
                return(NULL)
            }

            test_formula <- tests[[i]]
            test_var <- attr(test_formula, "test_var")
            # If test_var is missing from attribute, infer from formula
            if (is.null(test_var)) {
                rhs <- labels(stats::terms(test_formula))
                if (length(rhs) > 0) test_var <- rhs[1]
            }

            response <- as.character(test_formula)[2]

            # Use local map from this specific test run
            map_i <- res_i$param_map

            # Find the parameter name for this path (response ~ test_var)
            # We want to match:
            # 1. Exact matches (for continuous vars)
            # 2. Dummy variables (start with test_var followed by _)
            # 3. Multinomial arrays (predictor matches, parameter has [])

            # Match the test variable by exact name (or its dummy names), not by
            # prefix: a prefix match on "Temp" would also pick up a conditioning
            # variable called "Temp_max".
            other_vars <- setdiff(all.vars(test_formula), c(response, test_var))
            cat_vars <- object$categorical_vars %||% attr(object$data, "categorical_vars")
            is_test_pred <- .dsep_test_predictor(map_i$predictor, test_var, other_vars, cat_vars)
            param_rows <- map_i[map_i$response == response & is_test_pred, ]

            if (nrow(param_rows) == 0) {
                # Fallback: scan for any predictor associated with test_var anywhere
                param_rows <- map_i[is_test_pred, ]
            }

            if (nrow(param_rows) == 0) {
                warning(paste(
                    "Could not find parameter for test:",
                    format(test_formula)
                ))
                return(NULL)
            }

            # Collect all concrete parameter names from samples
            # This handles both simple scalars and arrays (multinomial)
            # Use a flexible regex to handle optional _N suffixes added by d-sep tests
            all_sample_names <- coda::varnames(res_i$samples)
            matched_params <- c()

            for (p_idx in seq_len(nrow(param_rows))) {
                p_base <- param_rows$parameter[p_idx]
                pm_base <- gsub("\\[\\]$", "", p_base)

                # Flexible regex matches:
                # - Scalar: beta_var or beta_var_1
                # - Array: beta_var[2] or beta_var_1[2]
                p_regex <- paste0("^", .regex_escape(pm_base), "(_\\d+)?(\\[\\d+\\])?$")

                matched_params <- c(
                    matched_params,
                    grep(p_regex, all_sample_names, value = TRUE)
                )
            }

            matched_params <- unique(matched_params)

            if (length(matched_params) == 0) {
                warning(paste(
                    "No parameters matching",
                    paste(param_rows$parameter, collapse = ", "),
                    "found in samples for test",
                    i
                ))
                return(NULL)
            }

            # Construct label - extract all RHS terms including random effects
            # Use deparse for robustness
            formula_str <- paste(deparse(test_formula), collapse = " ")
            rhs_full <- sub("^[^~]+~\\s*", "", formula_str)
            all_terms <- trimws(strsplit(rhs_full, "\\+")[[1]])
            cond_terms <- all_terms[all_terms != test_var]

            test_str_base <- paste0(
                response,
                " _||_ ",
                test_var,
                if (length(cond_terms) > 0) {
                    paste0(" | {", paste(cond_terms, collapse = ","), "}")
                } else {
                    " | {} "
                }
            )
            
            test_scale <- attr(test_formula, "scale")

            # Process each matched parameter and return a data frame for this test
            test_results <- lapply(matched_params, function(param_name) {
                # Subset to just the parameter of interest
                sub_samples <- res_i$samples[, param_name, drop = FALSE]

                # Summarize only this parameter
                summ_i <- summary(sub_samples, quantiles = quantiles_req)

                # Handle edge case: single parameter returns vector, not matrix
                if (!is.matrix(summ_i$statistics)) {
                    param_col_name <- colnames(sub_samples[[1]])[1]
                    summ_i$statistics <- matrix(
                        summ_i$statistics,
                        nrow = 1,
                        dimnames = list(
                            param_col_name,
                            names(summ_i$statistics)
                        )
                    )
                    summ_i$quantiles <- matrix(
                        summ_i$quantiles,
                        nrow = 1,
                        dimnames = list(param_col_name, names(summ_i$quantiles))
                    )
                }

                # Extract statistics
                if (param_name %in% rownames(summ_i$quantiles)) {
                    est <- summ_i$statistics[param_name, "Mean"]
                    lower <- summ_i$quantiles[param_name, 1]
                    upper <- summ_i$quantiles[param_name, 3]

                    # Diagnostics (locally computed for this chain list)
                    n_chains_i <- coda::nchain(sub_samples)
                    var_names_all_i <- if (!is.null(res_i$samples)) colnames(res_i$samples[[1]]) else character(0)
                    k_cols_i <- grep("^K_tree_", var_names_all_i, value = TRUE)
                    is_ens_i <- FALSE
                    p_rhat <- NA_real_
                    p_rhat_max <- NA_real_
                    p_neff <- NA_real_

                    if (length(k_cols_i) > 0 && n_chains_i > 1) {
                        k_col_i <- k_cols_i[1]
                        chain_k_vals <- vapply(res_i$samples, function(ch) round(mean(as.numeric(ch[, k_col_i]), na.rm = TRUE)), numeric(1))
                        chain_k_sd <- vapply(res_i$samples, function(ch) stats::sd(as.numeric(ch[, k_col_i]), na.rm = TRUE), numeric(1))
                        tab_k <- table(chain_k_vals)
                        if (all(chain_k_sd == 0) && length(tab_k) > 1) {
                            is_ens_i <- TRUE
                            unique_trees <- sort(unique(chain_k_vals))
                            tree_rhats <- numeric(0)
                            p_ess_sum <- 0
                            for (tk in unique_trees) {
                                c_idx <- which(chain_k_vals == tk)
                                if (length(c_idx) >= 1) {
                                    sub_tk <- sub_samples[c_idx]
                                    ess_tk <- tryCatch(coda::effectiveSize(sub_tk)[param_name], error = function(e) NA_real_)
                                    if (!is.na(ess_tk) && is.finite(ess_tk)) p_ess_sum <- p_ess_sum + ess_tk
                                }
                                if (length(c_idx) >= 2) {
                                    sub_tk <- sub_samples[c_idx]
                                    gd_tk <- tryCatch(coda::gelman.diag(sub_tk, multivariate = FALSE)$psrf[param_name, 1], error = function(e) NA_real_)
                                    if (!is.na(gd_tk) && is.finite(gd_tk)) tree_rhats <- c(tree_rhats, gd_tk)
                                }
                            }
                            if (length(tree_rhats) > 0) {
                                p_rhat <- mean(tree_rhats, na.rm = TRUE)
                                p_rhat_max <- max(tree_rhats, na.rm = TRUE)
                            }
                            if (p_ess_sum > 0) {
                                p_neff <- p_ess_sum
                            }
                        }
                    }

                    if (!is_ens_i && n_chains_i > 1) {
                        p_rhat <- tryCatch(
                            {
                                coda::gelman.diag(
                                    sub_samples,
                                    multivariate = FALSE
                                )$psrf[param_name, 1]
                            },
                            error = function(e) NA_real_
                        )
                        eff_size_i <- tryCatch(
                            {
                                coda::effectiveSize(sub_samples)
                            },
                            error = function(e) NULL
                        )
                        if (!is.null(eff_size_i) && param_name %in% names(eff_size_i)) {
                            p_neff <- eff_size_i[param_name]
                        }
                    }
                    
                    p_rope <- NA_real_
                    if (!is.null(rope)) {
                        fam_i <- if (!is.null(object$family) && !is.null(response) && response %in% names(object$family)) object$family[[response]] else "gaussian"
                        r_interval <- resolve_rope_for_param(param_name, resp = response, fam = fam_i, rope_spec = rope, standardized = is_std)
                        sub_samples_mat <- as.matrix(sub_samples)
                        p_rope <- mean(sub_samples_mat > r_interval[1] & sub_samples_mat < r_interval[2])
                    }

                    res_row <- data.frame(
                        Test = test_str_base,
                        Parameter = param_name,
                        Estimate = round(est, 3),
                        LowerCI = round(lower, 3),
                        UpperCI = round(upper, 3),
                        Rhat = round(p_rhat, 3),
                        Rhat_max = if (!is.na(p_rhat_max)) round(p_rhat_max, 3) else NA_real_,
                        n.eff = round(p_neff, 0),
                        Scale = if (!is.null(test_scale)) test_scale else NA_character_,
                        stringsAsFactors = FALSE
                    )
                    
                    if (!is.null(rope)) {
                        res_row$P_ROPE <- paste0(format(round(100 * p_rope, 2), nsmall = 2, trim = TRUE), "%")
                    }
                    
                    return(res_row)
                }
                return(NULL)
            })

            # Bind all matched parameters for this test
            return(do.call(rbind, test_results))
        })

        if (is.null(results_list) || length(results_list) == 0 || all(vapply(results_list, is.null, logical(1)))) {
            results <- NULL
        } else {
            results <- do.call(rbind, results_list)
        }

        # Store components in list instead of printing
        out <- list(
            type = "dsep",
            results = results,
            standardized = is_std,
            failed = failed_tests
        )
        class(out) <- "summary.because"
        return(out)
    } else {
        # Determine target parameters for diagnostics / summary:
        # If show_nodes is FALSE, restrict to structural (and optionally random u_*) parameters
        var_names_all <- colnames(object$samples[[1]])
        k_cols <- grep("^K_tree_", var_names_all, value = TRUE)
        if (show_random && !any(grepl("^u_", var_names_all))) {
            warning(
                "No random effect estimates (u_*) were found in model samples. ",
                "If this model includes random effects, refit with monitor = 'all' ",
                "(or include the specific 'u_*' parameter names in monitor) to inspect them."
            )
        }
        target_vars <- if (!show_nodes) {
            pat <- if (show_random) {
                "^(alpha|beta|sigma|tau|lambda|rho|psi|r_|cutpoint|u_)"
            } else {
                "^(alpha|beta|sigma|tau|lambda|rho|psi|r_|cutpoint)"
            }
            matched <- var_names_all[grepl(pat, var_names_all) |
                                         var_names_all %in% marked_model_params(object)]
            if (show_random) {
                # Prefer scaled random effects (u_*) over auxiliary standard-normal u_std_* draws
                u_nonstd <- matched[grepl("^u_", matched) & !grepl("^u_std_", matched)]
                if (length(u_nonstd) > 0) {
                    matched <- matched[!grepl("^u_std_", matched)]
                }
            }
            matched
        } else {
            var_names_all
        }
        target_vars <- setdiff(target_vars, k_cols)
        if (length(target_vars) == 0) target_vars <- var_names_all

        # Standard summary
        # Reuse stored summary only when it covers all requested target_vars
        cached_ok <- !is.null(object$summary) && prob == 0.95
        if (cached_ok && (show_nodes || show_random)) {
            cached_rows <- if (is.matrix(object$summary$statistics)) {
                rownames(object$summary$statistics)
            } else {
                character(0)
            }
            if (length(setdiff(target_vars, cached_rows)) > 0) {
                cached_ok <- FALSE
            }
        }
        if (cached_ok) {
            summ <- object$summary
        } else {
            sub_samps <- if (!show_nodes) object$samples[, target_vars, drop = FALSE] else object$samples
            summ <- summary(sub_samps, quantiles = quantiles_req, ...)
            if (!is.matrix(summ$statistics)) {
                single_nm <- colnames(sub_samps[[1]])[1]
                summ$statistics <- matrix(
                    summ$statistics,
                    nrow = 1,
                    dimnames = list(single_nm, names(summ$statistics))
                )
                summ$quantiles <- matrix(
                    summ$quantiles,
                    nrow = 1,
                    dimnames = list(single_nm, names(summ$quantiles))
                )
            }
        }

        # Calculate convergence diagnostics
        n_chains <- coda::nchain(object$samples)

        # Gelman-Rubin diagnostic (Rhat and Rhat_max)
        rhat <- NULL
        rhat_max <- NULL
        eff_size <- NULL

        if ("Rhat" %in% colnames(summ$statistics)) {
            rhat <- summ$statistics[, "Rhat"]
            names(rhat) <- rownames(summ$statistics)
        }
        if ("Rhat_max" %in% colnames(summ$statistics)) {
            rhat_max <- summ$statistics[, "Rhat_max"]
            names(rhat_max) <- rownames(summ$statistics)
        }
        if ("n.eff" %in% colnames(summ$statistics)) {
            eff_size <- summ$statistics[, "n.eff"]
            names(eff_size) <- rownames(summ$statistics)
        }

        if ((is.null(rhat) || is.null(rhat_max) || is.null(eff_size)) && n_chains > 1) {
            # Check if this is a multiPhylo ensemble run (e.g., from JAGS/NIMBLE/NumPyro)
            is_ens_samples <- FALSE
            if (length(k_cols) > 0) {
                k_col <- k_cols[1]
                chain_k_vals <- vapply(object$samples, function(ch) round(mean(as.numeric(ch[, k_col]), na.rm = TRUE)), numeric(1))
                chain_k_sd <- vapply(object$samples, function(ch) stats::sd(as.numeric(ch[, k_col]), na.rm = TRUE), numeric(1))
                tab_k <- table(chain_k_vals)
                if (all(chain_k_sd == 0) && length(tab_k) > 1 && all(tab_k >= 2)) {
                    is_ens_samples <- TRUE
                    calc_rhat_vec <- function(mat_list) {
                        m <- length(mat_list)
                        if (m < 2) return(NA_real_)
                        n <- length(mat_list[[1]])
                        if (n < 2) return(NA_real_)
                        c_means <- vapply(mat_list, mean, numeric(1), na.rm = TRUE)
                        c_vars  <- vapply(mat_list, stats::var, numeric(1), na.rm = TRUE)
                        W <- mean(c_vars, na.rm = TRUE)
                        B <- n * stats::var(c_means, na.rm = TRUE)
                        if (is.na(W) || W <= 1e-12) return(1.0)
                        var_plus <- ((n - 1) / n) * W + (1 / n) * B
                        sqrt(var_plus / W)
                    }
                    rhat <- stats::setNames(rep(NA_real_, length(var_names_all)), var_names_all)
                    rhat_max <- stats::setNames(rep(NA_real_, length(var_names_all)), var_names_all)
                    rhat_tree <- stats::setNames(rep(NA_real_, length(var_names_all)), var_names_all)
                    tree_ess_sum <- stats::setNames(rep(0, length(var_names_all)), var_names_all)
                    unique_trees <- sort(unique(chain_k_vals))

                    # Precompute effectiveSize ONCE per tree for target_vars (fast vectorized call)
                    tree_ess_mat <- matrix(0, nrow = length(unique_trees), ncol = length(target_vars),
                                           dimnames = list(as.character(unique_trees), target_vars))
                    for (tk_idx in seq_along(unique_trees)) {
                        tk <- unique_trees[tk_idx]
                        c_idx <- which(chain_k_vals == tk)
                        if (length(c_idx) >= 1) {
                            sub_tk <- object$samples[c_idx]
                            sub_target <- sub_tk[, intersect(target_vars, colnames(sub_tk[[1]])), drop = FALSE]
                            ess_tk <- tryCatch(coda::effectiveSize(sub_target), error = function(e) NULL)
                            if (!is.null(ess_tk)) {
                                tree_ess_mat[tk_idx, names(ess_tk)] <- ess_tk
                            }
                        }
                    }

                    # Compute Rhat, Rhat_max and sum ESS only across target_vars
                    for (pname in target_vars) {
                        p_idx <- match(pname, var_names_all)
                        tree_rhats <- numeric(0)
                        for (tk_idx in seq_along(unique_trees)) {
                            tk <- unique_trees[tk_idx]
                            c_idx <- which(chain_k_vals == tk)
                            if (length(c_idx) >= 2) {
                                sub_vecs <- lapply(c_idx, function(ci) as.numeric(object$samples[[ci]][, p_idx]))
                                gd <- calc_rhat_vec(sub_vecs)
                                if (is.finite(gd)) tree_rhats <- c(tree_rhats, gd)
                            }
                        }
                        if (length(tree_rhats) > 0) {
                            rhat[pname] <- mean(tree_rhats, na.rm = TRUE)
                            rhat_max[pname] <- max(tree_rhats, na.rm = TRUE)
                        }
                        p_ess_sum <- sum(tree_ess_mat[, pname], na.rm = TRUE)
                        if (p_ess_sum > 0) tree_ess_sum[pname] <- p_ess_sum
                        all_vecs <- lapply(seq_along(object$samples), function(ci) as.numeric(object$samples[[ci]][, p_idx]))
                        rhat_tree[pname] <- calc_rhat_vec(all_vecs)
                    }
                    eff_size <- tree_ess_sum
                }
            }
            if (!is_ens_samples) {
                # Target variables for standard model
                sub_target <- object$samples[, intersect(target_vars, var_names_all), drop = FALSE]
                if (is.null(eff_size)) {
                    eff_size <- tryCatch(coda::effectiveSize(sub_target), error = function(e) NULL)
                }
                if (is.null(rhat)) {
                    rhat <- tryCatch(
                        coda::gelman.diag(sub_target, multivariate = FALSE)$psrf[, 1],
                        error = function(e) return(NULL)
                    )
                }
            }
        }

        # Combine statistics with diagnostics
        stats_table <- summ$statistics[,
            c("Mean", "SD", "Naive SE", "Time-series SE"),
            drop = FALSE
        ]
        
        if (all(c(lower_name, med_name, upper_name) %in% colnames(summ$quantiles))) {
            quant_table <- summ$quantiles[, c(lower_name, med_name, upper_name), drop = FALSE]
        } else {
            fallback_cols <- min(3, ncol(summ$quantiles))
            quant_table <- summ$quantiles[, 1:fallback_cols, drop = FALSE]
        }

        # Create combined table
        combined <- cbind(stats_table, quant_table)

        # Smart Filtering: Hide internal deterministic parameters by default
        if (!show_internal) {
            # Identify internal deterministic link parameters (e.g. beta_*_det_*)
            internal_idx <- grep("^beta_.*(_det_|_1_times_)", rownames(combined))

            if (length(internal_idx) > 0) {
                combined <- combined[-internal_idx, , drop = FALSE]
            }

            # Filter redundant variance components for latent indicator variables (MAG approach)
            mag_cors <- object$induced_correlations %||% object$input$induced_correlations %||% object$induced_cors
            mag_vars <- character(0)
            if (!is.null(mag_cors) && length(mag_cors) > 0) {
                mag_vars <- unique(unlist(mag_cors))
            } else {
                # Fallback: detect participating variables from rho_* parameters in the model
                rho_params <- grep("^rho_", rownames(combined), value = TRUE)
                if (length(rho_params) > 0) {
                    resp_vars <- if (!is.null(object$equations)) {
                        unique(vapply(object$equations, function(eq) as.character(all.vars(eq[[2]])[1]), character(1)))
                    } else character(0)
                    for (rp in rho_params) {
                        clean_rp <- sub("^rho_", "", rp)
                        if (length(resp_vars) > 0) {
                            matched <- resp_vars[vapply(resp_vars, function(v) grepl(paste0("(^|_)", v, "(_|$)"), clean_rp), logical(1))]
                            mag_vars <- unique(c(mag_vars, matched))
                        } else {
                            parts <- strsplit(clean_rp, "_")[[1]]
                            mag_vars <- unique(c(mag_vars, parts))
                        }
                    }
                }
            }

            if (length(mag_vars) > 0) {
                # Only drop variance components for mag_vars that are pure indicators (no substantive predictors)
                pure_mag_vars <- mag_vars
                if (!is.null(object$equations)) {
                    pure_mag_vars <- vapply(mag_vars, function(v) {
                        matching_eqs <- vapply(object$equations, function(eq) {
                            resp <- as.character(eq[[2]])[1]
                            if (resp != v) return(FALSE)
                            rhs_vars <- all.vars(eq[[3]])
                            length(setdiff(rhs_vars, c("1", object$latent))) == 0
                        }, logical(1))
                        any(matching_eqs)
                    }, logical(1))
                    pure_mag_vars <- mag_vars[pure_mag_vars]
                }

                for (mv in pure_mag_vars) {
                    drop_pats <- c(
                        paste0("^sigma_", mv, "$"),
                        paste0("^sigma_tot_", mv, "$"),
                        paste0("^sigma_shared_", mv, "$"),
                        paste0("^sigma_", mv, "_(?!res$)[a-zA-Z0-9]+$"),
                        paste0("^sigma_(?!obs_|res_)[a-zA-Z0-9]+_", mv, "$"),
                        paste0("^sigma_", mv, "_res$"),
                        paste0("^lambda_", mv, "(_|$)")
                    )
                    for (dp in drop_pats) {
                        drop_idx <- grep(dp, rownames(combined), perl = TRUE)
                        if (length(drop_idx) > 0) {
                            combined <- combined[-drop_idx, , drop = FALSE]
                        }
                    }
                }
            }
        }

        # Filter Nodes (e.g. Age[1], Rank[5]...)
        # Heuristic: Parameters that overlap with variable names in the data/model, usually indexed.
        # We want to keep 'alpha...', 'beta...', 'sigma...', 'tau...', 'lambda...', 'cutpoint...'
        # We want to hide 'Age[...]', 'Rank[...]' if they are monitored nodes.
        if (!show_nodes) {
            # Keep standard structural prefixes
            # We filter OUT things that look like nodes if they are not structural.

            is_structural <- grepl(
                "^(alpha|beta|sigma|tau|lambda|rho|psi|r_|cutpoint)",
                rownames(combined)
            ) | rownames(combined) %in% marked_model_params(object)
            is_random <- grepl("^u_", rownames(combined))

            # If show_nodes=FALSE, we hide things that are NOT structural and NOT random (unless show_random is on)
            to_keep <- is_structural

            if (show_random) {
                to_keep <- to_keep | is_random
            }

            # Note: Internal parameters (beta_..._det_...) were filtered earlier if show_internal=FALSE.
            # However, if show_internal=TRUE, they start with 'beta', so is_structural keeps them. Perfect.

            combined <- combined[to_keep, , drop = FALSE]
        }

        # Add Rhat and Rhat_max if available
        if (!is.null(rhat)) {
            # Ensure alignment
            rhat_aligned <- rhat[rownames(combined)]
            combined <- cbind(combined, Rhat = rhat_aligned)
        }
        if (exists("rhat_max") && !is.null(rhat_max)) {
            rhat_max_aligned <- rhat_max[rownames(combined)]
            combined <- cbind(combined, Rhat_max = rhat_max_aligned)
        }

        # Add n.eff if available
        if (!is.null(eff_size)) {
            eff_aligned <- eff_size[rownames(combined)]
            combined <- cbind(combined, n.eff = eff_aligned)
        }

        # Round output for cleaner display
        # Mean, SD, SE, quantiles: 3 decimal places
        # Rhat, Rhat_max: 3 decimal places
        # n.eff: 0 decimal places (integer)
        cols_to_round_3 <- intersect(
            colnames(combined),
            c(
                "Mean",
                "SD",
                "Naive SE",
                "Time-series SE",
                colnames(quant_table),
                "Rhat",
                "Rhat_max"
            )
        )
        for (col in cols_to_round_3) {
            combined[, col] <- round(combined[, col], 3)
        }
        if ("n.eff" %in% colnames(combined)) {
            combined[, "n.eff"] <- round(combined[, "n.eff"], 0)
        }

        # Add P_ROPE if requested
        rope_info <- NULL
        if (!is.null(rope)) {
            all_samps <- as.matrix(object$samples)
            p_rope_vals <- numeric(nrow(combined))
            rope_resolved_list <- list()

            for (i in seq_along(p_rope_vals)) {
                param_name <- rownames(combined)[i]
                if (param_name %in% colnames(all_samps)) {
                    resp_i <- NULL
                    fam_i  <- "gaussian"
                    if (!is.null(object$parameter_map)) {
                        p_base <- gsub("\\[\\d+\\]$", "", param_name)
                        p_match <- object$parameter_map[object$parameter_map$parameter == p_base |
                                                       paste0(object$parameter_map$parameter, "[]") == p_base, ]
                        if (nrow(p_match) > 0) {
                            resp_i <- p_match$response[1]
                        }
                    }
                    if (!is.null(resp_i) && !is.null(object$family) && resp_i %in% names(object$family)) {
                        fam_i <- object$family[[resp_i]]
                    }

                    r_interval <- resolve_rope_for_param(param_name, resp = resp_i, fam = fam_i, rope_spec = rope, standardized = is_std)
                    s_col <- all_samps[, param_name]
                    p_rope_vals[i] <- mean(s_col > r_interval[1] & s_col < r_interval[2])

                    if (!is.null(resp_i)) {
                        rope_resolved_list[[length(rope_resolved_list) + 1]] <- data.frame(
                            Parameter = param_name,
                            Response  = resp_i,
                            Family    = fam_i,
                            r_min     = r_interval[1],
                            r_max     = r_interval[2],
                            stringsAsFactors = FALSE
                        )
                    }
                } else {
                    p_rope_vals[i] <- NA
                }
            }
            # Add to combined
            combined <- cbind(combined, P_ROPE = paste0(format(round(100 * p_rope_vals, 2), nsmall = 2, trim = TRUE), "%"))

            if (length(rope_resolved_list) > 0) {
                res_df <- do.call(rbind, rope_resolved_list)
                rope_info <- explain_rope_spec(res_df, data = object$data %||% object$original_data, standardized = is_std)
            }
        }

        # Store components in list instead of printing
        out <- list(
            type = "standard",
            standardized = is_std,
            results = combined,
            DIC = object$DIC,
            WAIC = object$WAIC,
            rope_info = rope_info
        )
        class(out) <- "summary.because"
        return(out)
    }
}

#' Print Summary for Because Model
#'
#' @param x A summary object of class \code{"summary.because"}.
#' @param ... Additional arguments.
#'
#' @keywords internal
#' @export
print.summary.because <- function(x, ...) {
    if (x$type == "dsep") {
        results <- x$results
        cat("d-separation Tests\n")
        cat("==================\n\n")

        if (length(x$failed) > 0) {
            cat(sprintf(
                "WARNING: %d test(s) failed to run and are not shown below:\n",
                length(x$failed)
            ))
            for (f in x$failed) cat("  ", f, "\n", sep = "")
            cat("\n")
        }
        
        has_results <- !is.null(results) && is.data.frame(results) && nrow(results) > 0

        if (!has_results) {
            cat("No test results found. Check if tests were skipped or all d-sep sub-models failed.\n\n")
            return(invisible(x))
        }

        # Print each test on a separate block
        for (i in seq_len(nrow(results))) {
            header <- paste0("Test: ", results$Test[i])
            if ("Scale" %in% names(results) && !is.na(results$Scale[i])) {
               header <- paste0(header, " [Scale: ", results$Scale[i], "]")
            }
            cat(header, "\n")
            # Print stats row without the Test and Scale columns
            cols_to_hide <- c("Test", "Scale")
            if ("Rhat_max" %in% names(results) && all(is.na(results$Rhat_max))) {
                cols_to_hide <- c(cols_to_hide, "Rhat_max")
            }
            print(results[i, !(names(results) %in% cols_to_hide)], row.names = FALSE)
            cat("\n")
            cat("\n")
        }
        if (isTRUE(x$standardized)) {
            cat("Note: d-separation tests are evaluated on the standardized scale (latent liability for non-Gaussian links).\n\n")
        }
    } else {
        # Standard summary
        print(x$results, quote = FALSE)

        if (isTRUE(x$standardized)) {
            cat("\nNote: Model is standardized. All path coefficients are evaluated on a common standard deviation scale (latent liability scale for non-Gaussian links).\n")
        }

        if ("Rhat_max" %in% colnames(x$results)) {
            cat("\nNote: Rhat is the mean within-tree Gelman-Rubin diagnostic; Rhat_max is the worst-case (maximum) across candidate trees.\n")
        }

        if (!is.null(x$rope_info) && length(x$rope_info$lines) > 0) {
            cat("\nRegion of Practical Equivalence (ROPE):\n")
            for (line in x$rope_info$lines) {
                cat("  \u{2022} ", line, "\n", sep = "")
            }
            if (!is.null(x$rope_info$note)) {
                cat("  ", x$rope_info$note, "\n", sep = "")
            }
        }

        if (!is.null(x$DIC)) {
            cat("\nDIC:\n")
            print(x$DIC)
        }

        if (!is.null(x$WAIC)) {
            cat("\nWAIC:\n")
            print(x$WAIC)
        }
    }
    invisible(x)
}

# Parameters declared by custom families (because_family() extra_priors),
# which the model code marks with "# monitor".
#' @noRd
marked_model_params <- function(object) {
  code <- object$model_code
  if (is.null(code) || !is.character(code)) return(character(0))
  lines <- grep("#\\s*monitor\\s*$", unlist(strsplit(code, "\n")), value = TRUE)
  m <- regmatches(lines, regexec("^\\s*([A-Za-z0-9_.]+)\\s*(<-|~)", lines))
  unique(vapply(m[lengths(m) > 1], `[`, character(1), 2))
}

# Which entries of `predictors` (parameter_map$predictor of a d-sep sub-model)
# belong to the tested variable `test_var`: its own name, its sanitised name,
# or its dummy columns. Prefix matches are a last resort and never claim a
# predictor that belongs to another variable in the test formula.
#' @noRd
.dsep_test_predictor <- function(predictors, test_var, other_vars = character(0),
                                 cat_vars = NULL) {
  predictors <- as.character(predictors)
  tv <- unique(c(test_var, sanitize_term_name(test_var[1])))
  known <- c(tv, cat_vars[[test_var]]$dummies)
  exact <- predictors %in% known
  if (any(exact)) return(exact)

  prefixed <- Reduce(`|`, lapply(tv, function(v) startsWith(predictors, paste0(v, "_"))))
  others <- as.character(other_vars)
  others <- setdiff(unique(c(others, vapply(others, sanitize_term_name, character(1)))), tv)
  if (length(others) > 0) {
    owned_by_other <- Reduce(`|`, lapply(others, function(o) {
      predictors == o | (nchar(o) > max(nchar(tv)) & startsWith(predictors, paste0(o, "_")))
    }))
    prefixed <- prefixed & !owned_by_other
  }
  prefixed
}

# Escape regular-expression metacharacters so a name is matched literally.
#' @noRd
.regex_escape <- function(x) {
  gsub("([][{}()+*^$|\\\\?.])", "\\\\\\1", x)
}
