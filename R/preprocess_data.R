#' Preprocess data and arguments for because()
#'
#' @param data The input data frame or list
#' @param equations The equations list
#' @param distribution The deprecated distribution arg
#' @param family The family arg
#' @param structure The structure arg
#' @return A list containing cleaned variables
#' @noRd
preprocess_because_args <- function(data, equations, distribution, family, structure) {
  # Input validation
  if (is.null(data)) {
    stop("Argument 'data' must be provided.")
  }
  if (is.null(equations)) {
    stop("Argument 'equations' must be provided.")
  }

  # --- Clean Data: Ensure matrix (e.g. from scale()) is a data.frame ---
  if (is.matrix(data)) {
    data <- as.data.frame(data)
  }

  # --- Clean Data: Coerce 1D matrices (e.g., from scale()) to vectors ---
  scale_info <- list()
  if (is.data.frame(data)) {
    for (nm in names(data)) {
      if (!is.null(attr(data[[nm]], "scaled:center"))) {
        scale_info[[nm]] <- list(
          center = attr(data[[nm]], "scaled:center"),
          scale = attr(data[[nm]], "scaled:scale")
        )
      }
      if (is.matrix(data[[nm]]) && ncol(data[[nm]]) == 1) {
        data[[nm]] <- as.numeric(data[[nm]])
      }
    }
  } else if (is.list(data)) {
    for (df_name in names(data)) {
      if (is.data.frame(data[[df_name]])) {
        for (nm in names(data[[df_name]])) {
          if (!is.null(attr(data[[df_name]][[nm]], "scaled:center"))) {
            scale_info[[nm]] <- list(
              center = attr(data[[df_name]][[nm]], "scaled:center"),
              scale = attr(data[[df_name]][[nm]], "scaled:scale")
            )
          }
          if (is.matrix(data[[df_name]][[nm]]) && ncol(data[[df_name]][[nm]]) == 1) {
            data[[df_name]][[nm]] <- as.numeric(data[[df_name]][[nm]])
          }
        }
      }
    }
  }

  # --- Backward Compatibility: distribution -> family ---
  if (!is.null(distribution)) {
    warning(
      "Argument 'distribution' is deprecated and will be removed in future versions. Please use 'family' instead."
    )
    if (is.null(family)) {
      family <- distribution
    }
  }

  # --- Family Object Normalization (Custom Families Support) ---
  family_objects <- list()
  if (!is.null(family)) {
    if (inherits(family, "because_family")) {
      family_objects[["_default"]] <- family
      family <- setNames(family$family, "_default")
    } else if (is.list(family) && !is.null(names(family))) {
      for (nm in names(family)) {
        if (inherits(family[[nm]], "because_family")) {
          family_objects[[nm]] <- family[[nm]]
          family[[nm]] <- family[[nm]]$family
        }
      }
      family <- unlist(family)
    }
    
    supported_families <- c(
      "gaussian", "normal", "poisson", "negbinomial", "zip", "zinb", 
      "binomial", "bernoulli", "multinomial", "ordinal"
    )
    
    for (node_name in names(family)) {
      specified_dist <- tolower(family[[node_name]])
      if (!(specified_dist %in% supported_families)) {
        fam_cls <- paste0("because_family_", specified_dist)
        # Probe whether any loaded namespace provides jags_family_definition for
        # this class.  getS3method() only searches registered namespaces, which
        # misses packages loaded via devtools::load_all() during testing.
        # We therefore also scan all attached/loaded environments for the method.
        has_ext <- !is.null(utils::getS3method("jags_family_definition", fam_cls, optional = TRUE)) ||
          !is.null(utils::getS3method("jags_family_likelihood", fam_cls, optional = TRUE))
        if (!has_ext) {
          method_name <- paste0("jags_family_definition.", fam_cls)
          has_ext <- exists(method_name, mode = "function", inherits = TRUE) ||
            any(vapply(loadedNamespaces(), function(ns) {
              tryCatch(
                !is.null(get(method_name, envir = asNamespace(ns), inherits = FALSE)),
                error = function(e) FALSE
              )
            }, logical(1)))
        }
        if (!has_ext) {
          stop(
            sprintf(
              "Error: The distribution family '%s' specified for node '%s' is not supported in 'because'. Supported families are: %s.",
              specified_dist, node_name, paste(supported_families, collapse = ", ")
            ),
            call. = FALSE
          )
        }
      }
    }
  }

  # Aliases: "bernoulli" is the binomial (0/1) family and "normal" is
  # gaussian. The model builders only know the canonical names, so an alias
  # used to fail with "Unknown distribution or missing module".
  if (!is.null(family)) {
    fam_names <- names(family)
    family <- vapply(as.character(family), function(f) {
      switch(tolower(f), bernoulli = "binomial", normal = "gaussian", f)
    }, character(1), USE.NAMES = FALSE)
    names(family) <- fam_names
  }

  family_obj <- family
  if (!is.null(family)) {
    for (f in unique(tolower(unlist(family)))) {
      class(family_obj) <- unique(c(paste0("because_family_", f), class(family_obj)))
    }
  }
  structure_obj <- structure
  if (!is.null(structure)) {
    class(structure_obj) <- c("because_structure", class(structure_obj))
  }

  equations <- normalize_equations_hook(family_obj, equations, data = data)

  return(list(
    data = data,
    scale_info = scale_info,
    family = family,
    family_objects = family_objects,
    family_obj = family_obj,
    structure_obj = structure_obj,
    equations = equations
  ))
}

#' Preprocess categorical variables (character/factor) to integer codes and dummies
#'
#' @param data A data.frame or list of data.frames
#' @param quiet Logical; whether to suppress informational messages
#' @return The modified data object with categorical_vars attribute
#' @keywords internal
preprocess_categorical_vars <- function(
  data,
  target_vars = NULL,
  dummy_vars = NULL,
  exclude_cols = NULL,
  quiet = FALSE,
  expand_ordered = FALSE
) {
  if (is.null(data)) {
    return(NULL)
  }

  # Recursively process lists of data frames (hierarchical data)
  if (is.list(data) && !is.data.frame(data)) {
    all_cat_vars <- list()

    # Process each element (usually levels in hierarchy)
    for (i in seq_along(data)) {
      if (is.data.frame(data[[i]])) {
        processed <- preprocess_categorical_vars(
          data[[i]],
          target_vars = target_vars,
          dummy_vars = dummy_vars,
          exclude_cols = exclude_cols,
          quiet = TRUE, # Suppress output for recursive calls to avoid noise
          expand_ordered = expand_ordered
        )
        data[[i]] <- processed
        # Collect categorical vars metadata
        level_cat_vars <- attr(processed, "categorical_vars")
        if (!is.null(level_cat_vars)) {
          # Use utils::modifyList if available, or manual merge
          for (name in names(level_cat_vars)) {
            all_cat_vars[[name]] <- level_cat_vars[[name]]
          }
        }
      }
    }

    # Attach merged metadata to the top-level list
    attr(data, "categorical_vars") <- all_cat_vars
    return(data)
  }

  # Process single data frame
  if (!is.data.frame(data)) {
    return(data)
  }

  # Determine which columns to check
  check_cols <- if (!is.null(target_vars)) {
    intersect(names(data), target_vars)
  } else {
    names(data)
  }

  if (length(check_cols) == 0) {
    return(data)
  }

  # Detect categorical variables: either by type or if they already have metadata
  cat_metadata <- attr(data, "categorical_vars")
  char_cols <- sapply(check_cols, function(col) {
    x <- data[[col]]
    is.character(x) || is.factor(x) || (!is.null(cat_metadata) && col %in% names(cat_metadata))
  })

  if (any(char_cols)) {
    categorical_vars <- list()
    if (!is.null(attr(data, "categorical_vars"))) {
      categorical_vars <- attr(data, "categorical_vars")
    }

    col_names <- check_cols[char_cols]
    for (col in col_names) {
      if (!is.null(exclude_cols) && col %in% exclude_cols) {
        next
      }

      # Preserve existing categorical metadata if present to keep levels consistent across subsets
      existing_metadata <- categorical_vars[[col]]
      if (!is.null(existing_metadata)) {
        levels <- existing_metadata$levels
        is_ord_prev <- !is.null(existing_metadata$type) && existing_metadata$type == "ordered"
        
        # If already integer/numeric, it's likely already encoded from a previous call.
        # Use integer-to-label mapping to avoid wiping the data with NAs.
        if (is.numeric(data[[col]])) {
          f_vals <- factor(data[[col]], levels = seq_along(levels), labels = levels, ordered = is_ord_prev)
        } else {
          # Use existing levels to ensure integer encoding (1, 2, 3...) remains consistent
          # during d-separation tests on data subsets.
          f_vals <- factor(data[[col]], levels = levels, ordered = is_ord_prev)
        }
      } else {
        # New variable: Convert to factor to discover levels
        f_vals <- factor(data[[col]])
        levels <- levels(f_vals)
      }

      if (length(levels) < 2) {
        if (!quiet) {
          warning(sprintf(
            "Variable '%s' has < 2 levels. Converting to numeric constant.",
            col
          ))
        }
        data[[col]] <- as.numeric(f_vals)
      } else {
        # Store metadata for model expansion
        is_ord <- is.ordered(f_vals)

        if (is.null(existing_metadata)) {
          clean_col <- sanitize_term_name(col)
          if (is_ord) {
            if (expand_ordered) {
              c_mat <- stats::contr.poly(length(levels))
              if (ncol(c_mat) > 2) {
                c_mat <- c_mat[, 1:2, drop = FALSE]
              }
              c_names <- colnames(c_mat)
              c_names[c_names == ".L"] <- "L"
              c_names[c_names == ".Q"] <- "Q"
              c_names[c_names == ".C"] <- "C"
              c_names <- gsub("\\^", "pow", c_names)

              categorical_vars[[col]] <- list(
                levels = levels,
                reference = "Polynomial Contrast",
                dummies = paste0(clean_col, "_", c_names),
                type = "ordered",
                contrasts = c_mat
              )
            } else {
              # Default: Linear only (centered integers)
              categorical_vars[[col]] <- list(
                levels = levels,
                reference = "Numeric (Centered)",
                dummies = paste0(clean_col, "_L"),
                type = "ordered"
              )
            }
          } else {
            clean_levels <- sapply(levels[-1], sanitize_term_name)
            categorical_vars[[col]] <- list(
              levels = levels,
              reference = levels[1],
              dummies = paste0(clean_col, "_", clean_levels),
              type = "unordered"
            )
          }
        } else {
          # Update existing metadata if needed
          clean_col <- sanitize_term_name(col)
          if (is_ord && is.null(existing_metadata$contrasts) && expand_ordered) {
            c_mat <- stats::contr.poly(length(levels))
            if (ncol(c_mat) > 2) {
              c_mat <- c_mat[, 1:2, drop = FALSE]
            }
            c_names <- colnames(c_mat)
            c_names[c_names == ".L"] <- "L"
            c_names[c_names == ".Q"] <- "Q"
            c_names[c_names == ".C"] <- "C"
            c_names <- gsub("\\^", "pow", c_names)

            categorical_vars[[col]]$reference <- "Polynomial Contrast"
            categorical_vars[[col]]$dummies <- paste0(clean_col, "_", c_names)
            categorical_vars[[col]]$type <- "ordered"
            categorical_vars[[col]]$contrasts <- c_mat
          } else if (is_ord && is.null(existing_metadata$dummies) && !expand_ordered) {
            categorical_vars[[col]]$reference <- "Numeric (Centered)"
            categorical_vars[[col]]$dummies <- paste0(clean_col, "_L")
            categorical_vars[[col]]$type <- "ordered"
          }
        }

        # Convert to integer codes for the model engine
        data[[col]] <- as.integer(f_vals)

        # Generate Dummy Variables explicitly ONLY if requested
        if (is.null(dummy_vars) || col %in% dummy_vars) {
          dummies <- categorical_vars[[col]]$dummies

          if (!quiet && length(levels) > 500) {
            message(sprintf(
              "Generating %d dummy variables for '%s'... this may take a moment.",
              length(levels) - 1,
              col
            ))
          }
          if (is_ord) {
            if (expand_ordered) {
              c_mat <- categorical_vars[[col]]$contrasts
              for (k in seq_along(dummies)) {
                data[[dummies[k]]] <- c_mat[data[[col]], k]
              }
            } else {
              # Linear centered (dummy name is col_L)
              raw_codes <- data[[col]]
              data[[dummies[1]]] <- raw_codes - mean(raw_codes, na.rm = TRUE)
            }
          } else {
            for (k in 2:length(levels)) {
              lev_name <- levels[k]
              dummy_col_name <- dummies[k - 1]
              # Create binary column: 1 if matches this level, 0 if not (NAs remain NA)
              data[[dummy_col_name]] <- as.numeric(data[[col]] == k)
            }
          }
        }

        if (!quiet) {
          message(sprintf(
            "Converted categorical '%s' to integers (1..%d). Reference: '%s'%s",
            col,
            length(levels),
            levels[1],
            if (is.null(dummy_vars) || col %in% dummy_vars) {
              ""
            } else {
              " (Dummies skipped)"
            }
          ))
        }
      }
    }
    attr(data, "categorical_vars") <- categorical_vars
  }

  return(data)
}


#' Collect and Filter Model Data
#'
#' @noRd
collect_and_filter_model_data <- function(
  data,
  equations,
  random,
  id_col,
  link_vars,
  family,
  variability,
  expand_ordered = FALSE,
  quiet = FALSE,
  structure = NULL
) {
  # 1. Identify all variables used in equations (fixed + random)
  all_eq_vars <- unique(unlist(lapply(equations, all.vars)))

  # 2. Identify variables in global random effects
  global_random_vars <- if (!is.null(random)) {
    if (inherits(random, "formula")) {
      all.vars(random)
    } else {
      unique(unlist(lapply(random, all.vars)))
    }
  } else {
    character(0)
  }

  # 3. Identify categorical predictors that need dummy variables
  parsed_random_temp <- extract_random_effects(equations)
  fixed_eqs_temp <- parsed_random_temp$fixed_equations
  fixed_predictors <- unique(unlist(lapply(fixed_eqs_temp, function(eq) {
    if (length(eq) == 3) all.vars(eq[[3]]) else character(0)
  })))

  # Identify structure alignment / ID columns in data
  structure_id_vars <- character(0)
  if (!is.null(structure)) {
    ref_labels <- tryCatch(get_order_labels_hook(structure), error = function(e) NULL)
    if (is.null(ref_labels)) {
      if (inherits(structure, "phylo") || (!is.atomic(structure) && !is.null(structure$tip.label))) {
        ref_labels <- structure$tip.label
      } else if (inherits(structure, "multiPhylo") || (is.list(structure) && length(structure) > 0 && !is.atomic(structure[[1]]) && !is.null(structure[[1]]$tip.label))) {
        ref_labels <- structure[[1]]$tip.label
      } else if (is.matrix(structure)) {
        ref_labels <- rownames(structure) %||% colnames(structure)
      } else if (is.list(structure) && length(structure) > 0 && is.matrix(structure[[1]])) {
        ref_labels <- rownames(structure[[1]]) %||% colnames(structure[[1]])
      }
    }

    if (!is.null(ref_labels) && length(ref_labels) > 0 && is.data.frame(data)) {
      for (col in names(data)) {
        val <- data[[col]]
        if (is.character(val) || is.factor(val)) {
          val_char <- as.character(val)
          u_val <- unique(val_char[!is.na(val_char)])
          if (length(u_val) > 0 && (sum(u_val %in% ref_labels) / length(u_val) >= 0.5 || sum(ref_labels %in% u_val) / length(ref_labels) >= 0.5)) {
            structure_id_vars <- c(structure_id_vars, col)
          }
        }
      }
    }

    common_id_names <- c("Species", "species", "SP", "sp", "ID", "id", "taxon", "Taxon", "animal", "site", "Site", "tree_id")
    if (is.data.frame(data)) {
      found_common <- intersect(names(data), common_id_names)
      if (length(found_common) > 0) {
        structure_id_vars <- unique(c(structure_id_vars, found_common))
      }
    }
  }

  # 4. Combine all needed variables
  model_vars <- unique(c(
    all_eq_vars,
    global_random_vars,
    id_col,
    structure_id_vars,
    link_vars,
    if (!is.null(family)) names(family),
    if (!is.null(variability)) {
      if (is.character(variability)) {
        variability
      } else {
        names(variability)
      }
    },
    if (!is.null(variability) && is.list(variability)) {
      unlist(lapply(variability, function(v) {
        if (is.list(v)) c(v$se_col, v$obs_col, v$mean_col) else NULL
      }))
    },
    paste0(all_eq_vars, "_se"),
    paste0(all_eq_vars, "_sd"),
    paste0(all_eq_vars, "_obs"),
    paste0(all_eq_vars, "_mean"),
    "N"
  ))

  # 5. Filter data frame early to save memory if it's a data.frame
  if (is.data.frame(data) || (is.list(data) && !is.data.frame(data))) {
    available_vars <- intersect(names(data), model_vars)
    if (length(available_vars) > 0) {
      cat_vars <- attr(data, "categorical_vars")
      if (!is.null(cat_vars)) {
        for (cv in names(cat_vars)) {
          if (cv %in% available_vars) {
            available_vars <- unique(c(available_vars, cat_vars[[cv]]$dummies))
          }
        }
        available_vars <- intersect(names(data), available_vars)
      }

      if (!quiet && length(data) > length(available_vars)) {
        message(sprintf(
          "Filtering data to %d relevant columns (out of %d) to optimize memory.",
          length(available_vars),
          length(data)
        ))
      }
      if (is.data.frame(data)) {
        data <- data[, available_vars, drop = FALSE]
      }
      if (!is.null(cat_vars)) {
        attr(data, "categorical_vars") <- cat_vars
      }
    }
  }

  # Handle user-requested ordinal factors BEFORE categorical expansion
  if (!is.null(family)) {
    for (var in names(family)) {
      if (family[[var]] == "ordinal") {
        if (is.data.frame(data) && var %in% names(data)) {
          if (!is.ordered(data[[var]])) {
            data[[var]] <- factor(data[[var]], ordered = TRUE)
            if (!quiet) message(sprintf("Converted '%s' to ordered factor (family = 'ordinal')", var))
          }
        } else if (is.list(data) && !is.data.frame(data)) {
          for (i in seq_along(data)) {
            if (is.data.frame(data[[i]]) && var %in% names(data[[i]])) {
              if (!is.ordered(data[[i]][[var]])) {
                data[[i]][[var]] <- factor(data[[i]][[var]], ordered = TRUE)
                if (!quiet) message(sprintf("Converted '%s' to ordered factor (family = 'ordinal')", var))
              }
            }
          }
        }
      }
    }
  }

  original_raw_data_before_preprocess <- data

  data <- preprocess_categorical_vars(
    data,
    target_vars = model_vars,
    dummy_vars = fixed_predictors,
    exclude_cols = id_col,
    quiet = quiet,
    expand_ordered = expand_ordered
  )

  list(
    data                                = data,
    original_raw_data_before_preprocess = original_raw_data_before_preprocess,
    fixed_eqs_temp                      = fixed_eqs_temp,
    parsed_random_temp                  = parsed_random_temp,
    global_random_vars                  = global_random_vars,
    fixed_predictors                    = fixed_predictors
  )
}


#' Normalize Global Variability Setting
#'
#' @noRd
normalize_global_variability <- function(variability, equations, random = NULL, id_col = NULL) {
  if (
    !is.null(variability) &&
      is.character(variability) &&
      length(variability) == 1 &&
      is.null(names(variability))
  ) {
    global_type <- variability
    if (global_type %in% c("se", "reps")) {
      message(sprintf(
        "Global variability setting detected: applying '%s' to all variables.",
        global_type
      ))

      all_eq_vars <- unique(unlist(lapply(equations, all.vars)))

      grouping_vars <- character(0)
      if (!is.null(random)) {
        random_list <- if (inherits(random, "formula")) list(random) else random
        for (r in random_list) {
          grouping_vars <- c(grouping_vars, all.vars(r))
        }
      }

      if (!is.null(id_col)) {
        grouping_vars <- c(grouping_vars, id_col)
      }

      target_vars <- setdiff(all_eq_vars, grouping_vars)
      variability <- setNames(
        rep(global_type, length(target_vars)),
        target_vars
      )
    }
  }
  variability
}

