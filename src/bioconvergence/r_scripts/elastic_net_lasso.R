#!/usr/bin/env Rscript
# Elastic Net and Lasso Regression for Microbiome Data
# Modern implementation with robust error handling and logging
#
# Usage:
#   Rscript elastic_net_lasso.R <otu_table> <mapping_file> <output> <cv_measure> <family> <cores>

suppressPackageStartupMessages({
  library(Matrix)
  library(glmnet)
  library(doMC)
  library(methods)
})

# ============================================================================
# Utility Functions
# ============================================================================

log_message <- function(msg, level = "INFO") {
  timestamp <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  cat(sprintf("[%s] [%s] %s\n", timestamp, level, msg), file = stderr())
}

check_required_packages <- function() {
  required <- c("Matrix", "glmnet", "doMC", "methods")
  missing <- character(0)

  for (pkg in required) {
    if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
      missing <- c(missing, pkg)
    }
  }

  if (length(missing) > 0) {
    stop(sprintf("Missing required packages: %s", paste(missing, collapse = ", ")))
  }
}

validate_inputs <- function(args) {
  if (length(args) != 6) {
    stop(paste(
      "Expected 6 arguments, got", length(args),
      "\nUsage: Rscript elastic_net_lasso.R <otu_table> <mapping_file> <output> <cv_measure> <family> <cores>"
    ))
  }

  # Check file existence
  if (!file.exists(args[1])) {
    stop(sprintf("OTU table file not found: %s", args[1]))
  }

  if (!file.exists(args[2])) {
    stop(sprintf("Mapping file not found: %s", args[2]))
  }

  # Validate cores
  cores <- suppressWarnings(as.numeric(args[6]))
  if (is.na(cores) || cores < 1) {
    stop(sprintf("Invalid number of cores: %s (must be >= 1)", args[6]))
  }

  # Validate cv_measure
  valid_measures <- c("deviance", "class", "auc", "mse", "mae")
  if (!(args[4] %in% valid_measures)) {
    stop(sprintf("Invalid cv_measure '%s'. Must be one of: %s", args[4], paste(valid_measures, collapse = ", ")))
  }

  # Validate family
  valid_families <- c("gaussian", "binomial", "poisson", "multinomial")
  if (!(args[5] %in% valid_families)) {
    stop(sprintf("Invalid family '%s'. Must be one of: %s", args[5], paste(valid_families, collapse = ", ")))
  }
}

# ============================================================================
# Data Loading
# ============================================================================

load_data <- function(otu_file, map_file) {
  log_message(sprintf("Loading OTU table from: %s", otu_file))

  # Load OTU table (skip comment line)
  otu_data <- tryCatch(
    read.table(otu_file, header = TRUE, sep = "\t", check.names = FALSE,
               row.names = 1, comment.char = "", skip = 1),
    error = function(e) {
      stop(sprintf("Failed to load OTU table: %s", e$message))
    }
  )

  log_message(sprintf("Loaded %d OTUs × %d columns", nrow(otu_data), ncol(otu_data)))

  # Load mapping file
  log_message(sprintf("Loading mapping file from: %s", map_file))

  metadata <- tryCatch(
    read.table(map_file, header = TRUE, sep = "\t", check.names = TRUE,
               row.names = 1, comment.char = ""),
    error = function(e) {
      stop(sprintf("Failed to load mapping file: %s", e$message))
    }
  )

  log_message(sprintf("Loaded metadata for %d samples", nrow(metadata)))

  # Extract and remove taxonomy
  taxonomy <- NULL
  if ("taxonomy" %in% colnames(otu_data)) {
    taxonomy <- as.matrix(otu_data$taxonomy)
    rownames(taxonomy) <- rownames(otu_data)
    otu_data$taxonomy <- NULL
  }

  # Align samples
  common_samples <- intersect(colnames(otu_data), rownames(metadata))
  if (length(common_samples) == 0) {
    stop("No overlapping samples between OTU table and mapping file")
  }

  otu_subset <- otu_data[, common_samples]
  meta_subset <- metadata[common_samples, ]

  log_message(sprintf("Aligned %d samples", length(common_samples)))

  # Transpose OTU table (samples as rows, OTUs as columns)
  otu_matrix <- t(as.matrix(otu_subset))

  list(
    otu_matrix = otu_matrix,
    metadata = meta_subset,
    taxonomy = taxonomy
  )
}

# ============================================================================
# Elastic Net/Lasso Analysis
# ============================================================================

run_elastic_net <- function(x, y, alpha, method_name, comparison_id, output_file,
                           type_measure, family, taxonomy, group_labels) {
  log_message(sprintf("Running %s (alpha=%.1f)...", method_name, alpha))

  # Cross-validation with LOOCV (nfolds = n_samples)
  cv_fit <- tryCatch(
    cv.glmnet(
      x = x,
      y = y,
      grouped = FALSE,
      nfolds = length(y),
      alpha = alpha,
      parallel = TRUE,
      type.measure = type_measure,
      family = family
    ),
    error = function(e) {
      log_message(sprintf("ERROR in %s: %s", method_name, e$message), "ERROR")
      return(NULL)
    }
  )

  if (is.null(cv_fit)) {
    log_message(sprintf("Skipping %s due to error", method_name), "WARN")
    return(invisible(NULL))
  }

  # Plot CV results (will be saved to Rplots.pdf)
  tryCatch(
    plot(cv_fit, main = sprintf("CV: %s (%s)", comparison_id, method_name)),
    error = function(e) {
      log_message(sprintf("Warning: Could not create plot for %s", method_name), "WARN")
    }
  )

  # Extract coefficients at lambda.min
  coef_matrix <- coef(cv_fit)

  # Process non-zero coefficients
  n_selected <- 0

  for (i in seq_len(nrow(coef_matrix))) {
    coef_val <- coef_matrix[i, 1]

    if (coef_val != 0) {
      feature_name <- rownames(coef_matrix)[i]

      # Skip intercept for now
      if (feature_name == "(Intercept)") {
        next
      }

      # Determine enriched group based on coefficient sign
      if (coef_val < 0) {
        enriched_group <- group_labels[1]
      } else {
        enriched_group <- group_labels[2]
      }

      # Get taxonomy if available
      tax_annotation <- "(Intercept)"
      if (!is.null(taxonomy) && feature_name %in% rownames(taxonomy)) {
        tax_annotation <- as.character(taxonomy[feature_name, 1])
      }

      # Write result: comparison_id, method, coefficient, otu_id, taxonomy, enriched_group
      result_line <- c(
        comparison_id,
        method_name,
        coef_val,
        feature_name,
        tax_annotation,
        enriched_group
      )

      write.table(
        t(result_line),
        file = output_file,
        sep = ",",
        row.names = FALSE,
        col.names = FALSE,
        quote = FALSE,
        append = TRUE
      )

      n_selected <- n_selected + 1
    }
  }

  log_message(sprintf("%s completed: %d features selected", method_name, n_selected))

  invisible(n_selected)
}

run_all_elastic_nets <- function(loaded_data, output_file, type_measure, family, n_cores) {
  otu_matrix <- loaded_data$otu_matrix
  metadata <- loaded_data$metadata
  taxonomy <- loaded_data$taxonomy

  log_message(sprintf("Starting Elastic Net/Lasso analysis using %d cores", n_cores))

  # Register parallel backend
  registerDoMC(cores = n_cores)

  # For each metadata column (treatment variable)
  for (col_idx in seq_len(ncol(metadata))) {
    resp_name <- colnames(metadata)[col_idx]
    resp_variable <- metadata[, col_idx]

    log_message(sprintf("Processing comparison: %s", resp_name))

    # Convert to numeric factor (1, 2)
    y <- as.numeric(as.factor(resp_variable))

    # Identify group labels
    unique_groups <- unique(resp_variable)
    if (length(unique_groups) != 2) {
      log_message(sprintf("Skipping %s: not a binary variable (found %d levels)", resp_name, length(unique_groups)), "WARN")
      next
    }

    # Map numeric encoding to group labels
    group_labels <- character(2)
    for (group in unique_groups) {
      numeric_val <- as.numeric(as.factor(c(group)))[1]
      if (length(which(y == 1)) == sum(resp_variable == group)) {
        group_labels[1] <- as.character(group)
      }
      if (length(which(y == 2)) == sum(resp_variable == group)) {
        group_labels[2] <- as.character(group)
      }
    }

    log_message(sprintf("Groups: %s (y=1) vs %s (y=2)", group_labels[1], group_labels[2]))
    log_message(sprintf("Sample sizes: %s=%d, %s=%d",
                        group_labels[1], sum(y == 1),
                        group_labels[2], sum(y == 2)))

    # Run Lasso (alpha = 1.0)
    run_elastic_net(
      x = otu_matrix,
      y = y,
      alpha = 1.0,
      method_name = "Lasso",
      comparison_id = resp_name,
      output_file = output_file,
      type_measure = type_measure,
      family = family,
      taxonomy = taxonomy,
      group_labels = group_labels
    )

    # Run Elastic Net at different alpha values
    for (alpha in seq(0.1, 0.9, by = 0.1)) {
      method_name <- sprintf("EN_%.1f", alpha)

      run_elastic_net(
        x = otu_matrix,
        y = y,
        alpha = alpha,
        method_name = method_name,
        comparison_id = resp_name,
        output_file = output_file,
        type_measure = type_measure,
        family = family,
        taxonomy = taxonomy,
        group_labels = group_labels
      )
    }
  }

  log_message("All Elastic Net/Lasso analyses completed")
}

# ============================================================================
# Main Execution
# ============================================================================

main <- function() {
  args <- commandArgs(trailingOnly = TRUE)

  log_message("=== Elastic Net and Lasso Analysis ===")
  log_message(sprintf("R version: %s", R.version.string))

  # Validate inputs
  validate_inputs(args)
  check_required_packages()

  # Parse arguments
  otu_file <- args[1]
  map_file <- args[2]
  output_file <- args[3]
  type_measure <- args[4]
  family <- args[5]
  n_cores <- as.numeric(args[6])

  log_message(sprintf("CV measure: %s, Family: %s", type_measure, family))

  # Load data
  loaded_data <- load_data(otu_file, map_file)

  # Run analysis
  run_all_elastic_nets(loaded_data, output_file, type_measure, family, n_cores)

  log_message("=== Analysis Complete ===")
  log_message(sprintf("Results written to: %s", output_file))
}

# Run main function
if (!interactive()) {
  tryCatch(
    main(),
    error = function(e) {
      log_message(sprintf("FATAL ERROR: %s", e$message), "ERROR")
      quit(status = 1)
    }
  )
}
