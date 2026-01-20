#!/usr/bin/env Rscript
# Three-Model Regression Analysis for Microbiome Data
# Modern implementation with robust error handling and logging
#
# Usage:
#   Rscript three_model_regression.R <otu_table> <mapping_file> <trt1> <trt2> <trt_col> <output> <cores>
#
# Models tested: Poisson, Negative Binomial, Zero-Inflated Negative Binomial

suppressPackageStartupMessages({
  library(pscl)
  library(MASS)
  library(foreach)
  library(doMC)
})

# ============================================================================
# Utility Functions
# ============================================================================

log_message <- function(msg, level = "INFO") {
  timestamp <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  cat(sprintf("[%s] [%s] %s\n", timestamp, level, msg), file = stderr())
}

check_required_packages <- function() {
  required <- c("pscl", "MASS", "foreach", "doMC")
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
  if (length(args) != 7) {
    stop(paste(
      "Expected 7 arguments, got", length(args),
      "\nUsage: Rscript three_model_regression.R <otu_table> <mapping_file> <trt1> <trt2> <trt_col> <output> <cores>"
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
  cores <- suppressWarnings(as.numeric(args[7]))
  if (is.na(cores) || cores < 1) {
    stop(sprintf("Invalid number of cores: %s (must be >= 1)", args[7]))
  }
}

# ============================================================================
# Data Loading
# ============================================================================

load_data <- function(otu_file, map_file, treatment_col, trt1, trt2) {
  log_message(sprintf("Loading OTU table from: %s", otu_file))

  # Load OTU table (skip comment line, use first row as header)
  otu_data <- tryCatch(
    read.table(otu_file, header = TRUE, sep = "\t", check.names = FALSE,
               row.names = 1, comment.char = "", skip = 1, quote = ""),
    error = function(e) {
      stop(sprintf("Failed to load OTU table: %s", e$message))
    }
  )

  log_message(sprintf("Loaded %d OTUs × %d columns", nrow(otu_data), ncol(otu_data)))

  # Load mapping file
  log_message(sprintf("Loading mapping file from: %s", map_file))

  metadata <- tryCatch(
    read.table(map_file, header = TRUE, sep = "\t", check.names = FALSE,
               comment.char = "", quote = ""),
    error = function(e) {
      stop(sprintf("Failed to load mapping file: %s", e$message))
    }
  )

  # Handle #SampleID header
  sample_col <- colnames(metadata)[1]
  if (grepl("^#", sample_col)) {
    colnames(metadata)[1] <- gsub("^#", "", sample_col)
  }

  rownames(metadata) <- metadata[[1]]
  metadata[[1]] <- NULL

  log_message(sprintf("Loaded metadata for %d samples", nrow(metadata)))

  # Validate treatment column
  if (!(treatment_col %in% colnames(metadata))) {
    stop(sprintf("Treatment column '%s' not found in mapping file", treatment_col))
  }

  # Validate treatment groups
  unique_vals <- unique(metadata[[treatment_col]])
  if (!(trt1 %in% unique_vals)) {
    stop(sprintf("Treatment '%s' not found in column '%s'", trt1, treatment_col))
  }
  if (!(trt2 %in% unique_vals)) {
    stop(sprintf("Treatment '%s' not found in column '%s'", trt2, treatment_col))
  }

  # Sort and align data
  all_cols <- ncol(otu_data)
  otu_data <- otu_data[, order(names(otu_data))]

  # Separate taxonomy if present
  taxonomy_col <- NULL
  if ("taxonomy" %in% colnames(otu_data)) {
    taxonomy_col <- otu_data$taxonomy
    otu_data$taxonomy <- NULL
  }

  otu_data <- otu_data[, order(names(otu_data))]
  metadata <- metadata[order(rownames(metadata)), ]

  # Filter to treatment groups and align
  keep_samples <- rownames(metadata)[metadata[[treatment_col]] %in% c(trt1, trt2)]
  otu_subset <- otu_data[, keep_samples]
  meta_subset <- metadata[keep_samples, ]

  # Transpose and merge
  otu_transposed <- t(otu_subset)
  combined <- merge(otu_transposed, meta_subset, by.x = 0, by.y = 0)

  log_message(sprintf("Prepared data: %d samples (%s=%d, %s=%d)",
                      nrow(combined),
                      trt1, sum(combined[[treatment_col]] == trt1),
                      trt2, sum(combined[[treatment_col]] == trt2)))

  list(
    data = combined,
    otu_ids = rownames(otu_data),
    taxonomy = taxonomy_col
  )
}

# ============================================================================
# Statistical Model Testing
# ============================================================================

test_single_otu <- function(data, otu_col_idx, treatment_col, trt1, trt2) {
  # This function tests a single OTU with three models

  tryCatch({
    # Prepare formulas
    formula_zinb <- as.formula(paste0("`", colnames(data)[otu_col_idx], "` ~ ", treatment_col, " | 1"))
    formula_reg <- as.formula(paste0("`", colnames(data)[otu_col_idx], "` ~ ", treatment_col))

    # Fit models
    fit_pois <- tryCatch(
      glm(formula_reg, family = "poisson", data = data),
      error = function(e) NULL
    )

    fit_nb <- tryCatch(
      glm.nb(formula_reg, data = data),
      error = function(e) NULL
    )

    fit_zinb <- tryCatch(
      zeroinfl(formula_zinb, data = data, dist = "negbin"),
      error = function(e) NULL
    )

    # Extract statistics
    extract_stats <- function(model, model_type) {
      if (is.null(model)) {
        return(list(
          coef = NA, pval = NA, aic = NA, bic = NA
        ))
      }

      if (model_type == "zinb") {
        coef <- tryCatch(exp(summary(model)$coefficients$count[2, 1]), error = function(e) NA)
        pval <- tryCatch(summary(model)$coefficients$count[2, 4], error = function(e) NA)
      } else {
        coef <- tryCatch(exp(summary(model)$coefficients[2, 1]), error = function(e) NA)
        pval <- tryCatch(summary(model)$coefficients[2, 4], error = function(e) NA)
      }

      aic <- tryCatch(AIC(model), error = function(e) NA)
      bic <- tryCatch(AIC(model, k = log(nrow(data))), error = function(e) NA)

      list(coef = coef, pval = pval, aic = aic, bic = bic)
    }

    stats_pois <- extract_stats(fit_pois, "pois")
    stats_nb <- extract_stats(fit_nb, "nb")
    stats_zinb <- extract_stats(fit_zinb, "zinb")

    # T-test and other statistics
    otu_values <- data[[otu_col_idx]]
    ttest_result <- tryCatch(
      t.test(formula_reg, data = data),
      error = function(e) NULL
    )

    if (!is.null(ttest_result)) {
      mean_diff <- ttest_result$estimate[1] - ttest_result$estimate[2]
      ttest_pval <- ttest_result$p.value
      mean1 <- ttest_result$estimate[1]
      mean2 <- ttest_result$estimate[2]
    } else {
      mean_diff <- NA
      ttest_pval <- NA
      mean1 <- NA
      mean2 <- NA
    }

    # Shapiro-Wilk test
    shapiro_pval <- tryCatch(
      shapiro.test(otu_values)$p.value,
      error = function(e) NA
    )

    # Kruskal-Wallis test
    kw_pval <- tryCatch(
      kruskal.test(formula_reg, data = data)$p.value,
      error = function(e) NA
    )

    # Group-wise statistics
    trt1_vals <- otu_values[data[[treatment_col]] == trt1]
    trt2_vals <- otu_values[data[[treatment_col]] == trt2]

    # Outlier filtering (5×IQR)
    iqr_threshold <- 5 * IQR(otu_values)
    filtered_vals <- otu_values[otu_values <= iqr_threshold]
    filtered_meta <- data[[treatment_col]][otu_values <= iqr_threshold]

    # Refit models with filtered data
    if (length(filtered_vals) > 5) {
      filtered_data <- data.frame(
        otu = filtered_vals,
        treatment = filtered_meta
      )

      fit_pois_filt <- tryCatch(
        glm(otu ~ treatment, family = "poisson", data = filtered_data),
        error = function(e) NULL
      )

      fit_nb_filt <- tryCatch(
        glm.nb(otu ~ treatment, data = filtered_data),
        error = function(e) NULL
      )

      fit_zinb_filt <- tryCatch(
        zeroinfl(otu ~ treatment | 1, data = filtered_data, dist = "negbin"),
        error = function(e) NULL
      )

      stats_pois_filt <- extract_stats(fit_pois_filt, "pois")
      stats_nb_filt <- extract_stats(fit_nb_filt, "nb")
      stats_zinb_filt <- extract_stats(fit_zinb_filt, "zinb")
    } else {
      stats_pois_filt <- list(coef = NA, pval = NA, aic = NA, bic = NA)
      stats_nb_filt <- list(coef = NA, pval = NA, aic = NA, bic = NA)
      stats_zinb_filt <- list(coef = NA, pval = NA, aic = NA, bic = NA)
    }

    # Combine all results
    c(
      # Unfilt: Poisson, NB, ZINB coefficients and p-values
      stats_pois$coef, stats_pois$pval,
      stats_nb$coef, stats_nb$pval,
      stats_zinb$coef, stats_zinb$pval,
      # Mean difference and t-test
      mean_diff, ttest_pval, shapiro_pval,
      # Group means
      mean1, mean2,
      # Kruskal-Wallis
      kw_pval,
      # Group-wise zero counts
      sum(trt1_vals == 0), sum(trt2_vals == 0),
      length(trt1_vals) - sum(trt1_vals == 0), length(trt2_vals) - sum(trt2_vals == 0),
      sum(trt1_vals), sum(trt2_vals),
      # OTU statistics
      mean(otu_values), var(otu_values), var(otu_values) / mean(otu_values),
      # Filtered p-values
      stats_pois_filt$pval, stats_nb_filt$pval, stats_zinb_filt$pval,
      # AIC/BIC unfilt
      stats_pois$aic, stats_nb$aic, stats_zinb$aic,
      stats_pois$bic, stats_nb$bic, stats_zinb$bic,
      # AIC/BIC filt
      stats_pois_filt$aic, stats_nb_filt$aic, stats_zinb_filt$aic,
      stats_pois_filt$bic, stats_nb_filt$bic, stats_zinb_filt$bic
    )
  }, error = function(e) {
    # Return NA vector if OTU fails
    rep(NA, 42)
  })
}

run_three_model_analysis <- function(loaded_data, treatment_col, trt1, trt2, n_cores) {
  data <- loaded_data$data
  n_otus <- length(loaded_data$otu_ids)

  log_message(sprintf("Starting three-model analysis on %d OTUs using %d cores", n_otus, n_cores))

  # Register parallel backend
  registerDoMC(cores = n_cores)

  # Find OTU columns (exclude Row.names and metadata columns)
  metadata_start <- which(colnames(data) == treatment_col)
  otu_cols <- 2:(metadata_start - 1)

  # Run analysis in parallel
  start_time <- Sys.time()

  results <- foreach(i = otu_cols, .combine = rbind) %dopar% {
    test_single_otu(data, i, treatment_col, trt1, trt2)
  }

  elapsed <- difftime(Sys.time(), start_time, units = "secs")
  log_message(sprintf("Analysis completed in %.1f seconds", elapsed))

  # Add OTU IDs and taxonomy
  results_df <- as.data.frame(results)
  results_df <- cbind(
    OTU_IDs = loaded_data$otu_ids,
    results_df
  )

  # Add column names
  colnames(results_df) <- c(
    "OTU_IDs",
    "Poiss_Coeff", "Poiss_pval",
    "NB_Coeff", "NB_pval",
    "ZINB_Coeff", "ZINB_pval",
    paste0(trt1, "_minus_", trt2, "_mean"),
    "ttest_pval", "Shapiro_Wilk_Normality_pvalue",
    paste0("mean in group ", trt1), paste0("mean in group ", trt2),
    "KW_pval",
    paste0("# of 0's in ", trt1), paste0("# of 0's in ", trt2),
    paste0("# of non-zeroes in ", trt1), paste0("# of non-zeroes in ", trt2),
    paste0("Total count in ", trt1), paste0("Total count in ", trt2),
    "mean_otu", "variance_otu", "var/mean ratio",
    "pois_filt_pval", "nb_filt_pval", "zinb_filt_pval",
    "aic.pois", "aic.nb", "aic.zinb",
    "bic.pois", "bic.nb", "bic.zinb",
    "aic.filt.pois", "aic.filt.nb", "aic.filt.zinb",
    "bic.filt.pois", "bic.filt.nb", "bic.filt.zinb"
  )

  # Add q-values (FDR correction)
  results_df$Poiss_qval <- p.adjust(results_df$Poiss_pval, method = "fdr")
  results_df$NB_qval <- p.adjust(results_df$NB_pval, method = "fdr")
  results_df$ZINB_qval <- p.adjust(results_df$ZINB_pval, method = "fdr")
  results_df$ttest_qval <- p.adjust(results_df$ttest_pval, method = "fdr")
  results_df$KW_qval <- p.adjust(results_df$KW_pval, method = "fdr")
  results_df$pois_filt_qval <- p.adjust(results_df$pois_filt_pval, method = "fdr")
  results_df$nb_filt_qval <- p.adjust(results_df$nb_filt_pval, method = "fdr")
  results_df$zinb_filt_qval <- p.adjust(results_df$zinb_filt_pval, method = "fdr")

  # Add taxonomy if available
  if (!is.null(loaded_data$taxonomy)) {
    results_df$taxonomy <- loaded_data$taxonomy
  } else {
    results_df$taxonomy <- "Unassigned"
  }

  results_df
}

# ============================================================================
# Main Execution
# ============================================================================

main <- function() {
  args <- commandArgs(trailingOnly = TRUE)

  log_message("=== Three-Model Regression Analysis ===")
  log_message(sprintf("R version: %s", R.version.string))

  # Validate inputs
  validate_inputs(args)
  check_required_packages()

  # Parse arguments
  otu_file <- args[1]
  map_file <- args[2]
  trt1 <- args[3]
  trt2 <- args[4]
  trt_col <- args[5]
  output_file <- args[6]
  n_cores <- as.numeric(args[7])

  # Load data
  loaded_data <- load_data(otu_file, map_file, trt_col, trt1, trt2)

  # Run analysis
  results <- run_three_model_analysis(loaded_data, trt_col, trt1, trt2, n_cores)

  # Save results
  log_message(sprintf("Writing results to: %s", output_file))
  write.table(results, file = output_file, sep = "\t", row.names = FALSE, quote = FALSE)

  log_message("=== Analysis Complete ===")
  log_message(sprintf("Total OTUs analyzed: %d", nrow(results)))
  log_message(sprintf("Significant OTUs (Poisson q<0.05): %d", sum(results$Poiss_qval < 0.05, na.rm = TRUE)))
  log_message(sprintf("Significant OTUs (NB q<0.05): %d", sum(results$NB_qval < 0.05, na.rm = TRUE)))
  log_message(sprintf("Significant OTUs (ZINB q<0.05): %d", sum(results$ZINB_qval < 0.05, na.rm = TRUE)))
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
