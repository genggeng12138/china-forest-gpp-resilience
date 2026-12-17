# ==============================================================================
# Project configuration
# ==============================================================================
# Run scripts from the project root directory.
# Place all required input files under data/input and write generated files
# to the standard project output directories.

PROJECT_ROOT <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)

DATA_ROOT <- file.path(PROJECT_ROOT, "data")
INPUT_DIR <- file.path(DATA_ROOT, "input")
DERIVED_DIR <- file.path(DATA_ROOT, "derived")
INTERMEDIATE_DIR <- file.path(DATA_ROOT, "intermediate")
RESULT_DIR <- file.path(PROJECT_ROOT, "results")
FIGURE_DIR <- file.path(PROJECT_ROOT, "figures")
CACHE_DIR <- file.path(PROJECT_ROOT, "cache")

SEM_DATA_FILE <- file.path(DERIVED_DIR, "sem_data.rds")
BASELINE_DATA_FILE <- file.path(INPUT_DIR, "baseline_aligned_sem_data.rds")

CROSS_PRODUCT_SUMMARY_FILE <- file.path(
  INPUT_DIR,
  "cross_product_hp_sem_summary.csv"
)

dir.create(INPUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(DERIVED_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(INTERMEDIATE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(RESULT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIGURE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(CACHE_DIR, recursive = TRUE, showWarnings = FALSE)

check_input_file <- function(path, label = basename(path)) {
  if (!file.exists(path)) {
    stop(sprintf("Required input file not found: %s (%s)", path, label),
         call. = FALSE)
  }
  invisible(path)
}

check_input_dir <- function(path, label = path) {
  if (!dir.exists(path)) {
    stop(sprintf("Required input directory not found: %s (%s)", path, label),
         call. = FALSE)
  }
  invisible(path)
}


# Table-specific display rules for the precomputed RF and SHAP summaries.
# Exclusion positions refer to the global subset; rename positions refer to the
# remaining rows after exclusions have been applied.
RF_IMPORTANCE_DROP_ROWS <- c(20L, 16L)
RF_IMPORTANCE_RENAME_ROW <- 18L
SHAP_DROP_ROWS <- c(4L, 1L)
SHAP_RENAME_ROW <- 9L
IMPORTANCE_RENAME_LABEL <- "ED"
