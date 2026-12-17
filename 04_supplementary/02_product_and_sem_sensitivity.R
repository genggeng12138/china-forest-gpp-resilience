# ==============================================================================
# Cross-product hierarchical-partitioning and SEM sensitivity figures
# ==============================================================================

# ------------------------------------------------------------------------------
# Load project configuration and packages
# ------------------------------------------------------------------------------
if (!file.exists("config.R")) {
  stop("Run this script from the project root directory.", call. = FALSE)
}
source("config.R")

library(data.table)
library(ggplot2)
library(patchwork)

input_file <- CROSS_PRODUCT_SUMMARY_FILE
output_dir <- file.path(FIGURE_DIR, "supplementary")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

check_input_file(input_file, "cross-product HP and SEM summary table")

# ------------------------------------------------------------------------------
# Read and validate the single analysis-summary input file
# ------------------------------------------------------------------------------
required_columns <- c(
  "record_type", "product", "term", "estimate", "lower", "upper",
  "design", "climate", "model", "group"
)

summary_data <- fread(input_file, na.strings = c("", "NA"))

missing_columns <- setdiff(required_columns, names(summary_data))
if (length(missing_columns)) {
  stop(
    sprintf("Missing columns in %s: %s",
            basename(input_file), paste(missing_columns, collapse = ", ")),
    call. = FALSE
  )
}

allowed_types <- c("hp_block", "hp_predictor", "sem_path")
unknown_types <- setdiff(unique(summary_data$record_type), allowed_types)
if (length(unknown_types)) {
  stop(
    sprintf("Unsupported record_type value(s): %s",
            paste(unknown_types, collapse = ", ")),
    call. = FALSE
  )
}

summary_data[, `:=`(
  product = as.character(product),
  term = as.character(term),
  estimate = as.numeric(estimate),
  lower = as.numeric(lower),
  upper = as.numeric(upper)
)]

# ------------------------------------------------------------------------------
# Prepare block-level and predictor-level HP summaries
# ------------------------------------------------------------------------------
products <- c("PML-V2", "GOSIF", "CSIF")
block_terms <- c("CWM", "FD", "Climate", "Aridity", "Frag", "Age")
predictor_terms <- c(
  "SLA", "LDMC", "LNC", "LPC", "LCC", "Height", "WD", "NDWI", "LOS",
  "FD_LES", "FD_Photo", "FD_Struct", "FD_NDWI", "FD_LOS"
)

block <- summary_data[record_type == "hp_block"]
varlvl <- summary_data[record_type == "hp_predictor"]

if (!nrow(block) || !nrow(varlvl)) {
  stop("The input file must contain both hp_block and hp_predictor records.",
       call. = FALSE)
}

if (!all(products %in% block$product) || !all(products %in% varlvl$product)) {
  stop("HP summaries must include PML-V2, GOSIF, and CSIF.",
       call. = FALSE)
}

if (anyNA(block[, .(product, term, estimate, lower, upper)])) {
  stop("Block-level HP records contain missing required values.",
       call. = FALSE)
}
if (anyNA(varlvl[, .(product, term, estimate)])) {
  stop("Predictor-level HP records contain missing required values.",
       call. = FALSE)
}

if (anyDuplicated(block[, .(product, term)]) ||
    anyDuplicated(varlvl[, .(product, term)])) {
  stop("Duplicate product-term combinations were found in the HP input.",
       call. = FALSE)
}

if (!all(block_terms %in% block$term)) {
  stop("The block-level HP input is missing one or more required terms.",
       call. = FALSE)
}
if (!all(predictor_terms %in% varlvl$term)) {
  stop("The predictor-level HP input is missing one or more required terms.",
       call. = FALSE)
}

block[, source := factor(product, levels = products)]
varlvl[, source := factor(product, levels = products)]

# ------------------------------------------------------------------------------
# Define plot labels and styling
# ------------------------------------------------------------------------------
COL_CWM <- "#2C6E9B"
COL_RAOQ <- "#E08A2E"
COL_ENV <- "grey60"

LAB_CWM <- "Trait composition (CWM)"
LAB_RAOQ <- "Trait heterogeneity (Rao's Q)"
LAB_ENV <- "Environment"

FILL_PAIR <- setNames(
  c(COL_CWM, COL_RAOQ),
  c(LAB_CWM, LAB_RAOQ)
)
FILL_ALL <- setNames(
  c(COL_CWM, COL_RAOQ, COL_ENV),
  c(LAB_CWM, LAB_RAOQ, LAB_ENV)
)

plot_theme <- theme_bw(base_size = 16) +
  theme(
    legend.position = "top",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text = element_text(colour = "black"),
    axis.title = element_text(colour = "black"),
    plot.title = element_text(face = "bold", size = 12)
  )

y_label <- expression("Individual contribution (adj. " * R^2 * ")")

# ------------------------------------------------------------------------------
# Plot block-level HP contributions across products
# ------------------------------------------------------------------------------
block[, group_label := fcase(
  term == "CWM", LAB_CWM,
  term == "FD", LAB_RAOQ,
  default = LAB_ENV
)]
block[, group_label := factor(
  group_label,
  levels = c(LAB_CWM, LAB_RAOQ, LAB_ENV)
)]
block[, term_plot := factor(
  term,
  levels = c("CWM", "Climate", "Aridity", "FD", "Frag", "Age")
)]
block[, source := factor(source, levels = products)]

p_block <- ggplot(
  block,
  aes(
    x = term_plot,
    y = estimate,
    fill = group_label,
    alpha = source,
    group = interaction(group_label, source)
  )
) +
  geom_col(position = position_dodge(width = 0.8), width = 0.72) +
  geom_errorbar(
    aes(ymin = lower, ymax = upper),
    position = position_dodge(width = 0.8),
    width = 0.25,
    alpha = 1
  ) +
  scale_fill_manual(
    values = FILL_ALL,
    breaks = c(LAB_CWM, LAB_RAOQ, LAB_ENV),
    name = NULL
  ) +
  scale_alpha_manual(
    values = c("PML-V2" = 1, "GOSIF" = 0.65, "CSIF" = 0.4),
    breaks = products,
    name = "Product"
  ) +
  labs(
    x = NULL,
    y = y_label,
    title = "a  Block-level effects across GPP products"
  ) +
  plot_theme

# ------------------------------------------------------------------------------
# Plot predictor-level HP contributions across products
# ------------------------------------------------------------------------------
varlvl[, predictor_group := ifelse(
  grepl("^FD", term),
  LAB_RAOQ,
  LAB_CWM
)]
varlvl[, predictor_group := factor(
  predictor_group,
  levels = c(LAB_CWM, LAB_RAOQ)
)]
varlvl[, term_plot := ifelse(
  grepl("^FD", term),
  sub("^FD", "Rao's Q ", term),
  paste0("CWM ", term)
)]

pml_order <- varlvl[source == "PML-V2"][order(estimate), term_plot]
varlvl[, term_plot := factor(term_plot, levels = pml_order)]

lpc_order <- varlvl[term == "LPC"][order(estimate), as.character(source)]
varlvl[, source := factor(as.character(source), levels = lpc_order)]

p_predictor <- ggplot(
  varlvl,
  aes(
    x = term_plot,
    y = estimate,
    fill = predictor_group,
    alpha = source,
    group = source
  )
) +
  geom_col(position = position_dodge(width = 0.8), width = 0.72) +
  coord_flip() +
  scale_fill_manual(
    values = FILL_PAIR,
    breaks = c(LAB_CWM, LAB_RAOQ),
    name = NULL
  ) +
  scale_alpha_manual(
    values = c("PML-V2" = 1, "GOSIF" = 0.6, "CSIF" = 0.38),
    name = "Product"
  ) +
  labs(
    x = NULL,
    y = y_label,
    title = "b  Individual-predictor effects across products"
  ) +
  plot_theme

# ------------------------------------------------------------------------------
# Save cross-product HP figure
# ------------------------------------------------------------------------------
hp_figure <- p_block / p_predictor +
  plot_layout(heights = c(1, 1.3))

ggsave(
  filename = file.path(output_dir, "FigS1_three_source_HP.png"),
  plot = hp_figure,
  width = 11,
  height = 11,
  dpi = 400,
  bg = "white"
)

# ------------------------------------------------------------------------------
# Calculate cross-product consistency statistics from the input table
# ------------------------------------------------------------------------------
block_comparison <- dcast(
  block[term %in% c("CWM", "FD")],
  source ~ term,
  value.var = "estimate"
)

if (!all(c("CWM", "FD") %in% names(block_comparison))) {
  stop("Both CWM and FD block estimates are required for the ratio analysis.",
       call. = FALSE)
}

block_comparison[, CWM_to_RaoQ_ratio := round(CWM / FD, 2)]
setnames(block_comparison, "FD", "RaoQ")
fwrite(
  block_comparison,
  file.path(output_dir, "cross_product_CWM_RaoQ_ratio.csv")
)

# Verify that each product contains the same predictor set before ranking.
predictor_sets <- lapply(products, function(product_name) {
  sort(varlvl[source == product_name, term])
})
names(predictor_sets) <- products

if (!all(vapply(predictor_sets[-1], identical, logical(1), predictor_sets[[1]]))) {
  stop("Predictor sets differ across GPP products; ranking correlations were not calculated.",
       call. = FALSE)
}

ranking_table <- rbindlist(lapply(products[-1], function(product_name) {
  reference <- varlvl[source == products[1]][order(-estimate), term]
  comparison <- varlvl[source == product_name][order(-estimate), term]
  rho <- cor(
    match(reference, reference),
    match(reference, comparison),
    method = "spearman",
    use = "complete.obs"
  )
  data.table(
    reference_product = products[1],
    comparison_product = product_name,
    spearman_rho = rho
  )
}))

fwrite(
  ranking_table,
  file.path(output_dir, "cross_product_predictor_rank_correlations.csv")
)

# ------------------------------------------------------------------------------
# Plot SEM specification sensitivity when SEM records are supplied
# ------------------------------------------------------------------------------
sem_data <- summary_data[record_type == "sem_path" & group == "global"]
sem_required <- c("term", "estimate", "lower", "upper", "design", "climate", "model")
if (nrow(sem_data)) {
  sem_data <- sem_data[complete.cases(sem_data[, ..sem_required])]
}

if (nrow(sem_data)) {
  if (anyNA(sem_data[, .(term, estimate, lower, upper, design, climate, model)])) {
    stop("SEM records contain missing required values.", call. = FALSE)
  }

  sem_data[, effect := fcase(
    term %in% c("CWM", "Trait composition"), LAB_CWM,
    term %in% c("FD", "Rao's Q", "Trait heterogeneity"), LAB_RAOQ,
    default = NA_character_
  )]

  if (anyNA(sem_data$effect)) {
    stop("SEM term must identify either CWM or FD/Rao's Q.", call. = FALSE)
  }

  sem_data[, effect := factor(effect, levels = c(LAB_CWM, LAB_RAOQ))]
  sem_data[, label := paste(model, climate, sep = " | ")]

  p_sem <- ggplot(
    sem_data,
    aes(x = estimate, y = label, colour = effect)
  ) +
    geom_vline(
      xintercept = 0,
      linetype = "dashed",
      colour = "grey50"
    ) +
    geom_segment(
      aes(
        x = lower,
        xend = upper,
        y = label,
        yend = label,
        group = effect
      ),
      position = position_dodge(width = 0.5),
      linewidth = 0.5
    ) +
    geom_point(
      aes(group = effect),
      position = position_dodge(width = 0.5),
      size = 2
    ) +
    scale_colour_manual(
      values = FILL_PAIR,
      breaks = c(LAB_CWM, LAB_RAOQ),
      name = NULL
    ) +
    labs(
      x = "Standardized path coefficient to AC1",
      y = NULL,
      title = "Trait effects on AC1 across SEM specifications"
    ) +
    theme_bw(base_size = 11) +
    theme(
      legend.position = "top",
      panel.grid.minor = element_blank(),
      axis.text = element_text(colour = "black"),
      plot.title = element_text(face = "bold", size = 11)
    )

  ggsave(
    filename = file.path(output_dir, "FigS3_SEM_specifications.png"),
    plot = p_sem,
    width = 9,
    height = 6,
    dpi = 400,
    bg = "white"
  )

  fwrite(
    sem_data,
    file.path(output_dir, "SEM_specification_summary_used.csv")
  )
} else {
  message(
    "No sem_path records were found. The HP figure and cross-product summaries ",
    "were generated; the SEM sensitivity figure was skipped."
  )
}

message("Cross-product sensitivity analysis completed.")
