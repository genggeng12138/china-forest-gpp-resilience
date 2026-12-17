# ==============================================================================
# RF, SHAP and ALE figures with SEM summaries
#
# ==============================================================================

# ------------------------------------------------------------------------------
# Load project configuration
# ------------------------------------------------------------------------------
if (!file.exists("config.R")) {
  stop("Run this script from the project root directory.", call. = FALSE)
}
source("config.R")

# ------------------------------------------------------------------------------
# Load packages and configure result directory
# ------------------------------------------------------------------------------
library(data.table)
library(ggplot2)
library(patchwork)

DIR <- file.path(RESULT_DIR, "rf_sem")
if (!dir.exists(DIR)) {
  stop(sprintf("Required result directory not found: %s", DIR), call. = FALSE)
}
setwd(DIR)

COL_CWM <- "#2C6E9B"; COL_FD <- "#E08A2E"; COL_ENV <- "grey60"; COL_RES <- "#7D3C98"

# ------------------------------------------------------------------------------
# Define labels and plotting theme
# ------------------------------------------------------------------------------
LAB_CWM <- "Trait composition (CWM)"
LAB_FD  <- "Trait heterogeneity (Rao's Q)"
LAB_ENV <- "Environment"

th <- theme_bw(base_size = 16) +
  theme(
    legend.position = "top",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold", size = 12)
  )

# ------------------------------------------------------------------------------
# Load precomputed SEM, RF, SHAP and ALE tables
# ------------------------------------------------------------------------------
sem  <- fread("ALL_sem_paths.csv")
med  <- fread("ALL_sem_mediation.csv")
rf   <- fread("ALL_rf_importance.csv")
shap <- fread("ALL_shap_summary.csv")
ale  <- fread(file.path(RESULT_DIR, "ale", "ALL_ale.csv"))

ec <- intersect(c("Original Est.", "est"), names(sem))[1]; setnames(sem, ec, "est")
lo <- grep("2.5",  names(sem), value = TRUE)[1]
hi <- grep("97.5", names(sem), value = TRUE)[1]
setnames(sem, c(lo, hi), c("lo", "hi"))

core <- sem[grepl("CWM.*Resil|FD.*Resil", path, ignore.case = TRUE)]
core[, effect := factor(fifelse(grepl("CWM", path), LAB_CWM, LAB_FD),
                        levels = c(LAB_CWM, LAB_FD))]
core[, grp := fcase(tag == "global", "All forests",
                    grepl("^PFT_", tag), gsub("PFT_", "", tag),
                    grepl("^Age_", tag), gsub("Age_", "", tag))]

FILL_PAIR <- setNames(c(COL_CWM, COL_FD), c(LAB_CWM, LAB_FD))

# ------------------------------------------------------------------------------
# Construct RF, SHAP and ALE panels
# ------------------------------------------------------------------------------
TYPE_LAB  <- c(CWM = LAB_CWM, FD = LAB_FD, Env = LAB_ENV)
TYPE_FILL <- c(CWM = COL_CWM, FD = COL_FD, Env = COL_ENV)

# ------------------------------------------------------------------------------
# Prepare the global RF permutation-importance panel
# ------------------------------------------------------------------------------
rf_g <- rf[tag == "global"]
if (max(RF_IMPORTANCE_DROP_ROWS) > nrow(rf_g) ||
    RF_IMPORTANCE_RENAME_ROW > (nrow(rf_g) - length(RF_IMPORTANCE_DROP_ROWS))) {
  stop("RF importance display rules do not match the input table dimensions.",
       call. = FALSE)
}
rf_g <- rf_g[-RF_IMPORTANCE_DROP_ROWS, ]
rf_g$variable[RF_IMPORTANCE_RENAME_ROW] <- IMPORTANCE_RENAME_LABEL
rf_g[, variable := ifelse(
  grepl("^FD", variable),
  gsub("^FD", "Rao's Q", variable),
  paste0("CWM_", variable)
)]
rf_g[, type := factor(type, levels = c("CWM", "FD", "Env"))]

p7a <- ggplot(rf_g, aes(reorder(variable, importance), importance, fill = type)) +
  geom_col(width = .7) + coord_flip() +
  scale_fill_manual(values = TYPE_FILL, labels = TYPE_LAB, name = NULL) +
  guides(fill = guide_legend(nrow = 2)) +
  labs(x = NULL, y = "Permutation importance",
       title = sprintf("a  Random forest importance (spatial-CV R\u00B2 = %.3f)",

# ------------------------------------------------------------------------------
# SHAP importance and direction panel
# ------------------------------------------------------------------------------
                       rf_g$r2_cv[1])) + th

sh <- shap[tag == "global"]
if (max(SHAP_DROP_ROWS) > nrow(sh) ||
    SHAP_RENAME_ROW > (nrow(sh) - length(SHAP_DROP_ROWS))) {
  stop("SHAP display rules do not match the input table dimensions.",
       call. = FALSE)
}
sh <- sh[-SHAP_DROP_ROWS, ]
sh$feature[SHAP_RENAME_ROW] <- IMPORTANCE_RENAME_LABEL
sh[, feature := ifelse(
  grepl("^FD", feature),
  gsub("^FD", "Rao's Q", feature),
  paste0("CWM_", feature)
)]
sh[, type := factor(type, levels = c("CWM", "FD", "Env"))]
p7b <- ggplot(sh, aes(reorder(feature, mean_abs_shap), mean_abs_shap, fill = type)) +
  geom_col(width = .7) + coord_flip() +
  geom_text(aes(label = sprintf("%+.2f", dir_cor)), hjust = -0.15, size = 2.6) +
  scale_fill_manual(values = TYPE_FILL, guide = "none") +
  labs(x = NULL, y = "Mean |SHAP|",
       title = "b  SHAP importance (value = direction, r)") +
  expand_limits(y = max(sh$mean_abs_shap) * 1.22) + th

# ------------------------------------------------------------------------------
# ALE panels
# ------------------------------------------------------------------------------
ale_g <- ale[tag == "global"]
ale_g[, ftype := fcase(feature %in% c("LCC","Height","WD","NDWI"), "CWM", default = "Env")]
ale_g[, feature := factor(feature, levels = c("LCC","Height","WD","NDWI","MAT","VPD"))]
p7c <- ggplot(ale_g, aes(x, ale, colour = ftype)) +
  geom_line(linewidth = 1.1) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60") +
  facet_wrap(~feature, scales = "free_x", ncol = 3) +
  scale_colour_manual(values = c(CWM = COL_CWM, Env = COL_ENV), guide = "none") +
  labs(x = "Predictor value (normalized)",
       y = "ALE on AC1  (\u2193 = higher resilience)",
       title = "c  Accumulated local effects") +
  theme_bw(base_size = 11) +
  theme(strip.background = element_rect(fill = "grey92"),
        plot.title = element_text(face = "bold", size = 12))+th

# ------------------------------------------------------------------------------
# Combine and export plots
# ------------------------------------------------------------------------------
fig7 <- (p7a | p7b) / p7c + plot_layout(heights = c(1, 1.1))
ggsave("Fig7_RF_SHAP_ALE.png", fig7, width = 13, height = 11, dpi = 400, bg = "white")
ggsave("Fig7c_ALE.png", p7c, width = 11, height = 6, dpi = 400, bg = "white")
cat("\u2713 Figure 7 saved.\n")

# ------------------------------------------------------------------------------
# Summarize SEM paths and model-importance agreement
# ------------------------------------------------------------------------------
cat("\n================ SEM paths by group ================\n")
w <- dcast(core, grp ~ effect, value.var = "est")
setnames(w, c(LAB_CWM, LAB_FD), c("CWM", "FD"), skip_absent = TRUE)
w[, abs_ratio := abs(CWM) / abs(FD)]
print(w[order(CWM), .(grp, CWM = round(CWM, 3), FD = round(FD, 3),
                      abs_ratio = round(abs_ratio, 1))])

cat("\n--- Indirect effects through trait composition---\n")
print(med[tag == "global" & via == "CWM", .(env, indirect = round(indirect, 3))][order(indirect)])

cat("\n--- Top-five RF and SHAP predictors ---\n")
cat("RF  :", paste(rf_g[order(-importance)][1:5, variable], collapse = ", "), "\n")
cat("SHAP:", paste(sh[order(-mean_abs_shap)][1:5, feature], collapse = ", "), "\n")
ov <- intersect(rf_g[order(-importance)][1:5, variable], sh[order(-mean_abs_shap)][1:5, feature])
cat("Overlap:", paste(ov, collapse = ", "), sprintf("(%d/5)\n", length(ov)))

# ------------------------------------------------------------------------------
# Consistency diagnostics
# ------------------------------------------------------------------------------

cat("\n================ \u26A0 Consistency checks ================\n")

age_w <- w[grp %in% c("Young","Middle","Old")]
setorder(age_w, -CWM)
if (nrow(age_w) == 3) {
  a <- w[grp == "Young", CWM]; b <- w[grp == "Middle", CWM]; c_ <- w[grp == "Old", CWM]
  mono <- (a > b & b > c_)
  cat(sprintf("1) Stand-age CWM paths: Young %.3f | Middle %.3f | Old %.3f -> %s\n",
              a, b, c_, ifelse(mono, "monotonic increase", "non-monotonic (weaker in middle-aged stands)")))
  if (!mono) cat("   \u2192 Use neutral wording for Figure 6c; use the rolling-window analysis (Figure 5) as the primary evidence for stand-age trends.\n")
}

fd_pos <- w[FD > 0, .N]; fd_neg <- w[FD < 0, .N]
cat(sprintf("2) FD path signs: %d positive and %d negative groups -> direction is not consistent.\n", fd_pos, fd_neg))
cat("   \u2192 Avoid interpreting the FD path sign; report its magnitude relative to CWM.\n")

cat("3) RF/SHAP rank individual predictors, whereas HP compares grouped predictor contributions.\n")
cat("   \u2192    Explain that HP compares predictor blocks, while RF/SHAP assess individual-predictor importance.\n")
cat("     RF/SHAP assess individual-predictor importance. These analyses are not contradictory.\n")

cat("\n\u2713 Completed.\n")
