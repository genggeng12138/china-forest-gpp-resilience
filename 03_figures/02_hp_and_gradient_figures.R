# ==============================================================================
# Hierarchical partitioning and gradient figures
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
# Load packages and set the main HP directory
# ------------------------------------------------------------------------------
library(data.table)
library(ggplot2)
library(patchwork)

HP_DIR <- file.path(RESULT_DIR, "hp")
if (!dir.exists(HP_DIR)) {
  stop(sprintf("Required HP result directory not found: %s", HP_DIR),
       call. = FALSE)
}
setwd(HP_DIR)

# ------------------------------------------------------------------------------
# Define plot colours, labels and theme
# ------------------------------------------------------------------------------

COL_CWM  <- "#2C6E9B"
COL_RAOQ <- "#E08A2E"
COL_ENV  <- "grey65"

LAB_CWM  <- "Trait composition (CWM)"
LAB_RAOQ <- "Trait heterogeneity (Rao's Q)"
LAB_ENV  <- "Others"

FILL_PAIR <- setNames(
  c(COL_CWM, COL_RAOQ),
  c(LAB_CWM, LAB_RAOQ)
)

th <- theme_bw(base_size = 16) +
  theme(
    legend.position = "top",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold", size = 12)
  )

Y_LAB <- expression("Independent effect (adj. " * R^2 * ")")

# ------------------------------------------------------------------------------
# Load PML, alternative STL-window and GOSIF HP results
# ------------------------------------------------------------------------------

SRC <- list(
  t23   = list(
    file = "HP_results_all_PML.rds",
    lab  = "t.window = 23 (main)"
  ),
  t61   = list(
    file = "HP_results_all_61.rds",
    lab  = "t.window = 61"
  ),
  gosif = list(
    file = "HP_results_all_GOSIF.rds",
    lab  = "GOSIF-GPP"
  )
)

RES <- lapply(SRC, function(s) {

  if (!file.exists(s$file)) {
    cat(sprintf("⚠ Missing input: %s\n", s$file))
    return(NULL)
  }

  r <- readRDS(s$file)

  cat(sprintf(
    "✓ %-28s | objects: %s\n",
    s$file,
    paste(names(r), collapse = ", ")
  ))

  r
})

main <- RES$t23

if (is.null(main))
  stop("Required primary analysis file is missing.")

# ------------------------------------------------------------------------------
# Define replicate-summary function
# ------------------------------------------------------------------------------

summ <- function(dt, by_cols) {

  dt[, .(
    med = median(Individual),
    lo  = quantile(Individual, .025),
    hi  = quantile(Individual, .975)
  ), by = by_cols]

}

# ------------------------------------------------------------------------------
# Figure 2: hierarchical partitioning
# ------------------------------------------------------------------------------

# ------------------------------------------------------------------------------
# Panel a: predictor-block comparison
# ------------------------------------------------------------------------------

pb <- summ(main$block, "term")

pb[, grp := fcase(
  term == "CWM", LAB_CWM,
  term == "FD",  LAB_RAOQ,
  default = LAB_ENV
)]

pb[, grp := factor(
  grp,
  levels = c(
    LAB_CWM,
    LAB_RAOQ,
    LAB_ENV
  )
)]

pb <- pb[-6,]

pb[, term_plot := fcase(
  term == "CWM", "CWM",
  term == "FD",  "Rao's Q",
  default = term
)]

p2a <- ggplot(
  pb,
  aes(
    reorder(term_plot, med),
    med,
    fill = grp
  )
) +

  geom_col(width = .7) +

  geom_errorbar(
    aes(ymin = lo, ymax = hi),
    width = .25
  ) +

  coord_flip() +

  scale_fill_manual(
    values = c(
      FILL_PAIR,
      setNames(COL_ENV, LAB_ENV)
    )
  ) +

  guides(
    fill = guide_legend(nrow = 2)
  ) +

  labs(
    x = NULL,
    y = Y_LAB,
    fill = NULL,
    title = "a  Block-level variance partitioning"
  ) +

  th

# ------------------------------------------------------------------------------
# Panel b: individual predictors
# ------------------------------------------------------------------------------

sv <- summ(main$var, "term")

sv[, type := ifelse(
  grepl("^FD", term),
  LAB_RAOQ,
  LAB_CWM
)]

sv[, term_plot := ifelse(
  grepl("^FD", term),
  gsub("^FD", "Rao's Q", term),
  paste0("CWM_", term)
)]

p2b <- ggplot(
  sv,
  aes(
    reorder(term_plot, med),
    med,
    fill = type
  )
) +

  geom_col(width = .7) +

  geom_errorbar(
    aes(ymin = lo, ymax = hi),
    width = .25
  ) +

  coord_flip() +

  scale_fill_manual(
    values = FILL_PAIR
  ) +

  guides(
    fill = guide_legend(nrow = 2)
  ) +

  labs(
    x = NULL,
    y = Y_LAB,
    fill = NULL,
    title = "b  Relative importance of individual predictors"
  ) +

  th

ggsave(
  "Fig2_partition_importance.png",
  p2a | p2b,
  width = 13.5,
  height = 6,
  dpi = 400,
  bg = "white"
)

cat("✓ Figure 2 saved (a: block-level; b: predictor-level).\n")

# ------------------------------------------------------------------------------
# Figure 3: functional dimensions and forest types
# ------------------------------------------------------------------------------

# ------------------------------------------------------------------------------
# Define paired-bar plotting helper
# ------------------------------------------------------------------------------

bar_pair <- function(dt, xvar, xlab, ttl) {

  dt[, term_plot := fcase(
    term == "CWM", LAB_CWM,
    term == "FD",  LAB_RAOQ
  )]

  dt[, term_plot := factor(
    term_plot,
    levels = c(
      LAB_CWM,
      LAB_RAOQ
    )
  )]

  ggplot(
    dt,
    aes(
      .data[[xvar]],
      med,
      fill = term_plot
    )
  ) +

    geom_col(
      position = position_dodge(.75),
      width = .65
    ) +

    geom_errorbar(
      aes(
        ymin = lo,
        ymax = hi
      ),
      position = position_dodge(.75),
      width = .2
    ) +

    scale_fill_manual(
      values = FILL_PAIR
    ) +

    guides(
      fill = guide_legend(nrow = 2)
    ) +

    labs(
      x = xlab,
      y = Y_LAB,
      fill = NULL,
      title = ttl
    ) +

    th
}

# ------------------------------------------------------------------------------
# Panel a: functional dimensions
# ------------------------------------------------------------------------------

pd <- summ(
  main$dim[term %in% c("CWM", "FD")],
  c("dimension", "term")
)

pd[, dimension := factor(
  dimension,
  levels = c(
    "Photo",
    "Struct",
    "LES",
    "Water",
    "Pheno"
  )
)]

p3a <- bar_pair(
  pd,
  "dimension",
  "Functional dimension",
  "a  By functional dimension"
)

# ------------------------------------------------------------------------------
# Panel b: forest types
# ------------------------------------------------------------------------------

pp <- summ(
  main$pft[term %in% c("CWM", "FD")],
  c("PFT5", "term")
)

p3b <- bar_pair(
  pp,
  "PFT5",
  "Forest type",
  "b  By plant functional type"
)

ggsave(
  "Fig3_dimension_pft.png",
  p3a | p3b,
  width = 13.5,
  height = 6,
  dpi = 400,
  bg = "white"
)

cat("✓ Figure 3 saved.\n")

# ------------------------------------------------------------------------------
# Plot rolling HP results and convergence criterion
# ------------------------------------------------------------------------------
summ_roll <- function(rr) summ(rr[term %in% c("CWM","FD")], c("grad_center","term"))

find_mark <- function(s) {
  w <- dcast(s, grad_center ~ term, value.var = "med"); setorder(w, grad_center)
  w[, gap := CWM - FD]
  sg <- sign(w$gap)
  cross <- if (any(diff(sg) != 0, na.rm = TRUE))
    w$grad_center[which(diff(sg) != 0)[1] + 1] else NA_real_
  thr <- 0.25 * max(w$gap, na.rm = TRUE)
  i <- which(w$gap <= thr)
  conv <- if (length(i)) w$grad_center[i[1]] else NA_real_
  list(cross = cross, conv = conv)
}

plot_roll <- function(rr, xlab, ttl, mark = c("none","conv","cross"), ylim = NULL) {
  mark <- match.arg(mark)
  s <- summ_roll(rr); m <- find_mark(s)
  p <- ggplot(s, aes(grad_center, med, colour = term, fill = term)) +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = .18, colour = NA) +
    geom_line(linewidth = 1.3) +
    scale_colour_manual(values = c(CWM = COL_CWM, FD = COL_FD),
                        labels = c(LAB_CWM, LAB_FD)) +
    scale_fill_manual(values = c(CWM = COL_CWM, FD = COL_FD), guide = "none") +
    guides(colour = guide_legend(nrow = 2)) +
    labs(x = xlab, y = Y_LAB, colour = NULL, title = ttl) + th
  if (!is.null(ylim)) p <- p + coord_cartesian(ylim = ylim)
  xv <- switch(mark, conv = m$conv, cross = m$cross, none = NA_real_)
  if (!is.na(xv))
    p <- p + geom_vline(xintercept = xv, linetype = "dotted", colour = "grey35") +
    annotate("text", x = xv, y = Inf,
             label = ifelse(mark == "cross", "crossover", "convergence"),
             vjust = 1.6, hjust = -0.08, size = 5, colour = "grey35")
  p
}

p4 <- plot_roll(main$roll_ai,  "Aridity index P/PET (dry \u2192 humid)",
                "Along the aridity gradient", mark = "conv")
ggsave("Fig4_aridity_gradient.png", p4, width = 8, height = 5.8, dpi = 400, bg = "white")

p5 <- plot_roll(main$roll_age, "Stand age (years)",
                "Along the successional gradient", mark = "none")
ggsave("Fig5_age_gradient.png", p5, width = 8, height = 5.8, dpi = 400, bg = "white")
cat("\u2713 Figures 4 and 5 saved.\n")

# ------------------------------------------------------------------------------
# Supplementary comparison across available result files
# ------------------------------------------------------------------------------
avail <- names(RES)[!sapply(RES, is.null)]
if (length(avail) > 1) {
  cat("\n[SI] Cross-product comparison ...\n")

  blk <- rbindlist(lapply(avail, function(k)
    summ(RES[[k]]$block, "term")[, source := SRC[[k]]$lab][]))
  blk[, source := factor(source, levels = sapply(SRC[avail], `[[`, "lab"))]
  ord <- summ(main$block, "term")[order(-med), term]
  blk[, term := factor(term, levels = rev(ord))]

  sa <- ggplot(blk, aes(term, med, fill = source)) +
    geom_col(position = position_dodge(.8), width = .72) +
    geom_errorbar(aes(ymin = lo, ymax = hi), position = position_dodge(.8), width = .22) +
    coord_flip() +
    scale_fill_brewer(palette = "Set2") +
    guides(fill = guide_legend(nrow = 2)) +
    labs(x = NULL, y = Y_LAB, fill = NULL, title = "a  Block-level effects") + th

  vr <- rbindlist(lapply(avail, function(k) {
    v <- summ(RES[[k]]$var, "term")[order(-med)][, rank := .I][]
    v[, source := SRC[[k]]$lab][, .(term, rank, source)]
  }))
  vr[, source := factor(source, levels = sapply(SRC[avail], `[[`, "lab"))]
  vord <- summ(main$var, "term")[order(-med), term]
  vr[, term := factor(term, levels = rev(vord))]

  sb <- ggplot(vr, aes(rank, term, colour = source, shape = source)) +
    geom_point(size = 2.6, alpha = .85) +
    scale_colour_brewer(palette = "Set2") +
    guides(colour = guide_legend(nrow = 2), shape = guide_legend(nrow = 2)) +
    labs(x = "Rank (1 = most important)", y = NULL, colour = NULL, shape = NULL,
         title = "b  Predictor rank across data sources") + th

  roll_multi <- function(slot_name, xlab, ttl) {
    d <- rbindlist(lapply(avail, function(k) {
      s <- summ_roll(RES[[k]][[slot_name]])[term == "CWM"]
      s[, source := SRC[[k]]$lab][]
    }))
    d[, source := factor(source, levels = sapply(SRC[avail], `[[`, "lab"))]
    ggplot(d, aes(grad_center, med, colour = source, fill = source)) +
      geom_ribbon(aes(ymin = lo, ymax = hi), alpha = .13, colour = NA) +
      geom_line(linewidth = 1.15) +
      scale_colour_brewer(palette = "Set2") +
      scale_fill_brewer(palette = "Set2", guide = "none") +
      guides(colour = guide_legend(nrow = 2)) +
      labs(x = xlab, y = Y_LAB, colour = NULL, title = ttl) + th
  }
  sc <- roll_multi("roll_ai",  "Aridity index P/PET", "c  Trait composition along aridity")
  sd <- roll_multi("roll_age", "Stand age (years)",   "d  Trait composition along stand age")

  fig_si <- (sa | sb) / (sc | sd) + plot_layout(guides = "collect") &
    theme(legend.position = "bottom")
  ggsave("FigS_source_robustness.png", fig_si,
         width = 13.5, height = 10.5, dpi = 400, bg = "white")
  cat("\u2713 FigS_source_robustness.png saved.\n")
}

# ------------------------------------------------------------------------------
# Export summary tables and consistency statistics
# ------------------------------------------------------------------------------
cat("\n================ Primary analysis summary================\n")
cat("\n--- Figure 2a: block-level results ---\n")
print(pb[order(-med), .(term, med = round(med, 4),
                        lo = round(lo, 4), hi = round(hi, 4))])

d_cf <- dcast(main$block[term %in% c("CWM","FD")], rep ~ term, value.var = "Individual")
d_cf[, delta := CWM - FD]
cat(sprintf("\n\u2605 CWM = %.4f | FD = %.4f | ratio = %.1f\n",
            median(d_cf$CWM), median(d_cf$FD), median(d_cf$CWM)/median(d_cf$FD)))
cat(sprintf("\u2605 \u0394adjR\u00B2 = %.4f  95%%CI [%.4f, %.4f] | CWM>FD = %.1f%%\n",
            median(d_cf$delta), quantile(d_cf$delta,.025),
            quantile(d_cf$delta,.975), 100*mean(d_cf$delta > 0)))

cat("\n--- Figure 2b: predictor ranking ---\n")
print(sv[order(-med)][, .(term, type, med = round(med, 4))])

cat("\n--- Figure 3a: functional dimensions ---\n")
dw <- dcast(pd, dimension ~ term, value.var = "med")
print(dw[, .(dimension, CWM = round(CWM,4), FD = round(FD,4),
             ratio = round(CWM/FD, 1))][order(-ratio)])

cat("\n--- Figure 3b: results by PFT ---\n")
pw <- dcast(pp, PFT5 ~ term, value.var = "med")
print(pw[, .(PFT5, CWM = round(CWM,4), FD = round(FD,4),
             ratio = round(CWM/FD, 1))][order(-CWM)])

roll_tab <- function(rr, grad, src) {
  s <- summ_roll(rr); w <- dcast(s, grad_center ~ term, value.var = "med")
  setorder(w, grad_center); w[, `:=`(ratio = CWM/FD, gradient = grad, source = src)][]
}
tab <- rbindlist(lapply(avail, function(k) rbindlist(list(
  roll_tab(RES[[k]]$roll_ai,  "aridity",   SRC[[k]]$lab),
  roll_tab(RES[[k]]$roll_age, "stand_age", SRC[[k]]$lab)))), fill = TRUE)
fwrite(tab, "rolling_summary_table.csv")

cat("\n--- Environmental-gradient summary ---\n")
for (g in c("aridity","stand_age")) {
  cat(sprintf("\n%s:\n", g))
  for (s in unique(tab$source)) {
    d <- tab[gradient == g & source == s]; if (!nrow(d)) next
    cat(sprintf("  %-22s CWM %.3f (@%.2f) \u2192 %.3f | ratio %.1f\u2013%.1f\n",
                s, max(d$CWM), d$grad_center[which.max(d$CWM)],
                d$CWM[nrow(d)], min(d$ratio), max(d$ratio)))
  }
}

if (length(avail) > 1) {
  cat("\n================ Cross-product consistency ================\n")
  ref <- "t23"; others <- setdiff(avail, ref)

  cons <- rbindlist(lapply(others, function(k) {
    a <- summ(RES[[ref]]$var, "term")[order(-med)][, rank := .I][, .(term, ra = rank)]
    b <- summ(RES[[k]]$var,   "term")[order(-med)][, rank := .I][, .(term, rb = rank)]
    m <- merge(a, b, by = "term")
    rho_v <- cor(m$ra, m$rb, method = "spearman")

    a2 <- summ(RES[[ref]]$block, "term")[order(-med)][, rank := .I][, .(term, ra = rank)]
    b2 <- summ(RES[[k]]$block,   "term")[order(-med)][, rank := .I][, .(term, rb = rank)]
    m2 <- merge(a2, b2, by = "term")
    rho_b <- cor(m2$ra, m2$rb, method = "spearman")

    gcor <- sapply(c("roll_ai","roll_age"), function(sl) {
      x <- summ_roll(RES[[ref]][[sl]])[term=="CWM"][order(grad_center), med]
      y <- summ_roll(RES[[k]][[sl]])[term=="CWM"][order(grad_center), med]
      n <- min(length(x), length(y)); cor(x[1:n], y[1:n])
    })

    cw <- function(z) { d <- dcast(RES[[z]]$block[term %in% c("CWM","FD")],
                                   rep ~ term, value.var="Individual")
    c(median(d$CWM), median(d$FD)) }
    r0 <- cw(ref); r1 <- cw(k)

    data.table(comparison = paste(SRC[[ref]]$lab, "vs", SRC[[k]]$lab),
               var_rank_rho = round(rho_v, 3), block_rank_rho = round(rho_b, 3),
               curve_r_aridity = round(gcor[1], 3), curve_r_age = round(gcor[2], 3),
               CWM_ref = round(r0[1],4), CWM_alt = round(r1[1],4),
               ratio_ref = round(r0[1]/r0[2],1), ratio_alt = round(r1[1]/r1[2],1))
  }))
  print(cons)
  fwrite(cons, "HP_source_consistency.csv")
  cat("\nInterpretation:\u03C1 > 0.85 and comparable effect ratios \u2192 support robustness across products and STL windows\n")
}

cat("\n\u2713 Summary tables were written to the configured output directory.\n")

# ------------------------------------------------------------------------------
# With-LAI sensitivity plotting block
# ------------------------------------------------------------------------------
library(data.table)
library(ggplot2)
library(patchwork)

HP_DIR <- file.path(RESULT_DIR, "hp_with_lai")
if (!dir.exists(HP_DIR)) {
  stop(sprintf("Required with-LAI result directory not found: %s", HP_DIR),
       call. = FALSE)
}
setwd(HP_DIR)

# ------------------------------------------------------------------------------
# Define colours and labels for with-LAI sensitivity
# ------------------------------------------------------------------------------

COL_CWM  <- "#2C6E9B"
COL_RAOQ <- "#E08A2E"
COL_ENV  <- "grey65"

LAB_CWM  <- "Trait composition (CWM)"
LAB_RAOQ <- "Trait heterogeneity (Rao's Q)"
LAB_ENV  <- "Others"

FILL_PAIR <- setNames(
  c(COL_CWM, COL_RAOQ),
  c(LAB_CWM, LAB_RAOQ)
)

th <- theme_bw(base_size = 16) +
  theme(
    legend.position = "top",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold", size = 12)
  )

Y_LAB <- expression("Independent effect (adj. " * R^2 * ")")

# ------------------------------------------------------------------------------
# Read with-LAI HP results
# ------------------------------------------------------------------------------

main <- readRDS("HP_results_all.rds")

if (is.null(main))
  stop("Required primary analysis file is missing.")

# ------------------------------------------------------------------------------
# Define replicate-summary function
# ------------------------------------------------------------------------------

summ <- function(dt, by_cols) {

  dt[, .(
    med = median(Individual),
    lo  = quantile(Individual, .025),
    hi  = quantile(Individual, .975)
  ), by = by_cols]

}

# ------------------------------------------------------------------------------
# Plot with-LAI predictor contributions
# ------------------------------------------------------------------------------

# ------------------------------------------------------------------------------
# Panel a: block-level contributions
# ------------------------------------------------------------------------------

pb <- summ(main$block, "term")

pb[, grp := fcase(
  term == "CWM", LAB_CWM,
  term == "FD",  LAB_RAOQ,
  default = LAB_ENV
)]

pb[, grp := factor(
  grp,
  levels = c(
    LAB_CWM,
    LAB_RAOQ,
    LAB_ENV
  )
)]

pb <- pb[-6,]

pb[, term_plot := fcase(
  term == "CWM", "CWM",
  term == "FD",  "Rao's Q",
  default = term
)]

p2a <- ggplot(
  pb,
  aes(
    reorder(term_plot, med),
    med,
    fill = grp
  )
) +

  geom_col(width = .7) +

  geom_errorbar(
    aes(
      ymin = lo,
      ymax = hi
    ),
    width = .25
  ) +

  coord_flip() +

  scale_fill_manual(
    values = c(
      FILL_PAIR,
      setNames(COL_ENV, LAB_ENV)
    )
  ) +

  guides(
    fill = guide_legend(nrow = 2)
  ) +

  labs(
    x = NULL,
    y = Y_LAB,
    fill = NULL,
    title = "a  Block-level variance partitioning"
  ) +

  th

# ------------------------------------------------------------------------------
# Panel b: individual-predictor contributions
# ------------------------------------------------------------------------------

sv <- summ(main$var, "term")

sv[, type := ifelse(
  grepl("^FD", term),
  LAB_RAOQ,
  LAB_CWM
)]

sv[, term_plot := ifelse(
  grepl("^FD", term),
  gsub("^FD", "Rao's Q", term),
  paste0("CWM_", term)
)]

p2b <- ggplot(
  sv,
  aes(
    reorder(term_plot, med),
    med,
    fill = type
  )
) +

  geom_col(width = .7) +

  geom_errorbar(
    aes(
      ymin = lo,
      ymax = hi
    ),
    width = .25
  ) +

  coord_flip() +

  scale_fill_manual(
    values = FILL_PAIR
  ) +

  guides(
    fill = guide_legend(nrow = 2)
  ) +

  labs(
    x = NULL,
    y = Y_LAB,
    fill = NULL,
    title = "b  Relative importance of individual predictors"
  ) +

  th

# ------------------------------------------------------------------------------
# Save with-LAI figure
# ------------------------------------------------------------------------------

ggsave(
  "Fig2_partition_importance_LAI.png",
  p2b,
  width = 7,
  height = 6,
  dpi = 400,
  bg = "white"
)

cat("✓ Figure 2b saved.\n")
