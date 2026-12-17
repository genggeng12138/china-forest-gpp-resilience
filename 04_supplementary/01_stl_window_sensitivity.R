# ==============================================================================
# Sensitivity to STL trend-smoothing windows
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
# Load package dependencies
# ------------------------------------------------------------------------------
library(terra)
library(ggplot2)
library(patchwork)
library(ggridges)
library(dplyr)
library(tidyr)
library(viridis)
library(scales)
library(mgcv)
library(DiagrammeR)
library(DiagrammeRsvg)
library(rsvg)

library(terra)
library(tidyterra)
library(sf)
library(ggspatial)
library(cowplot)

# ------------------------------------------------------------------------------
# Load December AC1 rasters for STL trend windows 23 and 61
# ------------------------------------------------------------------------------
ac1_23 <- rast(file.path(INPUT_DIR, "PML_v22_GPP", "GPP_1000m_Monthly_Resilience", paste0(2005:2020, "12.tif")))
ac1_61 <- rast(file.path(INPUT_DIR, "PML_v22_GPP", "GPP_1000m_Monthly_Resilience_twindow61", paste0(2005:2020, "12.tif")))
ac1_61 <- resample(ac1_61,ac1_23)
n_years <- nlyr(ac1_23)
years <- 2005:(2005 + n_years - 1)
th <- theme_bw(base_size = 16) +
  theme(
    legend.position = "top",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold", size = 12)
  )
r_yearly <- sapply(1:n_years, function(i) {
  r_pair <- c(ac1_23[[i]], ac1_61[[i]])
  cor_val <- layerCor(r_pair, "pearson", na.rm = TRUE)$correlation[1, 2]
  return(cor_val)
})

df_r <- data.frame(Year = years, Pearson_r = r_yearly)

# ------------------------------------------------------------------------------
# Plot annual spatial correlation between the two AC1 products
# ------------------------------------------------------------------------------
p_yearly <- ggplot(df_r, aes(x = Year, y = Pearson_r)) +
  geom_line(color = "#2C6E9B", linewidth = 1) +
  geom_point(color = "#E08A2E", size = 3) +
  scale_y_continuous(limits = c(0.8, 1.0)) +
  labs(x = "Year", y = "Pearson correlation (t23 vs t61)",
       title = "SI: Robustness of AC1 across different STL time windows over time") +
  theme_bw(base_size = 12) +
  theme(text = element_text(family = "serif")) + th

print(p_yearly)
ggsave(file.path(FIGURE_DIR, "supplementary", "SI_STL_yearly_correlation.png"), p_yearly, width = 6, height = 4, dpi = 300)

# ------------------------------------------------------------------------------
# Additional spatial and trend comparison of the two products
# ------------------------------------------------------------------------------
library(terra)
library(sf)
library(ggplot2)
library(tidyterra)
library(cowplot)
library(dplyr)

out_dir <- file.path(FIGURE_DIR, "supplementary")
cache_dir <- file.path(CACHE_DIR, "stl_sensitivity")
for (directory in c(out_dir, cache_dir)) {
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
}

# ------------------------------------------------------------------------------
# Configure raster input and output paths
# ------------------------------------------------------------------------------
dir_t23_annual <- file.path(INPUT_DIR, "PML_v22_GPP", "GPP_1000m_Monthly_Resilience")
dir_t61_annual <- file.path(INPUT_DIR, "PML_v22_GPP", "GPP_1000m_Monthly_Resilience_twindow61")
f_t23_whole    <- file.path(INPUT_DIR, "PML_v22_GPP", "GPP_1000m_Total_Resilience", "GPP_1000m_Overall_AC1_2001_2020.tif")
f_t61_whole    <- file.path(INPUT_DIR, "PML_v22_GPP", "GPP_1000m_Total_Resilience_twindow61", "GPP_1000m_Overall_AC1_2001_2020_twindow61.tif")

years_ac1 <- 2005:2020
P_SIG     <- 0.05
STIPPLE_N <- 6000

china_albers <- "+proj=aea +lat_1=25 +lat_2=47 +lat_0=30 +lon_0=105 +x_0=0 +y_0=0 +ellps=WGS84 +datum=WGS84 +units=m +no_defs"
china_border <- st_read("https://geo.datav.aliyun.com/areas_v3/bound/100000.json", quiet = TRUE) |>
  st_transform(china_albers)

bbox_main_albers <- st_bbox(st_transform(st_as_sfc(st_bbox(
  c(xmin = 80, xmax = 132, ymin = 13, ymax = 53), crs = st_crs(4326))), china_albers))
bbox_scs_albers <- st_bbox(st_transform(st_as_sfc(st_bbox(
  c(xmin = 106, xmax = 120, ymin = 2, ymax = 24), crs = st_crs(4326))), china_albers))

# ------------------------------------------------------------------------------
# Pixel-level trend function and cache handling
# ------------------------------------------------------------------------------
trend_sen_mk <- function(x) {
  if (sum(!is.na(x)) < 8) return(c(NA, NA))
  y <- as.numeric(x); t <- seq_along(y)
  ok <- !is.na(y); y <- y[ok]; t <- t[ok]
  cmb <- combn(length(y), 2)
  slp <- median((y[cmb[2, ]] - y[cmb[1, ]]) / (t[cmb[2, ]] - t[cmb[1, ]]), na.rm = TRUE)
  n <- length(y)
  S <- sum(sign(outer(y, y, "-")[lower.tri(matrix(0, n, n))]))
  varS <- n * (n - 1) * (2 * n + 5) / 18
  Z <- if (S > 0) (S - 1) / sqrt(varS) else if (S < 0) (S + 1) / sqrt(varS) else 0
  c(slp, 2 * (1 - pnorm(abs(Z))))
}

get_trend <- function(dir_annual, tag) {
  f_cache <- file.path(cache_dir, paste0("AC1trend_", tag, ".tif"))
  if (file.exists(f_cache)) {
    cat(sprintf("   -> Using cached trend raster: %s\n", tag)); return(rast(f_cache))
  }
  cat(sprintf("   -> Calculating trend: %s ...\n", tag))
  files <- file.path(dir_annual, paste0(years_ac1, "12.tif"))
  r <- rast(files)
  r_tr <- app(r, fun = trend_sen_mk, cores = 100)
  names(r_tr) <- c("slope", "pval")
  writeRaster(r_tr, f_cache, overwrite = TRUE)
  r_tr
}

cat("[Module A] pixel-level trends\n")
tr23 <- rast(file.path(INPUT_DIR, "PML_v22_GPP", "DualTrend_GPP_1000m_RES.tif"))[[1:2]]
tr61 <- rast(file.path(INPUT_DIR, "PML_v22_GPP", "DualTrend_GPP_1000m_RES_twindow61.tif"))[[1:2]]

wh23 <- rast(f_t23_whole)
wh61 <- rast(f_t61_whole)

# ------------------------------------------------------------------------------
# Project rasters and extract significance points
# ------------------------------------------------------------------------------
to_albers <- function(r) project(r, china_albers)

tr23_a <- to_albers(tr23); tr61_a <- to_albers(tr61)
wh23_a <- to_albers(wh23); wh61_a <- to_albers(wh61)

get_stipple <- function(r_trend, n_max = STIPPLE_N) {
  sig <- r_trend[["sen_p_value"]] < P_SIG
  sig[sig == 0] <- NA
  pts <- as.points(sig, na.rm = TRUE)
  df <- as.data.frame(crds(pts))
  if (nrow(df) > n_max) df <- df[sample(nrow(df), n_max), ]
  names(df) <- c("x", "y"); df
}
sp23 <- get_stipple(tr23_a); sp61 <- get_stipple(tr61_a)
cat(sprintf("   Significant pixels sampled: t23 = %d, t61 = %d\n", nrow(sp23), nrow(sp61)))

# ------------------------------------------------------------------------------
# Define map plotting helper
# ------------------------------------------------------------------------------
LIM_TREND <- c(-0.05, 0.05)
LIM_AC1   <- c(-0.2, 1)

make_panel <- function(r, layer, stipple = NULL, pal, lims, legend_title,
                       direction = 1, tag_label = "") {
  r_use <- if (is.null(layer)) r else r[[layer]]

  is_distiller <- pal %in% c("RdBu", "Spectral", "Blues", "Greens", "Oranges", "Purples")

  if (is_distiller) {
    base_fill <- scale_fill_distiller(
      palette = pal, direction = direction, name = legend_title,
      na.value = "transparent", limits = lims, oob = scales::squish,
      guide = guide_colorbar(title.position = "top", title.hjust = 0.5,
                             barwidth = unit(100, "mm"), barheight = unit(4, "mm"),
                             frame.colour = "black", ticks.colour = "black")
    )
  } else {
    base_fill <- scale_fill_viridis_c(
      option = pal, direction = direction, name = legend_title,
      na.value = "transparent", limits = lims, oob = scales::squish,
      guide = guide_colorbar(title.position = "top", title.hjust = 0.5,
                             barwidth = unit(100, "mm"), barheight = unit(4, "mm"),
                             frame.colour = "black", ticks.colour = "black")
    )
  }

  p_main <- ggplot() +
    geom_spatraster(data = r_use) +
    { if (!is.null(stipple))
      geom_point(data = stipple, aes(x, y), size = 0.05, alpha = 0.35,
                 colour = "grey15", shape = 16) } +
    geom_sf(data = china_border, fill = NA, colour = "black", linewidth = 0.4) +
    base_fill +
    coord_sf(expand = FALSE, datum = st_crs(4326),
             xlim = c(bbox_main_albers["xmin"], bbox_main_albers["xmax"]),
             ylim = c(bbox_main_albers["ymin"], bbox_main_albers["ymax"])) +
    scale_x_continuous(breaks = seq(80, 130, 20), labels = \(x) paste0(x, "\u00B0E")) +
    scale_y_continuous(breaks = seq(20, 50, 10), labels = \(x) paste0(x, "\u00B0N")) +
    theme_minimal() + labs(x = NULL, y = NULL) +
    theme(panel.grid.major = element_blank(), panel.background = element_blank(),
          panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.6),
          axis.text = element_text(family = "serif", colour = "black", size = 12),
          legend.position = "bottom", legend.direction = "horizontal",
          legend.text = element_text(family = "serif", size = 12),
          legend.title = element_text(family = "serif", size = 14, face = "bold"),
          plot.margin = margin(4, 4, 4, 4))

  if (is_distiller) {
    p_scs <- ggplot() +
      geom_spatraster(data = r_use) +
      geom_sf(data = china_border, fill = NA, colour = "black", linewidth = 0.4) +
      scale_fill_distiller(palette = pal, direction = direction, na.value = "transparent",
                           limits = lims, oob = scales::squish, guide = "none") +
      coord_sf(expand = FALSE,
               xlim = c(bbox_scs_albers["xmin"], bbox_scs_albers["xmax"]),
               ylim = c(bbox_scs_albers["ymin"], bbox_scs_albers["ymax"])) +
      theme_void() +
      theme(panel.background = element_rect(fill = "white", colour = NA),
            panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5),
            plot.margin = margin(0, 0, 0, 0))
  } else {
    p_scs <- ggplot() +
      geom_spatraster(data = r_use) +
      geom_sf(data = china_border, fill = NA, colour = "black", linewidth = 0.4) +
      scale_fill_viridis_c(option = pal, direction = direction, na.value = "transparent",
                           limits = lims, oob = scales::squish, guide = "none") +
      coord_sf(expand = FALSE,
               xlim = c(bbox_scs_albers["xmin"], bbox_scs_albers["xmax"]),
               ylim = c(bbox_scs_albers["ymin"], bbox_scs_albers["ymax"])) +
      theme_void() +
      theme(panel.background = element_rect(fill = "white", colour = NA),
            panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5),
            plot.margin = margin(0, 0, 0, 0))
  }

  ggdraw(p_main) +
    draw_plot(p_scs, x = 0.812, y = 0.285, width = 0.158, height = 0.24) +
    draw_label(tag_label, x = 0.03, y = 0.97, hjust = 0, vjust = 1,
               fontfamily = "serif", fontface = "bold", size = 13)
}
cat("\n[Module C] rendering the 2 x 2 panel figure\n")
pa <- make_panel(tr23_a, "sen_slope", sp23, "RdBu",   LIM_TREND,
                 expression("AC1 trend (yr"^-1*")"), direction = 1,  tag_label = "a")
pb <- make_panel(tr61_a, "sen_slope", sp61, "RdBu",   LIM_TREND,
                 expression("AC1 trend (yr"^-1*")"), direction = 1,  tag_label = "b")
pc <- make_panel(wh23_a, NULL, NULL,   "magma",  LIM_AC1, "GPP AC1", direction = -1, tag_label = "c")
pd <- make_panel(wh61_a, NULL, NULL,   "magma",  LIM_AC1, "GPP AC1", direction = -1, tag_label = "d")

fig <- plot_grid(pc, pd, pa, pb, ncol = 2, align = "hv")
title_row <- plot_grid(
  ggdraw() + draw_label("t.window = 23 months", fontfamily = "serif", fontface = "bold", size = 13),
  ggdraw() + draw_label("t.window = 61 months", fontfamily = "serif", fontface = "bold", size = 13),
  ncol = 2)
fig_final <- plot_grid(title_row, fig, ncol = 1, rel_heights = c(0.04, 1))

ggsave(file.path(out_dir, "SI_AC1_twindow_robustness.png"), fig_final,
       width = 12, height = 14, dpi = 400, bg = "white")

# ------------------------------------------------------------------------------
# Compute and export robustness statistics
# ------------------------------------------------------------------------------
cat("\n[Module D] calculating robustness statistics\n")

wh61_r <- resample(wh61, wh23)
tr61_r <- resample(tr61, tr23)

r_whole <- layerCor(c(wh23, wh61_r), "pearson", na.rm = TRUE)$correlation[1, 2]
r_slope <- layerCor(c(tr23[["sen_slope"]], tr61_r[["sen_slope"]]), "pearson", na.rm = TRUE)$correlation[1, 2]

gstat <- function(r, f) as.numeric(global(r, f, na.rm = TRUE)[[1]])

sig_frac <- function(tr) {
  s <- gstat(tr[["sen_p_value"]] < P_SIG, "mean")
  neg <- gstat((tr[["sen_p_value"]] < P_SIG) & (tr[["sen_slope"]] < 0), "mean")
  pos <- gstat((tr[["sen_p_value"]] < P_SIG) & (tr[["sen_slope"]] > 0), "mean")
  c(sig = s, sig_neg = neg, sig_pos = pos)
}
s23 <- sig_frac(tr23); s61 <- sig_frac(tr61_r)

stat_tbl <- data.frame(
  metric = c("AC1_whole_median", "AC1_whole_mean",
             "trend_median", "trend_mean",
             "frac_significant", "frac_sig_negative", "frac_sig_positive"),

  t_window_23 = c(
    global(wh23, median, na.rm = TRUE)[1,1],
    global(wh23, mean, na.rm = TRUE)[1,1],
    global(tr23[["sen_slope"]], median, na.rm = TRUE)[1,1],
    global(tr23[["sen_slope"]], mean, na.rm = TRUE)[1,1],
    s23["sig"], s23["sig_neg"], s23["sig_pos"]
  ),

  t_window_61 = c(
    global(wh61_r, median, na.rm = TRUE)[1,1],
    global(wh61_r, mean, na.rm = TRUE)[1,1],
    global(tr61_r[["sen_slope"]], median, na.rm = TRUE)[1,1],
    global(tr61_r[["sen_slope"]], mean, na.rm = TRUE)[1,1],
    s61["sig"], s61["sig_neg"], s61["sig_pos"]
  )
)
stat_tbl$difference <- stat_tbl$t_window_61 - stat_tbl$t_window_23

cor_tbl <- data.frame(
  metric = c("spatial_r_AC1_whole", "spatial_r_trend"),
  t_window_23 = NA, t_window_61 = NA,
  difference = c(r_whole, r_slope))

out_tbl <- rbind(stat_tbl, cor_tbl)
write.csv(out_tbl, file.path(out_dir, "SI_AC1_twindow_robustness_stats.csv"), row.names = FALSE)

cat("\n===== Key robustness statistics =====\n")
cat(sprintf("Spatial correlation of overall-period AC1 (20-year product): r = %.3f\n", r_whole))
cat(sprintf("Spatial correlation of trend slopes: r = %.3f\n", r_slope))
cat(sprintf("Median AC1: t23 = %.3f, t61 = %.3f (difference %.3f)\n",
            stat_tbl$t_window_23[1], stat_tbl$t_window_61[1], stat_tbl$difference[1]))
cat(sprintf("Fraction of significant pixels: t23 = %.1f%%, t61 = %.1f%%\n",
            100 * s23["sig"], 100 * s61["sig"]))
cat("\nInterpretation: r > 0.85 and the median difference < 0.05 -> AC1 is robust to the STL trend window\n")
cat("\u2713 Robustness figures and statistics were saved.\n")
