# ==============================================================================
# Spatial and temporal patterns of GPP AC1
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
# Load plotting and spatial packages
# ------------------------------------------------------------------------------
library(terra)
library(tidyterra)
library(sf)
library(ggplot2)
library(patchwork)
library(cowplot)
library(ggridges)
library(dplyr)
library(mgcv)
library(data.table)
library(trend)

out_dir <- file.path(FIGURE_DIR, "main")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

set.seed(2026)

# ------------------------------------------------------------------------------
# Set map projection, boundaries and theme
# ------------------------------------------------------------------------------
china_albers <- paste("+proj=aea +lat_1=25 +lat_2=47 +lat_0=30 +lon_0=105",
                      "+x_0=0 +y_0=0 +ellps=WGS84 +datum=WGS84 +units=m +no_defs")

china_border <- st_read("https://geo.datav.aliyun.com/areas_v3/bound/100000.json",
                        quiet = TRUE) %>% st_transform(china_albers)

bbox_main_albers <- st_bbox(st_transform(st_as_sfc(st_bbox(
  c(xmin = 73, xmax = 132, ymin = 13, ymax = 53), crs = st_crs(4326))), china_albers))
bbox_scs_albers  <- st_bbox(st_transform(st_as_sfc(st_bbox(
  c(xmin = 106, xmax = 120, ymin = 2, ymax = 24), crs = st_crs(4326))), china_albers))

TXT   <- "serif"
COL_L <- "#4575b4"
COL_H <- "#d73027"

theme_pub <- function(base = 15) {
  theme_bw(base_size = base) +
    theme(text = element_text(family = TXT, colour = "black"),
          axis.text = element_text(colour = "black"),
          panel.grid.minor = element_blank(),
          panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.6))
}

# ------------------------------------------------------------------------------
# Prepare the whole-period GPP AC1 and PFT rasters
# ------------------------------------------------------------------------------
r_FC <- sum(rast(file.path(INPUT_DIR, "China_Forest_Dataset_v1.0", "Forest_Cover", paste0(2001:2020, ".tif"))), na.rm = TRUE)

r_GPP <- rast(file.path(INPUT_DIR, "PML_v22_GPP", "GPP_1000m_Total_Resilience", "GPP_1000m_Overall_AC1_2001_2020.tif"))
r_GPP <- mask(resample(crop(r_GPP, ext(r_FC)), r_FC), r_FC)

r_PFT <- modal(rast(file.path(INPUT_DIR, "China_Forest_Dataset_v1.0", "PFT", paste0(2001:2020, ".tif"))), na.rm = TRUE, ties = "first")
r_PFT <- mask(r_PFT, r_FC)

gpp_rast <- project(r_GPP, china_albers)
pft_rast <- project(r_PFT, china_albers, method = "near")

dir.create(file.path(CACHE_DIR, "spatial_temporal"), showWarnings = FALSE, recursive = TRUE)
writeRaster(gpp_rast, file.path(CACHE_DIR, "spatial_temporal", "gpp_ac1_albers.tif"),
            overwrite = TRUE)

# ------------------------------------------------------------------------------
# Read or construct annual area-weighted mean AC1 and compute Sen trend
# ------------------------------------------------------------------------------
yr_file <- file.path(RESULT_DIR, "gpp_ac1_yearly.csv")

if (!file.exists(yr_file)) {
  df_yr <- rbindlist(lapply(2005:2020, function(y) {
    r  <- rast(file.path(INTERMEDIATE_DIR, "stage_13", paste0(y, ".tif")))[["PML_GPP_RES"]]
    r  <- mask(crop(r, r_FC), r_FC)
    wm <- global(r, "mean", weights = cellSize(r, unit = "km"), na.rm = TRUE)
    data.table(Year = y, AC1 = wm[["weighted_mean"]])
  }))
  fwrite(df_yr, yr_file)
} else {
  df_yr <- fread(yr_file)
}

sen   <- sens.slope(df_yr$AC1)
slope <- sen$estimates
pval  <- sen$p.value

# ------------------------------------------------------------------------------
# Prepare point-level inputs for forest-type and gradient panels
# ------------------------------------------------------------------------------
dat <- as.data.table(readRDS(check_input_file(SEM_DATA_FILE, "prepared analysis data")))
RESP <- "PML_GPP_RES"

dat[, PFT5 := factor(fcase(
  PFT %in% c(10, 20, 30), "DBF",
  PFT == 40,              "DNF",
  PFT %in% c(50, 60),     "EBF",
  PFT %in% c(70, 80),     "ENF",
  PFT == 90,              "Mixed"),
  levels = c("DBF", "DNF", "EBF", "ENF", "Mixed"))]
dat <- dat[Forest_Age > 0 & !is.na(get(RESP)) & !is.na(AI)]

if (!exists("THIN_KM")) THIN_KM <- 30
thin_once <- function(d, dist_km = THIN_KM, n_max = 20000) {
  x <- copy(d)
  x[, gy := floor(y / (dist_km / 111.32))]
  x[, gx := floor(x / (dist_km / (111.32 * pmax(cos(y * pi / 180), 0.2))))]
  x <- x[, .SD[sample(.N, 1)], by = .(gx, gy)]
  if (nrow(x) > n_max) x <- x[sample(.N, n_max)]
  x[, c("gx", "gy") := NULL][]
}
d_pt <- thin_once(dat)
cat("Spatially thinned sample size used in panels (b)-(d):", nrow(d_pt), "\n")

library(viridis)

AC1_LIM <- c(0.1, 0.501)

COL_H <- "#B63679"
COL_L <- "#3B0F70"

# ------------------------------------------------------------------------------
# Panel a: main map
# ------------------------------------------------------------------------------
p_main <- ggplot() +
  geom_spatraster(data = gpp_rast) +
  geom_sf(data = china_border, fill = NA, colour = "black", linewidth = 0.4) +
  scale_fill_viridis_c(
    option    = "magma",
    direction = -1,
    name      = expression("GPP AC1  (higher " %->% " lower resilience)"),
    na.value  = "transparent",
    limits    = AC1_LIM,
    oob       = scales::squish,
    breaks    = seq(-0.1, 0.8, 0.1),
    guide = guide_colorbar(title.position = "top", title.hjust = 0.5,
                           barwidth = unit(90, "mm"), barheight = unit(4, "mm"),
                           frame.colour = "black", ticks.colour = "black")) +
  coord_sf(expand = FALSE, crs = china_albers, datum = st_crs(4326),
           xlim = c(bbox_main_albers["xmin"], bbox_main_albers["xmax"]),
           ylim = c(bbox_main_albers["ymin"], bbox_main_albers["ymax"])) +
  scale_x_continuous(breaks = seq(80, 140, 20), labels = \(x) paste0(x, "\u00B0E")) +
  scale_y_continuous(breaks = seq(20, 50, 10), labels = \(x) paste0(x, "\u00B0N")) +
  labs(x = NULL, y = NULL) +
  theme_minimal() +
  theme(text = element_text(family = TXT),
        panel.grid.major = element_blank(),
        panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.6),
        axis.text = element_text(family = TXT, colour = "black", size = 12),
        legend.position = "bottom",
        legend.title = element_text(family = TXT, size = 15),
        legend.text  = element_text(family = TXT, size = 13))

# ------------------------------------------------------------------------------
# Panel a: geographic inset
# ------------------------------------------------------------------------------
p_scs <- ggplot() +
  geom_spatraster(data = gpp_rast) +
  geom_sf(data = china_border, fill = NA, colour = "black", linewidth = 0.4) +
  scale_fill_viridis_c(option = "magma", direction = -1,
                       na.value = "transparent",
                       limits = AC1_LIM, oob = scales::squish,
                       guide = "none") +
  coord_sf(expand = FALSE, crs = china_albers,
           xlim = c(bbox_scs_albers["xmin"], bbox_scs_albers["xmax"]),
           ylim = c(bbox_scs_albers["ymin"], bbox_scs_albers["ymax"])) +
  theme_void() +
  theme(panel.background = element_rect(fill = "white", colour = "black",
                                        linewidth = 0.6))

# ------------------------------------------------------------------------------
# Panel a: annual trend inset
# ------------------------------------------------------------------------------
p_ts <- ggplot(df_yr, aes(Year, AC1)) +
  geom_line(colour = COL_H, linewidth = 0.8) +
  geom_point(colour = COL_H, size = 1.2) +
  geom_smooth(method = "lm", colour = COL_L, linetype = "dashed",
              se = FALSE, linewidth = 0.8) +
  annotate("text", x = -Inf, y = Inf, hjust = -0.1, vjust = 1.6,
           label = sprintf("'Theil-Sen slope' == '%.4f'", slope), parse = TRUE,
           size = 4, family = TXT) +
  annotate("text", x = -Inf, y = Inf, hjust = -1, vjust = 3.1,
           label = ifelse(pval < 0.001, "italic(p) < 0.001",
                          sprintf("italic(p) == '%.3f'", pval)), parse = TRUE,
           size = 4, family = TXT)+
  scale_y_continuous(expand = expansion(mult = c(.25, .25))) +
  labs(x = NULL, y = "GPP AC1") +
  theme_classic() +
  theme(text = element_text(family = TXT),
        axis.text = element_text(size = 10, colour = "black"),
        axis.title = element_text(size = 12),
        panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5),
        plot.background = element_rect(fill = "white", colour = NA))

p_a <- ggdraw(p_main) +
  draw_plot(p_ts, x = 0.11, y = 0.113, width = 0.28, height = 0.29) +
  draw_plot(p_scs, x = 0.74, y = 0.185, width = 0.22, height = 0.28)

d_pt1 <- d_pt[PFT %in% seq(10, 90, 10)]

# ------------------------------------------------------------------------------
# Panel b: forest-type distributions
# ------------------------------------------------------------------------------
p_b <- ggplot(d_pt1, aes(x = .data[[RESP]], y = PFT5, fill = PFT5)) +
  geom_density_ridges(alpha = 0.80, colour = "white", scale = 1.4) +
  scale_fill_viridis_d(option = "mako", begin = 0.15, end = 0.85) +
  scale_x_continuous(limits = c(-0.2,0.8)) +
  labs(x = "GPP AC1", y = NULL) +
  theme_pub() + theme(legend.position = "none")

AC1_MIN <- -0.2
n_before <- nrow(d_pt)
d_pt <- d_pt[get(RESP) >= AC1_MIN]
cat("Pixels excluded because AC1 < ", AC1_MIN, ": ", n_before - nrow(d_pt),
    " (", round(100 * (n_before - nrow(d_pt)) / n_before, 2), "%)\n", sep = "")

# ------------------------------------------------------------------------------
# Panel c: stand-age gradient
# ------------------------------------------------------------------------------
p_c <- ggplot(d_pt, aes(Forest_Age, .data[[RESP]])) +
  geom_hex(bins = 45) +
  scale_fill_gradient(low = "grey88", high = "grey20", name = "Count") +
  geom_smooth(method = "gam", formula = y ~ s(x, bs = "cs"),
              colour = COL_H, fill = COL_H, alpha = 0.30, linewidth = 1.3) +
  scale_y_continuous(limits = c(AC1_MIN, NA)) +
  labs(x = "Stand age (years)", y = "GPP AC1") +
  theme_pub() +
  theme(legend.position = "none")

# ------------------------------------------------------------------------------
# Panel d: aridity gradient
# ------------------------------------------------------------------------------
d_pt <- d_pt[d_pt$AI < 2.3,]
p_d <- ggplot(d_pt, aes(AI, .data[[RESP]])) +
  geom_hex(bins = 45) +
  scale_fill_gradient(low = "grey88", high = "grey20", name = "Count") +
  geom_vline(xintercept = c(0.5, 0.65), linetype = "dashed",
             colour = "black", linewidth = 0.7, alpha = 0.85) +
  geom_smooth(method = "gam", formula = y ~ s(x, bs = "cs"),
              colour = COL_L, fill = COL_L, alpha = 0.30, linewidth = 1.3) +
  annotate("label", x = 0.30, y = Inf, label = "Semi-arid",
           vjust = 1.15, size = 4, family = TXT, fontface = "bold",
           colour = "black", fill = alpha("white", 0.85),
           label.size = 0, label.padding = unit(1.2, "mm")) +
  annotate("label", x = 1.35, y = Inf, label = "Humid",
           vjust = 1.15, size = 4, family = TXT, fontface = "bold",
           colour = "black", fill = alpha("white", 0.85),
           label.size = 0, label.padding = unit(1.2, "mm")) +
  scale_y_continuous(limits = c(AC1_MIN, NA),
                     expand = expansion(mult = c(0.02, 0.12))) +
  labs(x = expression("Aridity index P/PET  (dry " %->% " humid)"),
       y = "GPP AC1") +
  theme_pub() +
  theme(legend.position = "none")

# ------------------------------------------------------------------------------
# Combine and export the figure
# ------------------------------------------------------------------------------
fig1 <- p_a | (p_b / p_c / p_d)
fig1 <- fig1 + plot_layout(widths = c(2.5, 1))

fig1 <- fig1 + plot_annotation(tag_levels = "a")

fig1 <- fig1 & theme(plot.tag = element_text(family = TXT, face = "bold", size = 18))

ggsave(file.path(out_dir, "Figure1_GPP_Resilience_Landscape.png"),
       fig1, width = 18, height = 9, dpi = 500)

cat("\n\u2713 Figure 1 saved to:", out_dir, "\n")

# ------------------------------------------------------------------------------
# Report descriptive statistics
# ------------------------------------------------------------------------------
cat("\n===== Figure 1 summary statistics =====\n")
cat("Median forest GPP AC1 =", round(median(d_pt1[[RESP]]), 3), "\n")
cat("Sen slope =", round(slope, 5), " p =", round(pval, 4), "\n")
print(d_pt1[, .(AC1_med = round(median(get(RESP)), 3),
               AC1_iqr = round(IQR(get(RESP)), 3), N = .N), by = PFT5])
cat("\nNote: annual AC1 values are based on overlapping five-year windows and are temporally dependent.\n")
cat("    Apply an appropriate pre-whitening procedure before interpreting trend significance.\n")

# ------------------------------------------------------------------------------
# Diagnostic: negative AC1 values
# ------------------------------------------------------------------------------
cat("Proportion of pixels with AC1 < 0:", round(100 * mean(dat[[RESP]] < 0), 1), "%\n")
print(dat[, .(pct_neg = round(100 * mean(get(RESP) < 0), 1),
              AC1_med = round(median(get(RESP)), 3)), by = PFT5])

dat[, is_neg := get(RESP) < 0]
print(dat[, .(mean_LAI = round(mean(LAI), 3),
              mean_AI  = round(mean(AI), 2),
              mean_lat = round(mean(y), 1)), by = is_neg])

# ------------------------------------------------------------------------------
# Diagnostic: mixed-forest category
# ------------------------------------------------------------------------------
raw <- readRDS(check_input_file(BASELINE_DATA_FILE, "baseline aligned analysis data"))
cat("PFT data type:", class(raw$PFT), "\n")
cat("Proportion of missing PFT values:", round(100 * mean(is.na(raw$PFT)), 2), "%\n")
print(table(raw$PFT, useNA = "ifany"))

print(dat[, .(ED_med = round(median(ed), 3),
              AC1_med = round(median(get(RESP)), 3), N = .N), by = PFT5])

# ------------------------------------------------------------------------------
# Diagnostic: age and time trend
# ------------------------------------------------------------------------------

# ------------------------------------------------------------------------------
# Additional trend-free prewhitening diagnostic (after figure export)
# ------------------------------------------------------------------------------
library(modifiedmk)
print(tfpwmk(df_yr$AC1))
