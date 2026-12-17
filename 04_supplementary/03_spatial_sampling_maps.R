# ==============================================================================
# Spatial sampling maps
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
# Load spatial and plotting packages
# ------------------------------------------------------------------------------
library(data.table)
library(ggplot2)
library(sf)
library(patchwork)
library(dplyr)
library(cowplot)

# ------------------------------------------------------------------------------
# Configure paths, projection and map extents
# ------------------------------------------------------------------------------
WORK_DIR <- file.path(RESULT_DIR, "sampling")
CSV_DIR  <- WORK_DIR
FIG_DIR  <- file.path(FIGURE_DIR, "sampling")
if (!dir.exists(FIG_DIR)) dir.create(FIG_DIR, recursive = TRUE)

TXT <- "serif"

china_albers <- paste("+proj=aea +lat_1=25 +lat_2=47 +lat_0=30 +lon_0=105",
                      "+x_0=0 +y_0=0 +ellps=WGS84 +datum=WGS84 +units=m +no_defs")

china_border <- st_read("https://geo.datav.aliyun.com/areas_v3/bound/100000.json",
                        quiet = TRUE) %>% st_transform(china_albers)

bbox_main_albers <- st_bbox(st_transform(st_as_sfc(st_bbox(
  c(xmin = 80, xmax = 132, ymin = 13, ymax = 53), crs = st_crs(4326))), china_albers))
bbox_scs_albers  <- st_bbox(st_transform(st_as_sfc(st_bbox(
  c(xmin = 106, xmax = 120, ymin = 2, ymax = 24), crs = st_crs(4326))), china_albers))

# ------------------------------------------------------------------------------
# Read sampling tables and create spatial points
# ------------------------------------------------------------------------------
sample_dir <- file.path(CSV_DIR, "sampled_data")
sample_files <- list.files(
  sample_dir,
  pattern = "\\.csv$",
  full.names = TRUE
)

if (!length(sample_files)) {
  stop("No group-specific sample CSV files were found.", call. = FALSE)
}

df_points <- rbindlist(
  lapply(sample_files, fread),
  use.names = TRUE,
  fill = TRUE
)

if (!"sample_tag" %in% names(df_points) && "Group_Tag" %in% names(df_points)) {
  setnames(df_points, "Group_Tag", "sample_tag")
}

sf_points <- st_as_sf(df_points, coords = c("x", "y"), crs = 4326) %>%
  st_transform(china_albers)

# ------------------------------------------------------------------------------
# Define map with geographic inset
# ------------------------------------------------------------------------------
plot_china_map <- function(data_sub, title, pt_color = "#2C6E9B", pt_size = 0.5, pt_alpha = 0.6) {

  p_main <- ggplot() +
    geom_sf(data = china_border, fill = "gray95", colour = "black", linewidth = 0.4) +
    geom_sf(data = data_sub, color = pt_color, size = pt_size, alpha = pt_alpha, shape = 16) +
    coord_sf(expand = FALSE, crs = china_albers,
             xlim = c(bbox_main_albers["xmin"], bbox_main_albers["xmax"]),
             ylim = c(bbox_main_albers["ymin"], bbox_main_albers["ymax"])) +
    scale_x_continuous(breaks = seq(80, 140, 20), labels = \(x) paste0(x, "\u00B0E")) +
    scale_y_continuous(breaks = seq(20, 50, 10), labels = \(x) paste0(x, "\u00B0N")) +
    labs(title = title, x = NULL, y = NULL) +
    theme_minimal() +
    theme(
      text = element_text(family = TXT),
      plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
      panel.grid.major = element_line(color = "gray90", linetype = "dashed", linewidth = 0.3),
      panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.6),
      axis.text = element_text(family = TXT, colour = "black", size = 12),
      plot.margin = margin(3, 3, 3, 3)
    )

  p_scs <- ggplot() +
    geom_sf(data = china_border, fill = "gray95", colour = "black", linewidth = 0.4) +
    geom_sf(data = data_sub, color = pt_color, size = pt_size, alpha = pt_alpha, shape = 16) +
    coord_sf(expand = FALSE, crs = china_albers,
             xlim = c(bbox_scs_albers["xmin"], bbox_scs_albers["xmax"]),
             ylim = c(bbox_scs_albers["ymin"], bbox_scs_albers["ymax"])) +
    theme_void() +
    theme(
      panel.background = element_rect(
        fill = "white",
        colour = NA
      ),
      panel.border = element_rect(
        fill = NA,
        colour = "black",
        linewidth = 0.6
      ),
      plot.margin = margin(0, 0, 0, 0)
    )

  P <- ggdraw(p_main) +
    draw_plot(p_scs, x = 0.812, y = 0.20, width = 0.158, height = 0.24)

  return(wrap_elements(P))
}

# ------------------------------------------------------------------------------
# Plot overall and forest-type sampling maps
# ------------------------------------------------------------------------------
cat("Generating the 2 x 3 forest-type sampling map...\n")
p_global_1 <- plot_china_map(sf_points %>% filter(sample_tag == "global"), "Overall dataset", pt_color = "#414141")
p_dbf      <- plot_china_map(sf_points %>% filter(sample_tag == "PFT_DBF"), "DBF (Deciduous Broadleaf Forest)", pt_color = "#1B9E77")
p_dnf      <- plot_china_map(sf_points %>% filter(sample_tag == "PFT_DNF"), "DNF (Deciduous Needleleaf Forest)", pt_color = "#D95F02")
p_ebf      <- plot_china_map(sf_points %>% filter(sample_tag == "PFT_EBF"), "EBF (Evergreen Broadleaf Forest)", pt_color = "#7570B3")
p_enf      <- plot_china_map(sf_points %>% filter(sample_tag == "PFT_ENF"), "ENF (Evergreen Needleleaf Forest)", pt_color = "#E7298A")
p_mixed    <- plot_china_map(sf_points %>% filter(sample_tag == "PFT_Mixed"), "Mixed Forest", pt_color = "#66A61E")

map_pft <- (p_global_1 + p_dbf + p_dnf) / (p_ebf + p_enf + p_mixed) +
  plot_annotation(
    title = "Spatial Distribution of Sampling Points across PFTs",
    theme = theme(plot.title = element_text(family = TXT, size = 18, face = "bold", hjust = 0.5))
  )

ggsave(filename = file.path(FIG_DIR, "Map_Sampling_China_PFT_2x3.png"),
       plot = map_pft, width = 18, height = 14, dpi = 400, bg = "white")
cat("✓ Figure 1 (2 x 3 forest types) saved to:", paste0(FIG_DIR, "Map_Sampling_China_PFT_2x3.png\n"))

# ------------------------------------------------------------------------------
# Plot overall and stand-age sampling maps
# ------------------------------------------------------------------------------
cat("Generating the 2 x 2 stand-age sampling map...\n")
p_global_2 <- plot_china_map(sf_points %>% filter(sample_tag == "global"), "Overall dataset", pt_color = "#414141")
p_young    <- plot_china_map(sf_points %>% filter(sample_tag == "Age_Young"), "Young Age (≤ 30 yr)", pt_color = "#2C6E9B")
p_middle   <- plot_china_map(sf_points %>% filter(sample_tag == "Age_Middle"), "Middle Age (30 - 100 yr)", pt_color = "#E08A2E")
p_old      <- plot_china_map(sf_points %>% filter(sample_tag == "Age_Old"), "Old Age (> 100 yr)", pt_color = "#B63679")

map_age <- (p_global_2 + p_young) / (p_middle + p_old) +
  plot_annotation(
    title = "Spatial Distribution of Sampling Points across Forest Ages",
    theme = theme(plot.title = element_text(family = TXT, size = 18, face = "bold", hjust = 0.5))
  )

ggsave(filename = file.path(FIG_DIR, "Map_Sampling_China_Age_2x2.png"),
       plot = map_age, width = 12, height = 14, dpi = 400, bg = "white")
cat("✓ Figure 2 (2 x 2 age groups) saved to:", paste0(FIG_DIR, "Map_Sampling_China_Age_2x2.png\n"))
