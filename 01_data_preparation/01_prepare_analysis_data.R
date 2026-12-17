# ==============================================================================
# Raster alignment and PLS-SEM workflow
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
# Load packages
# ------------------------------------------------------------------------------
library(terra)
library(sf)
library(dplyr)
library(cSEM)

# ------------------------------------------------------------------------------
# Load annual rasters and construct input stacks
# ------------------------------------------------------------------------------
years <- 2001:2020
years_ac1 <- 2005:2020

for (stage_id in 0:13) {
  dir.create(file.path(INTERMEDIATE_DIR, sprintf("stage_%02d", stage_id)),
             recursive = TRUE, showWarnings = FALSE)
}

r_ac1_stack <- rast(file.path(INPUT_DIR, "modis_stability", "modis_LAI_resilience", paste0(years_ac1, "12.tif")))

r_PCA  <- rast(file.path(INPUT_DIR, "traits_1000m_10", "PCA", paste0(years, ".tif")))
r_PC1  <- -r_PCA[[seq(1, 60, 3)]]
r_PC2  <- r_PCA[[seq(2, 60, 3)]]
r_PC3  <- r_PCA[[seq(3, 60, 3)]]

r_FD        <- rast(file.path(INPUT_DIR, "traits_1000m_10", "new", "FD", paste0(years, "_alpha=1_traits=10.tif")))
r_FD_LES    <- rast(file.path(INPUT_DIR, "traits_1000m_10", "new", "FD_Leaf_Economics_Spectrum", paste0(years, "_alpha=1_traits=10.tif")))
r_FD_LOS    <- rast(file.path(INPUT_DIR, "traits_1000m_10", "new", "FD_LOS", paste0(years, "_alpha=1_traits=10.tif")))
r_FD_NDWI   <- rast(file.path(INPUT_DIR, "traits_1000m_10", "new", "FD_NDWI", paste0(years, "_alpha=1_traits=10.tif")))
r_FD_Photo  <- rast(file.path(INPUT_DIR, "traits_1000m_10", "new", "FD_Photo", paste0(years, "_alpha=1_traits=10.tif")))
r_FD_Struct <- rast(file.path(INPUT_DIR, "traits_1000m_10", "new", "FD_Structure", paste0(years, "_alpha=1_traits=10.tif")))

trait_files <- file.path(INPUT_DIR, "traits_1000m_10", "90layers", paste0("PCA_all_90layers_", years, ".tif"))
pos5_indices <- seq(5, 86, by = 9)
trait_names <- c("LCC", "LAI", "LOS", "NDWI", "Height", "WD", "SLA", "LPC", "LNC", "LDMC")

r_traits_pos5_list <- list()
cat("Loading the selected plant functional-trait layers...\n")
for (i in seq_along(pos5_indices)) {
  idx <- pos5_indices[i]
  r_traits_pos5_list[[trait_names[i]]] <- rast(lapply(trait_files, function(f) rast(f)[[idx]]))
}

r_time <- rast(file.path(INPUT_DIR, "CHINA_forest_plant_time", "CHINA_forest_plant_time.tif"))
r_pft_stack <- rast(file.path(INPUT_DIR, "China_Forest_Dataset_v1.0", "PFT", paste0(years, ".tif")))
r1 <- r_pft_stack[[1]]
plot(r1==90)
r2 <- rast(file.path(INPUT_DIR, "China_Forest_Dataset_v1.0", "2_PFT_Annual_1981-2023", "China-PFTs_1km_2001_v1.0.tif"))
plot(r2==90)
years_PN <- c(rep(2000, 4), rep(2005, 5), rep(2010, 5), rep(2015, 5), 2020)
r_PN_stack <- rast(file.path(INPUT_DIR, "CHINA_P&N_forest_1000m", paste0(years_PN, "pnf.tif")))

r_ac1_stack <- resample(r_ac1_stack, r_PN_stack[[20]])

# ------------------------------------------------------------------------------
# Construct five-year windows and attach annual AC1 endpoints
# ------------------------------------------------------------------------------
all_windows_list <- list()
if (!dir.exists(file.path(INTERMEDIATE_DIR, "stage_00"))) {
  dir.create(file.path(INTERMEDIATE_DIR, "stage_00"), recursive = TRUE)
}

cat("Starting five-year spatiotemporal alignment...\n")
for(t in 5:20) {
  current_year <- years[t]
  window_idx   <- (t-4):t

  ac1_layer <- r_ac1_stack[[t-4]]

  pc1_mean <- mean(r_PC1[[window_idx]], na.rm=TRUE)
  pc2_mean <- mean(r_PC2[[window_idx]], na.rm=TRUE)

  fd_mean        <- mean(r_FD[[window_idx]], na.rm=TRUE)
  fd_les_mean    <- mean(r_FD_LES[[window_idx]], na.rm=TRUE)
  fd_los_mean    <- mean(r_FD_LOS[[window_idx]], na.rm=TRUE)
  fd_ndwi_mean   <- mean(r_FD_NDWI[[window_idx]], na.rm=TRUE)
  fd_photo_mean  <- mean(r_FD_Photo[[window_idx]], na.rm=TRUE)
  fd_struct_mean <- mean(r_FD_Struct[[window_idx]], na.rm=TRUE)

  traits_mean_layers <- list()
  for (t_name in trait_names) {
    traits_mean_layers[[t_name]] <- mean(r_traits_pos5_list[[t_name]][[window_idx]], na.rm=TRUE)
  }
  r_traits_mean <- rast(traits_mean_layers)

  pn_window <- r_PN_stack[[window_idx]]
  pn_change_count <- app(pn_window, fun = function(x) {
    val <- x[!is.na(x)]
    return(length(unique(val)))
  })

  pn_mean <- mask(r_PN_stack[[t]], pn_change_count == 1)

  age_layer <- current_year - r_time
  age_layer[age_layer < 0] <- NA

  pft_window <- r_pft_stack[[window_idx]]
  pft_change_count <- app(pft_window, fun = function(x) {
    val <- x[!is.na(x)]
    return(length(unique(val)))
  })

  stable_pft_layer <- mask(r_pft_stack[[t]], pft_change_count == 1)
  stable_pft_layer[is.na(stable_pft_layer)] <- 90

  r_window <- c(ac1_layer, age_layer, pn_mean, pc1_mean, pc2_mean,
                fd_mean, fd_les_mean, fd_los_mean, fd_ndwi_mean, fd_photo_mean, fd_struct_mean,
                r_traits_mean,
                stable_pft_layer)

  names(r_window) <- c("AC1", "Age", "PN", "PC1", "PC2",
                       "FD", "FD_LES", "FD_LOS", "FD_NDWI", "FD_Photo", "FD_Struct",
                       trait_names,
                       "PFT")

  writeRaster(r_window, file.path(INTERMEDIATE_DIR, "stage_00", paste0(current_year, ".tif")), overwrite = TRUE)

  df_window <- as.data.frame(r_window, na.rm = FALSE)

  df_window <- df_window[!is.na(df_window$PC1) & !is.na(df_window$PC2), ]

  df_window$Year <- current_year

  all_windows_list[[as.character(current_year)]] <- df_window
  cat("  Completed alignment for year:", current_year, "\n")
  gc()
}

all_windows_list <- list()

# ------------------------------------------------------------------------------
# Update forest-type layers and intermediate datasets
# ------------------------------------------------------------------------------
cat("Starting five-year spatiotemporal alignment...\n")
for(t in 5:20) {
  current_year <- years[t]
  window_idx   <- (t-4):t

  pft_window <- r_pft_stack[[window_idx]]
  pft_change_count <- app(pft_window, fun = function(x) {
    val <- x[!is.na(x)]
    return(length(unique(val)))
  })

  stable_pft_layer <- mask(r_pft_stack[[t]], pft_change_count == 1)
  stable_pft_layer[is.na(stable_pft_layer)] <- 90

  r_window <- rast(file.path(INTERMEDIATE_DIR, "stage_00", paste0(current_year, ".tif")))[[-22]]
  r_window <- c(r_window, stable_pft_layer)
  writeRaster(r_window, file.path(INTERMEDIATE_DIR, "stage_01", paste0(current_year, ".tif")), overwrite=T)

  df_window <- as.data.frame(r_window, na.rm = FALSE)

  df_window <- df_window[!is.na(df_window$PC1) & !is.na(df_window$PC2), ]

  df_window$Year <- current_year

  all_windows_list[[as.character(current_year)]] <- df_window
  cat("  Completed alignment for year:", current_year, "\n")
  gc()
}

# ------------------------------------------------------------------------------
# Add landscape edge-density layers
# ------------------------------------------------------------------------------
r_ed_stack <- rast(file.path(INPUT_DIR, "final_balanced_20", paste0("CLCD_v01_", years, ".tif")))

all_windows_list <- list()

cat("Starting five-year spatiotemporal alignment...\n")
for(t in 5:20) {
  current_year <- years[t]
  window_idx   <- (t-4):t

  ed_window_mean <- mean(r_ed_stack[[window_idx]],na.rm=T)

  r_window <- rast(file.path(INTERMEDIATE_DIR, "stage_01", paste0(current_year, ".tif")))
  r_window <- c(r_window, ed_window_mean)
  names(r_window)[22:23] <- c("PFT","ed")
  writeRaster(r_window, file.path(INTERMEDIATE_DIR, "stage_02", paste0(current_year, ".tif")), overwrite=T)

  df_window <- as.data.frame(r_window, na.rm = FALSE)

  df_window <- df_window[!is.na(df_window$PC1) & !is.na(df_window$PC2), ]

  df_window$Year <- current_year

  all_windows_list[[as.character(current_year)]] <- df_window
  cat("  Completed alignment for year:", current_year, "\n")
  gc()
}

final_df <- do.call(rbind, all_windows_list)

# ------------------------------------------------------------------------------
# Attach alternative resilience variables
# ------------------------------------------------------------------------------
r_LAI_stack <- rast(file.path(INPUT_DIR, "Resilience_global", "LAI", paste0(years_ac1, "12.tif")))
r_GPP_LAI_stack <- rast(file.path(INPUT_DIR, "Resilience_global", "GPP_LAI", paste0(years_ac1, "12.tif")))
r_GPP_stack <- rast(file.path(INPUT_DIR, "Resilience_global", "GPP", paste0(years_ac1, "12.tif")))
r_SMrz_stack <- rast(file.path(INPUT_DIR, "Resilience_global", "SMrz", paste0(years_ac1, "12.tif")))
r_GPP_LAI_stack[r_GPP_LAI_stack < -0.3] <- NA
r_GPP_stack[r_GPP_stack < -0.3] <- NA
r_LAI_stack[r_LAI_stack < -0.3] <- NA
r_SMrz_stack[r_SMrz_stack < -0.3] <- NA
r_Comp_stack <- sqrt(r_GPP_LAI_stack^2 + r_LAI_stack^2 + r_SMrz_stack^2)

all_windows_list <- list()

cat("Starting five-year spatiotemporal alignment...\n")
for(t in 5:20) {
  current_year <- years[t]
  window_idx   <- (t-4):t

  r_window <- rast(file.path(INTERMEDIATE_DIR, "stage_02", paste0(current_year, ".tif")))
  r_window[["AC1"]][r_window[["AC1"]] < 0] <- NA
  r_window <- c(r_window, r_LAI_stack[[t-4]], r_GPP_LAI_stack[[t-4]], r_GPP_stack[[t-4]], r_SMrz_stack[[t-4]], r_Comp_stack[[t-4]])
  names(r_window)[24:28] <- c("LAI_RES","GPP_LAI_RES", "GPP_RES", "SMrz_RES", "Comp_RES")
  writeRaster(r_window, file.path(INTERMEDIATE_DIR, "stage_03", paste0(current_year, ".tif")), overwrite=T)

  df_window <- as.data.frame(r_window, na.rm = FALSE, xy=T)

  df_window <- df_window[!is.na(df_window$PC1) & !is.na(df_window$PC2), ]

  df_window$Year <- current_year

  all_windows_list[[as.character(current_year)]] <- df_window
  cat("  Completed alignment for year:", current_year, "\n")
  gc()
}

final_df <- do.call(rbind, all_windows_list)

all_windows_list <- list()

cat("Starting five-year spatiotemporal alignment...\n")
for(t in 5:20) {
  current_year <- years[t]
  window_idx   <- (t-4):t

  fd_mean        <- mean(r_FD[[window_idx]], na.rm=TRUE)
  fd_les_mean    <- mean(r_FD_LES[[window_idx]], na.rm=TRUE)
  fd_los_mean    <- mean(r_FD_LOS[[window_idx]], na.rm=TRUE)
  fd_ndwi_mean   <- mean(r_FD_NDWI[[window_idx]], na.rm=TRUE)
  fd_photo_mean  <- mean(r_FD_Photo[[window_idx]], na.rm=TRUE)
  fd_struct_mean <- mean(r_FD_Struct[[window_idx]], na.rm=TRUE)

  r_window <- rast(file.path(INTERMEDIATE_DIR, "stage_03", paste0(current_year, ".tif")))
  r_window[[28]] <- r_window[[28]]/sqrt(3)
  nammm <- names(r_window)[6:11]
  r_window[[6:11]] <- c(fd_mean,fd_les_mean,fd_los_mean,fd_ndwi_mean,fd_photo_mean,fd_struct_mean)
  names(r_window)[6:11] <- nammm
  writeRaster(r_window, file.path(INTERMEDIATE_DIR, "stage_04", paste0(current_year, ".tif")), overwrite=T)

  df_window <- as.data.frame(r_window, na.rm = FALSE, xy=T)

  df_window <- df_window[!is.na(df_window$PC1) & !is.na(df_window$PC2), ]

  df_window$Year <- current_year

  all_windows_list[[as.character(current_year)]] <- df_window
  cat("  Completed alignment for year:", current_year, "\n")
  gc()
}

final_df <- do.call(rbind, all_windows_list)

# ------------------------------------------------------------------------------
# Attach CAFA forest age
# ------------------------------------------------------------------------------
r_age <- rast(file.path(INPUT_DIR, "CAFA_Forest_Age", "CAFA_2020_final.tif"))
all_windows_list <- list()

cat("Starting five-year spatiotemporal alignment...\n")
for(t in 5:20) {
  current_year <- years[t]
  window_idx   <- (t-4):t

  rast_fa <- r_age - t + 18
  names(rast_fa) <- "Forest_Age"

  r_window <- rast(file.path(INTERMEDIATE_DIR, "stage_04", paste0(current_year, ".tif")))

  r_window <- c(r_window, rast_fa)
  writeRaster(r_window, file.path(INTERMEDIATE_DIR, "stage_05", paste0(current_year, ".tif")), overwrite=T)

  df_window <- as.data.frame(r_window, na.rm = FALSE, xy=T)

  df_window <- df_window[!is.na(df_window$PC1) & !is.na(df_window$PC2), ]

  df_window$Year <- current_year

  all_windows_list[[as.character(current_year)]] <- df_window
  cat("  Completed alignment for year:", current_year, "\n")
  gc()
}
gc()
final_df <- do.call(rbind, all_windows_list)
gc()

# ------------------------------------------------------------------------------
# Aggregate monthly climate inputs to annual layers
# ------------------------------------------------------------------------------
library(terra)
library(stringr)

out_dir  <- file.path(INTERMEDIATE_DIR, "climate")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

dir_prec <- file.path(INPUT_DIR, "climate", "precipitation")
dir_t2m  <- file.path(INPUT_DIR, "climate", "temperature")
dir_vpd  <- file.path(INPUT_DIR, "climate", "vpd")

cat("============== Annual climate aggregation ==============\n")

# ------------------------------------------------------------------------------
# Climate aggregation function
# ------------------------------------------------------------------------------
aggregate_to_annual <- function(var_name, var_dir, start_year, end_year, agg_fun = "mean") {
  cat(sprintf("\n>>> Processing variable: [%s] (%d - %d) | aggregation method: %s\n", var_name, start_year, end_year, agg_fun))

  file_pattern <- "\\.(tif|TIF|nc|NC)$"
  all_files <- list.files(var_dir, pattern = file_pattern, full.names = TRUE)

  if (length(all_files) == 0) {
    cat(sprintf("⚠️ No .tif or .nc files were found in %s. Check the input directory.\n", var_dir))
    return(NULL)
  }

  years_to_process <- start_year:end_year
  year_pattern <- paste(years_to_process, collapse = "|")

  target_files <- all_files[grepl(year_pattern, basename(all_files))]

  target_files <- sort(target_files)

  if (length(target_files) == 0) {
    cat(sprintf("⚠️ Files were found, but none matched the requested years (%d-%d).\n", start_year, end_year))
    return(NULL)
  }

  cat(sprintf("    Loaded %d matching data files; loading raster layers...\n", length(target_files)))

  r_stack <- rast(target_files)

  total_years <- end_year - start_year + 1
  if (nlyr(r_stack) != total_years * 12) {
    stop(sprintf("Layer count (%d) does not match the expected number of monthly layers (%d years x 12 = %d). Check input completeness.",
                 nlyr(r_stack), total_years, total_years * 12))
  }

  year_indices <- rep(start_year:end_year, each = 12)

  cat("    Calculating annual pixel-level values...\n")
  annual_stack <- tapp(r_stack, index = year_indices, fun = agg_fun, na.rm = TRUE)
  names(annual_stack) <- paste0(var_name, "_Annual_", start_year:end_year)

  writeRaster(annual_stack, file.path(out_dir, paste0(var_name, "_Annual_TimeSeries.tif")), overwrite = TRUE)

  cat("    calculating multi-year climatology...\n")
  climatology <- app(annual_stack, fun = "mean", na.rm = TRUE)

  clim_name <- case_when(
    var_name == "t2m"  ~ "MAT",
    var_name == "prec" ~ "MAP",
    TRUE               ~ paste0("Mean_", var_name)
  )

  writeRaster(climatology, file.path(out_dir, paste0(clim_name, "_", start_year, "_", end_year, ".tif")), overwrite = TRUE)
  cat(sprintf("✅ [%s] completed; annual time series and climatology were generated (%s)。\n", var_name, clim_name))

  return(climatology)
}

# ------------------------------------------------------------------------------
# Aggregate temperature, precipitation and VPD
# ------------------------------------------------------------------------------

mat_raster <- aggregate_to_annual(var_name = "t2m", var_dir = dir_t2m, start_year = 2001, end_year = 2020, agg_fun = "mean")

map_raster <- aggregate_to_annual(var_name = "prec", var_dir = dir_prec, start_year = 2001, end_year = 2020, agg_fun = "sum")

vpd_raster <- aggregate_to_annual(var_name = "vpd", var_dir = dir_vpd, start_year = 2003, end_year = 2020, agg_fun = "mean")

cat("\n🎉 Climate aggregation completed. Annual MAT, MAP, and VPD layers are ready for downstream analysis.\n")

all_windows_list <- list()

# ------------------------------------------------------------------------------
# Match climate data to five-year windows
# ------------------------------------------------------------------------------
clim_dir <- file.path(INTERMEDIATE_DIR, "climate")
r_t2m_ts  <- rast(file.path(clim_dir, "t2m_Annual_TimeSeries.tif"))
r_prec_ts <- rast(file.path(clim_dir, "prec_Annual_TimeSeries.tif"))
r_vpd_ts  <- rast(file.path(clim_dir, "vpd_Annual_TimeSeries.tif"))
r_vpd_ts <- project(r_vpd_ts, r_t2m_ts, method = "bilinear")

cat("Starting five-year spatiotemporal alignment...\n")
for(t in 5:20) {
  current_year <- years[t]
  window_idx   <- (t-4):t
  start_year   <- years[t-4]
  r_window <- rast(file.path(INTERMEDIATE_DIR, "stage_05", paste0(current_year, ".tif")))

  t2m_layers  <- paste0("t2m_Annual_", start_year:current_year)
  prec_layers <- paste0("prec_Annual_", start_year:current_year)

  t2m_5yr  <- mean(subset(r_t2m_ts, t2m_layers), na.rm = TRUE)
  prec_5yr <- mean(subset(r_prec_ts, prec_layers), na.rm = TRUE)

  vpd_start <- max(2003, start_year)
  vpd_layers <- paste0("vpd_Annual_", vpd_start:current_year)
  vpd_5yr <- mean(subset(r_vpd_ts, vpd_layers), na.rm = TRUE)

  names(t2m_5yr)  <- "MAT"
  names(prec_5yr) <- "MAP"
  names(vpd_5yr)  <- "VPD"

  r_clim_5yr <- c(t2m_5yr, prec_5yr, vpd_5yr)
  r_clim_5yr <- crop(r_clim_5yr, r_window)
  ext(r_clim_5yr) <- ext(r_window)
  r_window <- c(r_window,r_clim_5yr)
  writeRaster(r_window, file.path(INTERMEDIATE_DIR, "stage_06", paste0(current_year, ".tif")), overwrite=T)

  df_window <- as.data.frame(r_window, na.rm = FALSE, xy=T)

  df_window <- df_window[!is.na(df_window$PC1) & !is.na(df_window$PC2), ]

  df_window$Year <- current_year

  all_windows_list[[as.character(current_year)]] <- df_window
  cat("  Completed alignment for year:", current_year, "\n")
  gc()
}
gc()
final_df <- do.call(rbind, all_windows_list)
gc()

# ------------------------------------------------------------------------------
# Attach December PML GPP AC1 and aridity index
# ------------------------------------------------------------------------------
r_GPP_ac1 <- rast(file.path(INPUT_DIR, "PML_v22_GPP", "GPP_1000m_Monthly_Resilience", paste0(years_ac1, "12.tif")))
r_GPP_LAI_ac1 <- rast(file.path(INPUT_DIR, "PML_v22_GPP", "GPP_LAI_Monthly_Resilience", paste0(years_ac1, "12.tif")))
plot(r_GPP_ac1)
r_AI <- rast(file.path(INPUT_DIR, "AI", "ai_v31_yr.tif"))/10000
plot(r_AI)
r_AI <- crop(r_AI, r_GPP_ac1)
names(r_AI) <- "AI"
all_windows_list <- list()
cat("Starting five-year spatiotemporal alignment...\n")
for(t in 5:20) {
  current_year <- years[t]
  year_ac1 <- years_ac1[t-4]
  r_window <- rast(file.path(INTERMEDIATE_DIR, "stage_06", paste0(current_year, ".tif")))

  PML_GPP_RES <- r_GPP_ac1[[t-4]]
  PML_GPP_LAI_RES <- r_GPP_LAI_ac1[[t-4]]

  names(PML_GPP_RES)  <- "PML_GPP_RES"
  names(PML_GPP_LAI_RES) <- "PML_GPP_LAI_RES"

  r_window <- c(r_window,PML_GPP_RES,PML_GPP_LAI_RES,r_AI)
  writeRaster(r_window, file.path(INTERMEDIATE_DIR, "stage_07", paste0(current_year, ".tif")), overwrite=T)

  df_window <- as.data.frame(r_window, na.rm = FALSE, xy=T)

  df_window <- df_window[!is.na(df_window$PC1) & !is.na(df_window$PC2), ]

  df_window$Year <- current_year

  all_windows_list[[as.character(current_year)]] <- df_window
  cat("  Completed alignment for year:", current_year, "\n")
  gc()
}
gc()
final_df <- do.call(rbind, all_windows_list)
gc()

# ------------------------------------------------------------------------------
# Replace structural heterogeneity layer
# ------------------------------------------------------------------------------
r <- rast(file.path(INPUT_DIR, "traits_1000m_10", "new", "FD_Structure", paste0(2001:2020, "_alpha=1_traits=10.tif")))

all_windows_list <- list()
cat("Starting five-year spatiotemporal alignment...\n")
for(t in 5:20) {
  current_year <- years[t]
  year_ac1 <- years_ac1[t-4]
  window_idx <- (t-4):t
  r_window <- rast(file.path(INTERMEDIATE_DIR, "stage_07", paste0(current_year, ".tif")))
  r_1 <- mean(r[[window_idx]],na.rm=T)
  names(r_1) <- "FD_Struct"
  r_window <- r_window[[-which(names(r_window) == "FD_Struct")]]

  r_window <- c(r_window,r_1)
  writeRaster(r_window, file.path(INTERMEDIATE_DIR, "stage_08", paste0(current_year, ".tif")), overwrite=T)

  df_window <- as.data.frame(r_window, na.rm = FALSE, xy=T)

  df_window <- df_window[!is.na(df_window$PC1) & !is.na(df_window$PC2), ]

  df_window$Year <- current_year

  all_windows_list[[as.character(current_year)]] <- df_window
  cat("  Completed alignment for year:", current_year, "\n")
  gc()
}
gc()
final_df <- do.call(rbind, all_windows_list)
gc()

# ------------------------------------------------------------------------------
# Attach the primary and alternative STL-window AC1 products
# ------------------------------------------------------------------------------
r_GPP_ac1 <- rast(file.path(INPUT_DIR, "PML_v22_GPP", "GPP_1000m_Monthly_Resilience", paste0(years_ac1, "12.tif")))
r_GPP_ac1_61 <- rast(file.path(INPUT_DIR, "PML_v22_GPP", "GPP_1000m_Monthly_Resilience_twindow61", paste0(years_ac1, "12.tif")))

all_windows_list <- list()
cat("Starting five-year spatiotemporal alignment...\n")
for(t in 5:20) {
  current_year <- years[t]
  year_ac1 <- years_ac1[t-4]
  r_window <- rast(file.path(INTERMEDIATE_DIR, "stage_08", paste0(current_year, ".tif")))
  r_window <- r_window[[-which(names(r_window) == "PML_GPP_RES")]]
  PML_GPP_RES <- r_GPP_ac1[[t-4]]
  PML_GPP_RES_61 <- r_GPP_ac1_61[[t-4]]

  names(PML_GPP_RES)  <- "PML_GPP_RES"
  names(PML_GPP_RES_61) <- "PML_GPP_RES_61"

  r_window <- c(r_window,PML_GPP_RES,PML_GPP_RES_61)
  writeRaster(r_window, file.path(INTERMEDIATE_DIR, "stage_09", paste0(current_year, ".tif")), overwrite=T)

  df_window <- as.data.frame(r_window, na.rm = FALSE, xy=T)

  df_window <- df_window[!is.na(df_window$PC1) & !is.na(df_window$PC2), ]

  df_window$Year <- current_year

  all_windows_list[[as.character(current_year)]] <- df_window
  cat("  Completed alignment for year:", current_year, "\n")
  gc()
}
gc()

# ------------------------------------------------------------------------------
# Resample December GOSIF AC1 to the PML grid and append
# ------------------------------------------------------------------------------
r_GOSIF_GPP_ac1 <- rast(file.path(INPUT_DIR, "PML_v22_GPP", "GOSIF_GPP_CHINA_Resilience", paste0(years_ac1, "12.tif")))
r_GOSIF_GPP_ac1 <- resample(r_GOSIF_GPP_ac1, r_GPP_ac1)
all_windows_list <- list()
cat("Starting five-year spatiotemporal alignment...\n")
for(t in 5:20) {
  current_year <- years[t]
  year_ac1 <- years_ac1[t-4]
  r_window <- rast(file.path(INTERMEDIATE_DIR, "stage_09", paste0(current_year, ".tif")))

  GOSIF_GPP_RES <- r_GOSIF_GPP_ac1[[t-4]]

  names(GOSIF_GPP_RES)  <- "GOSIF_GPP_RES"

  r_window <- c(r_window,GOSIF_GPP_RES)
  writeRaster(r_window, file.path(INTERMEDIATE_DIR, "stage_10", paste0(current_year, ".tif")), overwrite=T)

  df_window <- as.data.frame(r_window, na.rm = FALSE, xy=T)

  df_window <- df_window[!is.na(df_window$PC1) & !is.na(df_window$PC2), ]

  df_window$Year <- current_year

  all_windows_list[[as.character(current_year)]] <- df_window
  cat("  Completed alignment for year:", current_year, "\n")
  gc()
}
gc()

all_windows_list <- list()
cat("Starting five-year spatiotemporal alignment...\n")
for(t in 5:20) {
  current_year <- years[t]
  window_idx   <- (t-4):t
  r_window <- rast(file.path(INTERMEDIATE_DIR, "stage_10", paste0(current_year, ".tif")))

  df_window <- as.data.frame(r_window, na.rm = FALSE, xy=T)

  df_window <- df_window[!is.na(df_window$PC1) & !is.na(df_window$PC2), ]

  df_window$Year <- current_year

  all_windows_list[[as.character(current_year)]] <- df_window
  cat("  Completed alignment for year:", current_year, "\n")
  gc()
}
gc()
final_df <- do.call(rbind, all_windows_list)

# ------------------------------------------------------------------------------
# Resample December CSIF AC1 to the PML grid and append
# ------------------------------------------------------------------------------
r_CSIF_GPP_ac1 <- rast(file.path(INPUT_DIR, "CSIF_Resilience", paste0(years_ac1, "12.tif")))
r_CSIF_GPP_ac1 <- resample(r_CSIF_GPP_ac1, r_GPP_ac1)
all_windows_list <- list()
cat("Starting five-year spatiotemporal alignment...\n")
for(t in 5:20) {
  current_year <- years[t]
  year_ac1 <- years_ac1[t-4]
  window_idx   <- (t-4):t
  r_window <- rast(file.path(INTERMEDIATE_DIR, "stage_10", paste0(current_year, ".tif")))

  CSIF_GPP_RES <- r_CSIF_GPP_ac1[[t-4]]

  names(CSIF_GPP_RES)  <- "CSIF_RES"

  r_window <- c(r_window,CSIF_GPP_RES)
  writeRaster(r_window, file.path(INTERMEDIATE_DIR, "stage_12", paste0(current_year, ".tif")), overwrite=T)

  df_window <- as.data.frame(r_window, na.rm = FALSE, xy=T)

  df_window <- df_window[!is.na(df_window$PC1) & !is.na(df_window$PC2), ]

  df_window$Year <- current_year

  all_windows_list[[as.character(current_year)]] <- df_window
  cat("  Completed alignment for year:", current_year, "\n")
  gc()
}
gc()
final_df <- do.call(rbind, all_windows_list)

all_windows_list <- list()
cat("Starting five-year spatiotemporal alignment...\n")
for(t in 5:20) {
  current_year <- years[t]
  year_ac1 <- years_ac1[t-4]
  window_idx   <- (t-4):t

# ------------------------------------------------------------------------------
# Update PFT layers and retain records with non-missing PFT
# ------------------------------------------------------------------------------
  r_window <- rast(file.path(INTERMEDIATE_DIR, "stage_12", paste0(current_year, ".tif")))

  r_window <- r_window[[-which(names(r_window) == "PFT")]]
  pft_window <- r_pft_stack[[window_idx]]
  pft_change_count <- app(pft_window, fun = function(x) {
    val <- x[!is.na(x)]
    return(length(unique(val)))
  })

  stable_pft_layer <- mask(r_pft_stack[[t]], pft_change_count == 1)
  names(stable_pft_layer) <- "PFT"
  r_window <- c(r_window,stable_pft_layer)
  writeRaster(r_window, file.path(INTERMEDIATE_DIR, "stage_13", paste0(current_year, ".tif")), overwrite=T)

  df_window <- as.data.frame(r_window, na.rm = FALSE, xy=T)

  df_window <- df_window[which(!is.na(df_window$PFT)), ]

  df_window$Year <- current_year

  all_windows_list[[as.character(current_year)]] <- df_window
  cat("  Completed alignment for year:", current_year, "\n")
  gc()
}
gc()
final_df <- do.call(rbind, all_windows_list)

# ------------------------------------------------------------------------------
# Recode PFT categories and save CAFA-aligned data
# ------------------------------------------------------------------------------
final_df1 <- final_df %>%
  filter(PFT %in% seq(10, 90, by = 10)) %>%
  mutate(PFT = factor(PFT,
                      levels = c(10, 20, 30, 40, 50, 60, 70, 80, 90),
                      labels = c("Boreal_DBF",
                                 "Temperate_DBF",
                                 "Tropical_DBF",
                                 "DNF",
                                 "Temperate_EBF",
                                 "Tropical_EBF",
                                 "Boreal_ENF",
                                 "Temperate_ENF",
                                 "Mixed_Forest")))

saveRDS(final_df1, file.path(DERIVED_DIR, "baseline_aligned_sem_data_CAFA.rds"))
cat("Baseline analysis dataset created. Number of records:", nrow(final_df), "\n")

# ------------------------------------------------------------------------------
# Load the baseline dataset used for downstream modelling
# ------------------------------------------------------------------------------
final_df <- readRDS(BASELINE_DATA_FILE)

# ------------------------------------------------------------------------------
# Historical seminr workflow (not the confirmed final model)
# ------------------------------------------------------------------------------
library(dplyr)
library(seminr)

# ------------------------------------------------------------------------------
# Prepare and scale historical analysis data
# ------------------------------------------------------------------------------
set.seed(2026)
sem_data <- final_df
min(final_df$Forest_Age,na.rm = T)
max(final_df$Forest_Age,na.rm = T)

trait_names <- c("LCC", "LAI", "LOS", "NDWI", "Height", "WD", "SLA", "LPC", "LNC", "LDMC")
vars_to_scale <- c("Age", "PN", "PC1", "PC2", "FD", "FD_LES", "FD_LOS", "FD_NDWI", "FD_Photo", "FD_Struct",trait_names,"ed")

min_max_norm <- function(x) {
  (x - min(x, na.rm = TRUE)) / (max(x, na.rm = TRUE) - min(x, na.rm = TRUE))
}

sem_data[vars_to_scale] <- lapply(sem_data[vars_to_scale], min_max_norm)
vars_to_scale <- c("MAT","MAP","VPD")
sem_data[vars_to_scale] <- lapply(sem_data[vars_to_scale], min_max_norm)
min(sem_data$MAT,na.rm = T)
max(sem_data$MAT,na.rm = T)
sem_data <- sem_data[which(sem_data$Forest_Age > 0),]

saveRDS(sem_data, SEM_DATA_FILE)
rm(final_df);gc()
sem_data <- readRDS(SEM_DATA_FILE)

sem_data_clean <- sem_data %>%
  filter(!is.na(Forest_Age)) %>%
  filter(!is.na(ed)) %>%
  group_by(PFT) %>%
  slice_sample(n = 10000) %>%
  ungroup()

# ------------------------------------------------------------------------------
# Define measurement model
# ------------------------------------------------------------------------------
library(seminr)
colnames(sem_data_clean)

trait_vars <- c("LCC", "LAI", "LOS", "NDWI", "Height", "WD", "SLA", "LPC", "LNC", "LDMC")
fd_vars    <- c("FD_LES", "FD_LOS", "FD_NDWI", "FD_Photo", "FD_Struct")
resil_vars <- c("Resil_LAI", "Resil_GPP_LAI", "Resil_SMrz", "Resil_Comp")

cat("\n==================================================\n")
cat("Building the multi-construct PLS-SEM model...\n")

measurements_expanded <- constructs(
  composite("Forest_Age",    single_item("Forest_Age")),

  composite("Resil_LAI",     single_item("LAI_RES")),
  composite("Resil_GPP_LAI", single_item("GPP_LAI_RES")),
  composite("Resil_SMrz",    single_item("SMrz_RES")),
  composite("Resil_Comp",    single_item("Comp_RES")),

  composite("FD_LES",        single_item("FD_LES")),
  composite("FD_LOS",        single_item("FD_LOS")),
  composite("FD_NDWI",       single_item("FD_NDWI")),
  composite("FD_Photo",      single_item("FD_Photo")),
  composite("FD_Struct",     single_item("FD_Struct")),

  composite("LCC",           single_item("LCC")),
  composite("LAI",           single_item("LAI")),
  composite("LOS",           single_item("LOS")),
  composite("NDWI",          single_item("NDWI")),
  composite("Height",        single_item("Height")),
  composite("WD",            single_item("WD")),
  composite("SLA",           single_item("SLA")),
  composite("LPC",           single_item("LPC")),
  composite("LNC",           single_item("LNC")),
  composite("LDMC",          single_item("LDMC"))
)

# ------------------------------------------------------------------------------
# Specify structural paths
# ------------------------------------------------------------------------------
structure_expanded <- relationships(
  paths(from = "Forest_Age", to = c(trait_vars, fd_vars, resil_vars)),

  paths(from = c(trait_vars, fd_vars), to = resil_vars)
)

# ------------------------------------------------------------------------------
# Fit and bootstrap the historical model
# ------------------------------------------------------------------------------
cat("Fitting the model...\n")

pls_model_global <- estimate_pls(
  data = sem_data_clean,
  measurement_model = measurements_expanded,
  structural_model = structure_expanded
)

cat("✅ Initial path estimation completed.\n")
cat("Starting bootstrap inference (500 resamples; 4 cores)...\n")

boot_global <- bootstrap_model(
  seminr_model = pls_model_global,
  nboot = 500,
  cores = 4,
  seed = 2026
)

# ------------------------------------------------------------------------------
# Export global results
# ------------------------------------------------------------------------------
summary_global <- summary(boot_global)
global_paths_df <- as.data.frame(summary_global$bootstrapped_paths)

global_paths_df$PFT <- "Global_All"
global_paths_df$Path <- rownames(global_paths_df)
rownames(global_paths_df) <- NULL

colnames(global_paths_df)[1] <- "Estimate"
colnames(global_paths_df)[5] <- "CI_Lower"
colnames(global_paths_df)[6] <- "CI_Upper"

write.csv(global_paths_df, file.path(RESULT_DIR, "SEM_Global_Ultimate_23Nodes_MultiResilience.csv"), row.names = FALSE)
cat("🎉 Global SEM results were written to the configured results directory.\n")

summary_global <- summary(boot_global)
print(summary_global$bootstrapped_paths)

# ------------------------------------------------------------------------------
# Fit PFT-specific models
# ------------------------------------------------------------------------------
cat("\n==========================================\n")
cat("Fitting PFT-specific PLS-SEM models...\n")

pft_groups <- unique(as.character(sem_data$PFT))
pft_groups <- pft_groups[!is.na(pft_groups)]

all_pft_results <- list()

for (group_name in pft_groups) {
  cat("  Processing PFT:", group_name, "...\n")

  group_data <- sem_data_clean %>% filter(PFT == group_name)

  tryCatch({
    pls_group <- estimate_pls(
      data = group_data,
      measurement_model = measurements_expanded,
      structural_model = structure_expanded
    )

    boot_group <- bootstrap_model(pls_group, nboot = 200, seed = 2026)

    group_summary <- summary(boot_group)
    path_df <- as.data.frame(group_summary$bootstrapped_paths)
    path_df$PFT <- group_name
    path_df$Path <- rownames(path_df)

    all_pft_results[[group_name]] <- path_df

  }, error = function(e) {
    cat("  ⚠️ PFT", group_name, "Model fitting failed, potentially because of sample size or matrix singularity.\n")
  })
}

multigroup_paths_df <- do.call(rbind, all_pft_results)
rownames(multigroup_paths_df) <- NULL

print(head(multigroup_paths_df, 15))
