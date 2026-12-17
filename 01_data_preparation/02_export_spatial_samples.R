# ==============================================================================
# Export spatially thinned samples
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
library(data.table)
library(terra)
library(sf)
library(dplyr)

# ------------------------------------------------------------------------------
# Set seed and output directories
# ------------------------------------------------------------------------------
set.seed(2026)
OUT_DIR <- file.path(RESULT_DIR, "sampling")
CSV_DIR <- file.path(OUT_DIR, "sampled_data")
if (!dir.exists(CSV_DIR)) dir.create(CSV_DIR, recursive = TRUE)

RESP <- "PML_GPP_RES"

# ------------------------------------------------------------------------------
# Define response and predictor groups
# ------------------------------------------------------------------------------
CWM_ALL <- c("SLA","LDMC","LNC","LPC","LCC","Height","WD","NDWI","LOS")
FD_ALL  <- c("FD_LES","FD_Photo","FD_Struct","FD_NDWI","FD_LOS")
AGE <- "Forest_Age"; FRAG <- "ed"
CLIM3  <- c("MAT","MAP","VPD")

ALL_PRED <- c(CWM_ALL, FD_ALL, CLIM3, AGE, FRAG)

# ------------------------------------------------------------------------------
# Read data, recode PFT and stand-age classes
# ------------------------------------------------------------------------------
cat("Reading and filtering the analysis dataset...\n")
dat <- readRDS(check_input_file(SEM_DATA_FILE, "prepared analysis data"))
dat <- as.data.table(dat)
dat <- dat[PFT %in% seq(10,90,10)]

dat[, PFT5 := factor(fcase(
  PFT %in% c(10,20,30),"DBF", PFT==40,"DNF", PFT %in% c(50,60),"EBF",
  PFT %in% c(70,80),"ENF", PFT==90,"Mixed"),
  levels=c("DBF","DNF","EBF","ENF","Mixed"))]

dat[, AI_raw := AI]
dat[, AGE_raw := Forest_Age]

dat[, Age_Group := factor(fcase(
  AGE_raw <= 30, "Young",
  AGE_raw > 30 & AGE_raw <= 100, "Middle",
  AGE_raw > 100, "Old"),
  levels=c("Young","Middle","Old"))]

# ------------------------------------------------------------------------------
# Apply the analysis filters and min-max scaling
# ------------------------------------------------------------------------------
dat <- dat[Forest_Age > 0][get(RESP) >= -0.2][AI_raw >= 0.2]
key_cols <- c(RESP, "x", "y", "PFT5")
dat <- dat[complete.cases(dat[, ..key_cols])]

norm01 <- function(x) (x-min(x,na.rm=T))/(max(x,na.rm=T)-min(x,na.rm=T))
nc <- c(ALL_PRED, RESP)
dat[, (nc) := lapply(.SD, norm01), .SDcols = nc]

# ------------------------------------------------------------------------------
# Apply the configured memory limit
# ------------------------------------------------------------------------------
set.seed(2026)
dat_sub <- dat[sample(.N, min(2e6, .N))]
rm(dat); gc()
cat("Records after filtering:", nrow(dat_sub), " rows\n")

# ------------------------------------------------------------------------------
# Define latitude-adjusted 15-km spatial thinning
# ------------------------------------------------------------------------------
THIN_KM <- 15
spatial_thin <- function(dt, dist_km=THIN_KM, n_max=4000) {
  dlat <- dist_km/111.32
  gy <- floor(dt$y/dlat)
  gx <- floor(dt$x/(dist_km/(111.32*pmax(cos(dt$y*pi/180),0.2))))
  idx <- data.table(i=seq_len(nrow(dt)), cell=paste(gx,gy,sep="_"))
  keep <- idx[, .SD[sample(.N,1)], by=cell]$i
  if (length(keep) > n_max) keep <- sample(keep, n_max)
  as.data.frame(dt[keep])
}

# ------------------------------------------------------------------------------
# Export one sample for each requested group
# ------------------------------------------------------------------------------
extract_and_save <- function(subset_dt, group_tag, min_n=300) {
  d <- spatial_thin(subset_dt)

  if (nrow(d) < min_n) {
    cat(sprintf("  \u26A0 [%s] too few spatial samples (n=%d); skipped\n", group_tag, nrow(d)))
    return(NULL)
  }

  d$Group_Tag <- group_tag

  out_file <- file.path(CSV_DIR, paste0("Sampled_Data_", group_tag, ".csv"))
  fwrite(d, out_file)

  cat(sprintf("  \u2713 [%s] sampling completed (n=%d); saved to: %s\n", group_tag, nrow(d), basename(out_file)))
  return(d)
}

cat("\n================ Exporting group-specific spatial samples ================\n")

# ------------------------------------------------------------------------------
# Overall sample
# ------------------------------------------------------------------------------
extract_and_save(dat_sub, "global")

# ------------------------------------------------------------------------------
# Forest-type samples
# ------------------------------------------------------------------------------
for (p in levels(dat_sub$PFT5)) {
  extract_and_save(dat_sub[PFT5 == p], paste0("PFT_", p), min_n = if (p == "DNF") 200 else 300)
}

# ------------------------------------------------------------------------------
# Stand-age samples
# ------------------------------------------------------------------------------
for (ag in levels(dat_sub$Age_Group)) {
  extract_and_save(dat_sub[Age_Group == ag], paste0("Age_", ag))
}

cat("\n================ Spatial sample export completed ================\n")
cat("Output directory:", CSV_DIR, "\n")
