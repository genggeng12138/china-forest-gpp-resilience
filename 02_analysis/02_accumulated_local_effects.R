# ==============================================================================
# Accumulated local effects of selected predictors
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
# Load packages and configure output paths
# ------------------------------------------------------------------------------
library(data.table)
library(ranger)

OUT_DIR <- file.path(RESULT_DIR, "ale")
CSV_DIR <- file.path(OUT_DIR, "csv")
MOD_DIR <- file.path(OUT_DIR, "models")
for (d in c(OUT_DIR, CSV_DIR, MOD_DIR)) if (!dir.exists(d)) dir.create(d, recursive = TRUE)

RESP <- "PML_GPP_RES"

# ------------------------------------------------------------------------------
# Select six predictors for ALE curves
# ------------------------------------------------------------------------------
TOP_VARS <- c("LCC", "Height", "WD", "NDWI", "VPD", "MAT")

# ------------------------------------------------------------------------------
# Define predictor blocks (MAT, MAP and VPD; AI excluded)
# ------------------------------------------------------------------------------
CWM_ALL <- c("SLA","LDMC","LNC","LPC","LCC","Height","WD","NDWI","LOS")
FD_ALL  <- c("FD_LES","FD_Photo","FD_Struct","FD_NDWI","FD_LOS")
CLIM    <- c("MAT","MAP","VPD")
AGE <- "Forest_Age"; FRAG <- "ed"
ALL_PRED <- c(CWM_ALL, FD_ALL, CLIM, AGE, FRAG)

# ------------------------------------------------------------------------------
# Define 15-km spatial thinning
# ------------------------------------------------------------------------------
THIN_KM <- 15
spatial_thin <- function(dt, dist_km=THIN_KM, n_max=4000) {
  dlat <- dist_km/111.32
  gy <- floor(dt$y/dlat)
  gx <- floor(dt$x/(dist_km/(111.32*pmax(cos(dt$y*pi/180),0.2))))
  idx <- data.table(i=seq_len(nrow(dt)), cell=paste(gx,gy,sep="_"))
  keep <- idx[, .SD[sample(.N,1)], by=cell]$i
  if (length(keep)>n_max) keep <- sample(keep, n_max)
  as.data.frame(dt[keep])
}

# ------------------------------------------------------------------------------
# Compute first-order ALE using 40 quantile intervals
# ------------------------------------------------------------------------------
manual_ale <- function(rf, data, feature, n_bins = 40) {
  X <- as.data.frame(data[, ALL_PRED])
  pred_fun <- function(nd) predict(rf, nd)$predictions
  brk <- unique(quantile(X[[feature]], probs = seq(0,1,length.out=n_bins+1), na.rm=TRUE))
  if (length(brk) < 3) { cat(sprintf("  \u26A0 %s Too few unique quantile breakpoints; skipped.\n", feature)); return(NULL) }
  bins <- cut(X[[feature]], breaks = brk, include.lowest = TRUE)
  deltas <- sapply(seq_len(length(brk)-1), function(k) {
    idx <- which(as.integer(bins) == k); if (!length(idx)) return(0)
    Xlo <- X[idx,,drop=FALSE]; Xlo[[feature]] <- brk[k]
    Xhi <- X[idx,,drop=FALSE]; Xhi[[feature]] <- brk[k+1]
    mean(pred_fun(Xhi) - pred_fun(Xlo))
  })
  ale <- cumsum(c(0, deltas)); ale <- ale - mean(ale)
  data.table(feature = feature, x = brk, ale = ale)
}

# ------------------------------------------------------------------------------
# Combine ALE curves for the requested features
# ------------------------------------------------------------------------------
run_ale <- function(rf, data, tag, top_vars = TOP_VARS) {
  vars <- intersect(top_vars, ALL_PRED)
  miss <- setdiff(top_vars, ALL_PRED)
  if (length(miss)) cat(sprintf("  \u26A0 Predictors not found in the model input; ignored: %s\n", paste(miss, collapse=", ")))
  ale_all <- rbindlist(lapply(vars, function(v) manual_ale(rf, data, v)), fill = TRUE)
  ale_all$tag <- tag
  cat(sprintf("  [%s] ALE: %s\n", tag, paste(unique(ale_all$feature), collapse=", ")))
  ale_all
}
rf_file <- file.path(MOD_DIR, "RF_global.rds")

# ------------------------------------------------------------------------------
# Read, filter, normalize and thin the input data
# ------------------------------------------------------------------------------
dat <- as.data.table(readRDS(check_input_file(SEM_DATA_FILE, "prepared analysis data")))
dat$PFT[is.na(dat$PFT)] <- 90
dat <- dat[PFT %in% seq(10,90,10)]
dat[, AI_raw := AI]
dat <- dat[Forest_Age > 0][get(RESP) >= -0.2][AI_raw >= 0.2]
key <- c(RESP, ALL_PRED, "x","y")
dat <- dat[complete.cases(dat[, ..key])]
norm01 <- function(x) (x-min(x,na.rm=T))/(max(x,na.rm=T)-min(x,na.rm=T))
nc <- c(ALL_PRED, RESP); dat[, (nc) := lapply(.SD, norm01), .SDcols = nc]
set.seed(2026)
data_use <- spatial_thin(dat[sample(.N, min(2e6,.N))])

# ------------------------------------------------------------------------------
# Fit and save the standalone random forest
# ------------------------------------------------------------------------------
rf_best <- ranger(x = data_use[, ALL_PRED], y = data_use[[RESP]],
                  num.trees = 500, mtry = 5, min.node.size = 10,
                  importance = "permutation", num.threads = 4)
saveRDS(rf_best, rf_file)
cat("Random-forest model fitted and saved.\n")

# ------------------------------------------------------------------------------
# Calculate and export ALE curves
# ------------------------------------------------------------------------------
cat("\nCalculating ALE curves for the selected predictors...\n")
ale_global <- run_ale(rf_best, data_use, "global", TOP_VARS)

fwrite(ale_global, file.path(OUT_DIR, "ALL_ale.csv"))
cat(sprintf("\n\u2713 ALL_ale.csv written | %d predictors × each %d intervals\n",
            length(unique(ale_global$feature)),
            nrow(ale_global)/length(unique(ale_global$feature))))

# ------------------------------------------------------------------------------
# Summarize curve amplitudes and directions
# ------------------------------------------------------------------------------
cat("\n=== ALE range summary ===\n")
diag <- ale_global[, .(
  range = round(diff(range(ale)), 4),
  start = round(ale[1], 4),
  end   = round(ale[.N], 4),
  trend = ifelse(ale[.N] < ale[1], "decreasing (higher resilience proxy)", "increasing (lower resilience proxy)")
), by = feature]
print(diag)

cat("\nInterpretation: a negative ALE response indicates a decrease in AC1 as the predictor increases.\n")
cat("      A pronounced mid-range change in the LCC curve may indicate a nonlinear response.\n")
