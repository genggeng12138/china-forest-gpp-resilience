# ==============================================================================
# Hierarchical partitioning and gradient analyses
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
# Load packages and initialize the random seed
# ------------------------------------------------------------------------------
library(data.table)
library(gstat)
library(sp)
library(rdacca.hp)
library(ggplot2)
library(foreach)
library(doParallel)
library(segmented)

set.seed(2026)

OUT_DIR <- file.path(RESULT_DIR, "hp")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Product-specific response columns available in sem_data.rds include:
#   PML_GPP_RES   : PML-V2 primary analysis
#   GOSIF_GPP_RES : GOSIF-based analysis
#   CSIF_RES      : CSIF-based analysis
#   PML_GPP_RES_61: PML-V2 sensitivity analysis (STL t.window = 61)
# For another run, change RESP and the output filename together.
RESP <- "PML_GPP_RES"

if (exists("CL")) try(stopCluster(CL), silent = TRUE)
registerDoSEQ(); closeAllConnections(); gc()

# ------------------------------------------------------------------------------
# Define nine composition predictors, five heterogeneity indices and environmental blocks
# ------------------------------------------------------------------------------
CWM_LES    <- c("SLA", "LDMC", "LNC", "LPC")
CWM_PHOTO  <- c("LCC")
CWM_STRUCT <- c("Height", "WD")
CWM_WATER  <- c("NDWI")
CWM_PHENO  <- c("LOS")

FD_LES   <- "FD_LES";   FD_PHOTO <- "FD_Photo"; FD_STRUCT <- "FD_Struct"
FD_WATER <- "FD_NDWI";  FD_PHENO <- "FD_LOS"

CWM_ALL <- c(CWM_LES, CWM_PHOTO, CWM_STRUCT, CWM_WATER, CWM_PHENO)
FD_ALL  <- c(FD_LES, FD_PHOTO, FD_STRUCT, FD_WATER, FD_PHENO)
CLIM    <- c("MAT", "VPD")
AGE     <- "Forest_Age"
FRAG    <- "ed"
ARID    <- "AI"

DIMS <- list(
  LES    = list(cwm = CWM_LES,    fd = FD_LES),
  Photo  = list(cwm = CWM_PHOTO,  fd = FD_PHOTO),
  Struct = list(cwm = CWM_STRUCT, fd = FD_STRUCT),
  Water  = list(cwm = CWM_WATER,  fd = FD_WATER),
  Pheno  = list(cwm = CWM_PHENO,  fd = FD_PHENO))

ALL_PRED <- c(CWM_ALL, FD_ALL, CLIM, AGE, FRAG, ARID)

BLOCKS_A <- list(CWM = CWM_ALL, FD = FD_ALL, Climate = CLIM,
                 Age = AGE, Frag = FRAG, Aridity = ARID)

COL_CWM <- "#2C6E9B"
COL_FD  <- "#E08A2E"
N_REP   <- 500
N_FAIR  <- 200

# ------------------------------------------------------------------------------
# Read data and recode PFT into five classes
# ------------------------------------------------------------------------------
dat <- as.data.table(readRDS(check_input_file(SEM_DATA_FILE, "prepared analysis data")))
n0  <- nrow(dat)
dat <- dat[PFT %in% seq(10, 90, 10)]
cat("Rows removed because PFT was missing:", n0 - nrow(dat), " rows\n")

dat[, PFT5 := factor(fcase(
  PFT %in% c(10, 20, 30), "DBF",
  PFT == 40,              "DNF",
  PFT %in% c(50, 60),     "EBF",
  PFT %in% c(70, 80),     "ENF",
  PFT == 90,              "Mixed"),
  levels = c("DBF", "DNF", "EBF", "ENF", "Mixed"))]

cat("\n--- Sample sizes by PFT ---\n"); print(dat[, .N, by = PFT5])

# ------------------------------------------------------------------------------
# Retain raw aridity and age for gradient summaries
# ------------------------------------------------------------------------------
dat[, AI_raw  := AI]
dat[, AGE_raw := Forest_Age]

cat("\nAI_raw range:", round(range(dat$AI_raw, na.rm = TRUE), 3), "\n")
cat("AGE_raw range:", round(range(dat$AGE_raw, na.rm = TRUE), 1), "\n")

# ------------------------------------------------------------------------------
# Apply analysis filtering and complete-case selection
# ------------------------------------------------------------------------------
dat <- dat[Forest_Age > 0]
dat <- dat[get(RESP) >= -0.2]
dat <- dat[AI_raw >= 0.2]

key <- c(RESP, ALL_PRED, "x", "y", "PFT5", "AI_raw", "AGE_raw")
dat <- dat[complete.cases(dat[, ..key])]

stopifnot(max(abs(dat$x)) <= 180, max(abs(dat$y)) <= 90)
cat("\nRecords after filtering:", nrow(dat), "\n")

# ------------------------------------------------------------------------------
# Diagnose association between PFT and aridity
# ------------------------------------------------------------------------------
r2_pft_ai <- summary(lm(AI_raw ~ PFT5, data = dat))$adj.r.squared
CONTROL_PFT_IN_AI <- (r2_pft_ai >= 0.3)
cat("\nAdjusted R-squared for PFT5 explaining AI =", round(r2_pft_ai, 3),
    ifelse(CONTROL_PFT_IN_AI, " => potential collinearity; balance PFT in the corresponding comparison\n", " => weak association\n"))

# ------------------------------------------------------------------------------
# Limit the base sample to two million rows
# ------------------------------------------------------------------------------
set.seed(2026)
dat_sub <- dat[sample(.N, min(2e6, .N))]
rm(dat); gc()
cat("Records after subsampling:", nrow(dat_sub), " rows; memory:",
    round(object.size(dat_sub) / 1024^3, 2), "GB\n")

# ------------------------------------------------------------------------------
# Empirical variogram and spatial diagnostics
# ------------------------------------------------------------------------------
sub <- dat_sub[sample(.N, 5000)]
coordinates(sub) <- ~ x + y
slot(sub, "proj4string") <- CRS(SRS_string = "EPSG:4326")
vg <- variogram(as.formula(paste(RESP, "~1")), sub, cutoff = 300, width = 5)
plot(vg, main = "Variogram of GPP AC1")

nugget <- vg$gamma[1]; sill <- max(vg$gamma)
cat("\n===== Spatial structure diagnostics =====\n")
cat("Nugget/Sill =", round(nugget / sill, 3), "\n")

n_month <- 240
se_ac1  <- 1 / sqrt(n_month)
cat("AC1 estimation noise / total variance =", round(se_ac1^2 / sill, 3), "\n")
cat("=> Estimated noise accounts for", round(100 * (se_ac1^2/sill) / (nugget/sill)), "%\n")
cat("=> The remainder may reflect fine-scale heterogeneity and product noise.\n")
cat("   Effect sizes may be attenuated; interpret relative CWM-FD rankings cautiously.\n")

# ------------------------------------------------------------------------------
# Set spatial thinning distance to 15 km
# ------------------------------------------------------------------------------
THIN_KM <- 15
cat("\nSpatial thinning distance:", THIN_KM, "km\n")

# ------------------------------------------------------------------------------
# Define spatial thinning (one row per grid cell; no year stratification)
# ------------------------------------------------------------------------------
spatial_thin <- function(dt, dist_km = THIN_KM, n_max = 3000) {
  dlat <- dist_km / 111.32
  gy   <- floor(dt$y / dlat)
  gx   <- floor(dt$x / (dist_km / (111.32 * pmax(cos(dt$y * pi/180), 0.2))))
  idx  <- data.table(i = seq_len(nrow(dt)), cell = paste(gx, gy, sep = "_"))
  keep <- idx[, .SD[sample(.N, 1)], by = cell]$i
  if (length(keep) > n_max) keep <- sample(keep, n_max)
  dt[keep]
}

n_test <- nrow(spatial_thin(dat_sub, n_max = 5000))
cat("Sample size after spatial thinning:", n_test, " (per predictor:", round(n_test / length(ALL_PRED)), ")\n")
if (n_test < 1500) stop("Insufficient sample size. Consider reducing THIN_KM.")

# ------------------------------------------------------------------------------
# Define adjusted-R-squared hierarchical partitioning; Individual includes average shared contribution
# ------------------------------------------------------------------------------
run_hp <- function(d, y = RESP, blocks = NULL, vars = NULL) {
  Y  <- d[[y]]
  iv <- if (!is.null(blocks)) lapply(blocks, function(v) as.data.frame(d[, ..v]))
        else as.data.frame(d[, ..vars])
  hp <- rdacca.hp(dv = Y, iv = iv, method = "RDA",
                  type = "adjR2", var.part = FALSE)
  out <- as.data.table(hp$Hier.part, keep.rownames = "term")
  setnames(out, 2:5, c("Unique", "Average.share", "Individual", "I.perc"))
  out[, total_adjR2 := hp$Total.explained.variation][]
}

# ------------------------------------------------------------------------------
# Generate 500 thinned samples and initialize parallel processing
# ------------------------------------------------------------------------------
cat("\nGenerating", N_REP, "spatially thinned replicates...\n")
SAMPLES <- lapply(1:N_REP, function(i) spatial_thin(dat_sub, n_max = 3000))
cat("Records per replicate:", nrow(SAMPLES[[1]]), " rows; total memory:",
    round(object.size(SAMPLES) / 1024^2, 1), "MB\n")
saveRDS(SAMPLES, file.path(OUT_DIR, "HP_SAMPLES_500.rds"))

N_CORE <- min(40)
cat("Parallel cores:", N_CORE, "\n")

CL <- makeCluster(N_CORE)
registerDoParallel(CL)
clusterExport(CL, c("SAMPLES", "dat_sub", "spatial_thin", "run_hp",
                    "THIN_KM", "RESP", "CWM_ALL", "FD_ALL",
                    "CLIM", "AGE", "FRAG", "ARID", "DIMS", "BLOCKS_A"))
clusterEvalQ(CL, {
  library(data.table); library(rdacca.hp)
  setDTthreads(1)
})

# ------------------------------------------------------------------------------
# Define parallel replicate runner
# ------------------------------------------------------------------------------
boot_hp <- function(FUN, n_rep = N_REP) {
  foreach(i = 1:n_rep, .combine = rbind,
          .packages = c("rdacca.hp", "data.table")) %dopar% {
    FUN(i)[, rep := i][]
  }
}

# ------------------------------------------------------------------------------
# Compare predictor blocks using paired replicate summaries
# ------------------------------------------------------------------------------
hp_block <- boot_hp(function(i) run_hp(SAMPLES[[i]], blocks = BLOCKS_A))

cat("\n================ Figure 3a: block-level results ================\n")
print(hp_block[, .(Individual = round(median(Individual), 4),
                   lo = round(quantile(Individual, .025), 4),
                   hi = round(quantile(Individual, .975), 4),
                   Unique = round(median(Unique), 4)), by = term])

d_cf <- dcast(hp_block[term %in% c("CWM", "FD")], rep ~ term,
              value.var = "Individual")
d_cf[, delta := CWM - FD]

cat("\n★★★ Primary comparison ★★★\n")
cat("CWM =", round(median(d_cf$CWM), 4),
    "  FD =", round(median(d_cf$FD), 4), "\n")
cat("ΔadjR2 =", round(median(d_cf$delta), 4),
    " 95%CI [", round(quantile(d_cf$delta, .025), 4), ",",
                round(quantile(d_cf$delta, .975), 4), "]\n")
cat("Proportion of replicates with CWM > FD =", round(mean(d_cf$delta > 0) * 100, 1), "%\n")
cat("  · If the confidence interval excludes zero, report the supported dominant effect.\n")
cat("  · If the confidence interval includes zero, interpret the result in the context of trait dimensions and stand development.\n")

plot_3a <- hp_block[, .(med = median(Individual),
                        lo = quantile(Individual, .025),
                        hi = quantile(Individual, .975)), by = term]
plot_3a[, grp := fifelse(term == "CWM", "Selection",
                 fifelse(term == "FD", "Complementarity", "Environment"))]

# ------------------------------------------------------------------------------
# Rank the 14 trait-related predictors without environmental controls
# ------------------------------------------------------------------------------
hp_var <- boot_hp(function(i) run_hp(SAMPLES[[i]], vars = c(CWM_ALL, FD_ALL)))

sum_var <- hp_var[, .(med = median(Individual),
                      lo  = quantile(Individual, .025),
                      hi  = quantile(Individual, .975)), by = term]
sum_var[, type := ifelse(term %in% CWM_ALL,
                         "CWM (Selection)", "RaoQ (Complementarity)")]

cat("\n================ Figure 2a: predictor ranking ================\n")
print(sum_var[order(-med)])

# ------------------------------------------------------------------------------
# Compare composition and heterogeneity within matched functional dimensions
# ------------------------------------------------------------------------------
hp_dim <- boot_hp(function(i) {
  d <- SAMPLES[[i]]
  rbindlist(lapply(names(DIMS), function(dm) {
    run_hp(d, blocks = list(CWM = DIMS[[dm]]$cwm,
                            FD  = DIMS[[dm]]$fd,
                            Env = c(CLIM, AGE, ARID)))[, dimension := dm][]
  }))
})

dim_diff <- dcast(hp_dim[term %in% c("CWM", "FD")],
                  rep + dimension ~ term, value.var = "Individual")
dim_diff[, delta := CWM - FD]

cat("\n★★★ Figure 3b: dimension-specific contrasts★★★\n")
print(dim_diff[, .(delta = round(median(delta), 4),
                   lo = round(quantile(delta, .025), 4),
                   hi = round(quantile(delta, .975), 4),
                   P_CWM_win = round(mean(delta > 0), 3)), by = dimension])
cat("\nOpposite, well-supported signs across dimensions indicate a reversal in relative contributions.\n")

plot_dim <- hp_dim[term %in% c("CWM", "FD"),
                   .(med = median(Individual),
                     lo = quantile(Individual, .025),
                     hi = quantile(Individual, .975)),
                   by = .(dimension, term)]

# ------------------------------------------------------------------------------
# Repeat HP within forest types
# ------------------------------------------------------------------------------
hp_pft <- boot_hp(function(i) {
  rbindlist(lapply(levels(dat_sub$PFT5), function(p) {
    d <- spatial_thin(dat_sub[PFT5 == p], n_max = 1200)
    if (nrow(d) < 300) return(NULL)
    run_hp(d, blocks = BLOCKS_A)[, `:=`(PFT5 = p, n = nrow(d))][]
  }))
})

cat("\n================ Figure 3c: results by PFT ================\n")
sum_pft <- hp_pft[term %in% c("CWM", "FD"),
                  .(med = median(Individual),
                    lo = quantile(Individual, .025),
                    hi = quantile(Individual, .975)), by = .(PFT5, term)]
print(sum_pft)

# ------------------------------------------------------------------------------
# Define rolling HP across quantile windows
# ------------------------------------------------------------------------------
rolling_hp <- function(grad_var, window_q = 0.30, step_q = 0.05,
                       n_rep = 200, control_pft = FALSE) {
  qs <- seq(0, 1 - window_q, by = step_q)
  clusterExport(CL, c("grad_var", "window_q", "qs", "control_pft"),
                envir = environment())

  foreach(i = 1:n_rep, .combine = rbind,
          .packages = c("rdacca.hp", "data.table")) %dopar% {
    rbindlist(lapply(qs, function(q0) {
      lo  <- quantile(dat_sub[[grad_var]], q0,            na.rm = TRUE)
      hi  <- quantile(dat_sub[[grad_var]], q0 + window_q, na.rm = TRUE)
      sub <- dat_sub[get(grad_var) >= lo & get(grad_var) < hi]

      d <- if (control_pft) {
        n_each <- max(150, floor(1500 / uniqueN(sub$PFT5)))
        spatial_thin(sub[, .SD[sample(.N, min(.N, n_each))], by = PFT5],
                     n_max = 1500)
      } else spatial_thin(sub, n_max = 1500)
      if (nrow(d) < 250) return(NULL)

      drop <- if (grad_var == "AI_raw")  ARID else
              if (grad_var == "AGE_raw") AGE  else NULL
      env  <- setdiff(c(CLIM, AGE, FRAG, ARID), drop)

      run_hp(d, blocks = list(CWM = CWM_ALL, FD = FD_ALL, Env = env))[
        , `:=`(grad_center = median(sub[[grad_var]]), rep = i)][]
    }))
  }
}

# ------------------------------------------------------------------------------
# Run aridity and stand-age gradient analyses
# ------------------------------------------------------------------------------
roll_ai  <- rolling_hp("AI_raw",  n_rep = 200, control_pft = CONTROL_PFT_IN_AI)
roll_age <- rolling_hp("AGE_raw", n_rep = 200)

cat("\n★ Figure 4: identify any crossover between the two contribution trajectories.\n")

# ------------------------------------------------------------------------------
# Sensitivity analyses for predictor-block size and trait removal
# ------------------------------------------------------------------------------

# ------------------------------------------------------------------------------
# Random five composition predictors versus five heterogeneity predictors
# ------------------------------------------------------------------------------
hp_rand5 <- boot_hp(function(i)
  run_hp(SAMPLES[[i]], blocks = list(CWM5 = sample(CWM_ALL, 5),
                                     FD   = FD_ALL,
                                     Env  = c(CLIM, AGE, ARID))), N_FAIR)

f_rand <- dcast(hp_rand5[term %in% c("CWM5", "FD")], rep ~ term,
                value.var = "Individual")
f_rand[, delta := CWM5 - FD]

cat("\n============ 9a  Fairness analysis: random five CWM vs five FD ============\n")
cat("CWM5 =", round(median(f_rand$CWM5), 4),
    "  FD =", round(median(f_rand$FD), 4), "\n")
cat("ΔadjR2 =", round(median(f_rand$delta), 4),
    " 95%CI [", round(quantile(f_rand$delta, .025), 4), ",",
                round(quantile(f_rand$delta, .975), 4), "]\n")
cat("Proportion of replicates with CWM5 > FD =", round(mean(f_rand$delta > 0) * 100, 1), "%\n")
cat(">>> Primary inferential fairness test\n")

# ------------------------------------------------------------------------------
# Top-five comparison (descriptive, selected from the same data)
# ------------------------------------------------------------------------------
hp_top5 <- boot_hp(function(i) {
  d    <- SAMPLES[[i]]
  top5 <- run_hp(d, vars = CWM_ALL)[order(-Individual)][1:5, term]
  run_hp(d, blocks = list(CWM5 = top5, FD = FD_ALL,
                          Env = c(CLIM, AGE, ARID)))[
    , top5_set := paste(sort(top5), collapse = ",")][]
}, N_FAIR)

f_top <- dcast(hp_top5[term %in% c("CWM5", "FD")], rep ~ term,
               value.var = "Individual")
f_top[, delta := CWM5 - FD]

cat("\n============ 9b  Descriptive analysis: top five CWM vs five FD ============\n")
cat("CWM5(top5) =", round(median(f_top$CWM5), 4),
    "  FD =", round(median(f_top$FD), 4), "\n")
cat("Proportion of replicates with CWM5 > FD =", round(mean(f_top$delta > 0) * 100, 1), "%\n")

top_freq <- sort(table(unlist(strsplit(
  unique(hp_top5[, .(rep, top5_set)])$top5_set, ","))) / N_FAIR,
  decreasing = TRUE)
cat("\n★ Frequency with which each trait enters the top five:\n")
print(round(top_freq, 3))
cat("  · >0.9 -> indicate consistently selected traits\n")
cat("  · 0.4-0.6 -> may reflect sampling variability\n")

# ------------------------------------------------------------------------------
# Compare top-five and random-five results
# ------------------------------------------------------------------------------
bias     <- median(f_top$CWM5) - median(f_rand$CWM5)
bias_pct <- 100 * bias / median(f_rand$CWM5)
cat("\n============ Selection-bias diagnostics ============\n")
cat("Top-five minus random-five contrast =", round(bias, 4), "  relative inflation", round(bias_pct, 1), "%\n")
cat("  · <20% -> the CWM contribution is distributed across traits; use the balanced comparison as the primary fairness test\n")
cat("  · >50% -> the CWM contribution is concentrated in a subset of traits\n")
cat("            Discuss the influential traits and report both balanced and descriptive comparisons.\n")

# ------------------------------------------------------------------------------
# Leave-one-out trait analysis
# ------------------------------------------------------------------------------
hp_loo <- rbindlist(lapply(CWM_ALL, function(drop_trait) {
  keep <- setdiff(CWM_ALL, drop_trait)
  clusterExport(CL, "keep", envir = environment())
  boot_hp(function(i)
    run_hp(SAMPLES[[i]], blocks = list(CWM = keep, FD = FD_ALL,
                                       Env = c(CLIM, AGE, ARID))), 100
  )[, dropped := drop_trait][]
}))

loo <- dcast(hp_loo[term %in% c("CWM", "FD")],
             rep + dropped ~ term, value.var = "Individual")
loo[, delta := CWM - FD]
sum_loo <- loo[, .(delta = round(median(delta), 4),
                   lo = round(quantile(delta, .025), 4),
                   hi = round(quantile(delta, .975), 4),
                   P_win = round(mean(delta > 0), 3)), by = dropped][order(delta)]

cat("\n============ 9c  Leave-one-out analysis============\n")
print(sum_loo)
cat("★ The first row identifies the trait with the largest leave-one-out influence.\n")
cat("  · If all leave-one-out contrasts remain positive, the conclusion is robust; otherwise, inspect the influential trait.\n")

# ------------------------------------------------------------------------------
# Combine predictor-number comparisons
# ------------------------------------------------------------------------------
plot_fair <- rbindlist(list(
  data.table(scenario = "All 10 CWM",   delta = d_cf$delta),
  data.table(scenario = "Random 5 CWM", delta = f_rand$delta),
  data.table(scenario = "Top 5 CWM",    delta = f_top$delta)))
plot_fair[, scenario := factor(scenario,
          levels = c("All 10 CWM", "Random 5 CWM", "Top 5 CWM"))]

# ------------------------------------------------------------------------------
# Fit segmented regression for age breakpoints
# ------------------------------------------------------------------------------
d_seg <- spatial_thin(dat_sub, n_max = 5000)
lm0   <- lm(as.formula(paste(RESP, "~ AGE_raw")), data = d_seg)
seg   <- segmented(lm0, seg.Z = ~ AGE_raw, npsi = 2)

cat("\n============ Step 10: stand-age breakpoint analysis ============\n")
print(summary(seg)$psi)
print(davies.test(lm0, seg.Z = ~ AGE_raw))
plot(seg, main = "AC1 ~ Stand age (segmented)")
cat("\nReference stand-age groups are 25 and 60 years; see roll_age for the crossover estimate.\n")

# ------------------------------------------------------------------------------
# Save analysis results and close the cluster
# ------------------------------------------------------------------------------
stopCluster(CL); registerDoSEQ()

saveRDS(list(block = hp_block, var = hp_var, dim = hp_dim, pft = hp_pft,
             roll_ai = roll_ai, roll_age = roll_age,
             fair_random = hp_rand5, fair_top5 = hp_top5, loo = hp_loo,
             top5_freq = top_freq, sel_bias = bias, seg = seg,
             thin_km = THIN_KM, n = nrow(dat_sub),
             r2_pft_ai = r2_pft_ai, control_pft = CONTROL_PFT_IN_AI),
        file.path(OUT_DIR, "HP_results_all_PML.rds"))

cat("\n================================================================\n")
cat("  Completed. Review the following diagnostics:\n")
cat("  1. Step 4  ΔadjR2(CWM-FD) 95% CI: whether the confidence interval includes zero\n")
cat("  2. Step 6  whether opposing dimension-specific contrasts are present            -> guides the role of Figure 3b\n")
cat("  3. Step 8  whether the rolling stand-age trajectories cross     -> guides the interpretation of Figure 4\n")
cat("================================================================\n")
