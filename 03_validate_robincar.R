# ==============================================================================
# Program     : 03_validate_robincar.R
# Project     : Implementing G-Computation for Multi-Arm Clinical Trials in SAS
#               (PharmaSUG 2027)
# Purpose     : Reference RobinCar estimates and SEs for imputation 1 only.
# Input       : data/imp1.csv (from 02_gcomp_analysis.sas; also included in
#               the repository, so this script runs without SAS)
# Output      : output/r_imp1_results.csv
# Requirements: R >= 4.1, RobinCar 1.2.0
# Usage       : Set REPO below (or the environment variable GCOMP_REPO), then
#               run before 03_compare_sas_r.sas.
# ==============================================================================

library(RobinCar)

# --- User settings ------------------------------------------------------------
repo <- Sys.getenv("GCOMP_REPO", unset = "/path/to/gcomp-multiarm-sas")

arms   <- c("Placebo", "Treatment A", "Treatment B", "Treatment C")  # control first
strata <- paste("Stratum", 1:4)                                       # reference first

# --- Read data ----------------------------------------------------------------
imp1 <- read.csv(file.path(repo, "data", "imp1.csv"),
                 stringsAsFactors = FALSE, check.names = FALSE,
                 colClasses = c(USUBJID = "character"))

out_dir <- file.path(repo, "output")
dir.create(out_dir, showWarnings = FALSE)
k <- length(arms)

# Check the completed dataset before fitting.
required <- c("USUBJID", "ARMCD", "STRATUM", "BASE", "Y")
stopifnot(all(required %in% names(imp1)))
stopifnot(nrow(imp1) > 0L,
          !anyNA(imp1[required]),
          !anyDuplicated(imp1$USUBJID),
          all(imp1$ARMCD %in% arms),
          all(imp1$STRATUM %in% strata),
          all(imp1$Y %in% c(0, 1)),
          all(is.finite(imp1$BASE)),
          all(table(factor(imp1$ARMCD, levels = arms),
                    factor(imp1$STRATUM, levels = strata)) > 0L))

# --- RobinCar for one completed dataset ---------------------------------------
fit_one <- function(d, contrast) {
  d$ARMCD   <- factor(d$ARMCD,   levels = arms)
  d$STRATUM <- factor(d$STRATUM, levels = strata)
  robincar_glm(
    df              = d,
    treat_col       = "ARMCD",
    response_col    = "Y",
    formula         = as.formula("Y ~ ARMCD + STRATUM + BASE"),
    car_strata_cols = "STRATUM",
    car_scheme      = "permuted-block",
    g_family        = binomial(link = "logit"),
    contrast_h      = contrast,
    variance_type   = 1
  )
}

run_one <- function(d) {
  f_rd  <- fit_one(d, "diff")
  f_lrr <- fit_one(d, "log_ratio")
  f_lor <- fit_one(d, "log_odds_ratio")
  rbind(
    data.frame(type = "arm",      arm = seq_len(k), measure = "theta",
               estimate = f_rd$main$result$estimate,      se = f_rd$main$result$se),
    data.frame(type = "contrast", arm = 2:k,        measure = "RD",
               estimate = f_rd$contrast$result$estimate,  se = f_rd$contrast$result$se),
    data.frame(type = "contrast", arm = 2:k,        measure = "logRR",
               estimate = f_lrr$contrast$result$estimate, se = f_lrr$contrast$result$se),
    data.frame(type = "contrast", arm = 2:k,        measure = "logOR",
               estimate = f_lor$contrast$result$estimate, se = f_lor$contrast$result$se)
  )
}

# --- First completed dataset only ---------------------------------------------
res <- run_one(imp1)

# Ensure the expected number of unique, finite results before export.
stopifnot(nrow(res) == k + 3L * (k - 1L),
          !anyDuplicated(res[c("type", "arm", "measure")]),
          all(is.finite(res$estimate)), all(is.finite(res$se)),
          all(res$se >= 0))
res <- res[order(res$type, res$arm, res$measure), ]

write.csv(res, file.path(out_dir, "r_imp1_results.csv"), row.names = FALSE)

# --- Log ----------------------------------------------------------------------
cat("R version       :", R.version.string, "\n")
cat("RobinCar version:", as.character(packageVersion("RobinCar")), "\n")
cat("Imputation      : 1\n")
cat("Participants    :", nrow(imp1), "\n")
cat("Rows written    :", nrow(res), "\n")
print(res, row.names = FALSE, digits = 10)
