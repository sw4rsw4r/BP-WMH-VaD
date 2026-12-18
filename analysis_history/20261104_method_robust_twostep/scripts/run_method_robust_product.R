# Method-robust two-step products for the locked APOE-excluded BP -> WMH -> VaD path.
# Reuses instruments_used.tsv. No new GWAS, no new clump, no gene scan.

local_lib <- "G:/projects/dementia/renv/library"
.libPaths(c(local_lib, .libPaths()))
suppressPackageStartupMessages({
  library(MendelianRandomization)
  library(dplyr)
  library(readr)
})

root <- normalizePath("G:/projects/dementia", winslash = "/", mustWork = TRUE)
src <- file.path(root, "analysis_history/20260830_twostep_bp_wmh_vad_apoe_excl/results/instruments_used.tsv")
out_dir <- file.path(root, "analysis_history/20261104_method_robust_twostep/results")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

iv <- read_tsv(src, show_col_types = FALSE)
iv <- iv %>% filter(iv_set == "apoe_excluded")

slot1 <- function(obj, name, idx = 1L) {
  val <- methods::slot(obj, name)
  if (length(val) >= idx) val[[idx]] else NA_real_
}

fit_one <- function(dat, method) {
  mr_in <- mr_input(
    bx = dat$bx, bxse = dat$bxse, by = dat$beta, byse = dat$se,
    snps = dat$rsid
  )
  obj <- switch(
    method,
    IVW = mr_ivw(mr_in, model = "random"),
    Penalized_IVW = mr_ivw(mr_in, model = "random", penalized = TRUE),
    Robust_IVW = mr_ivw(mr_in, model = "random", robust = TRUE),
    Weighted_median = mr_median(mr_in, weighting = "weighted")
  )
  tibble(
    method = method,
    n_snps = nrow(dat),
    estimate = slot1(obj, if (inherits(obj, "IVW")) "Estimate" else "Estimate"),
    se = slot1(obj, if (method == "Weighted_median") "StdError" else "StdError"),
    p = slot1(obj, "Pvalue")
  )
}

# Median uses StdError; IVW uses StdError. Egger would differ. Both non-Egger slots are StdError.
fit_one <- function(dat, method) {
  mr_in <- mr_input(
    bx = dat$bx, bxse = dat$bxse, by = dat$beta, byse = dat$se,
    snps = dat$rsid
  )
  obj <- switch(
    method,
    IVW = mr_ivw(mr_in, model = "random"),
    Penalized_IVW = mr_ivw(mr_in, model = "random", penalized = TRUE),
    Robust_IVW = mr_ivw(mr_in, model = "random", robust = TRUE),
    Weighted_median = mr_median(mr_in, weighting = "weighted")
  )
  se_name <- if (method == "Weighted_median") "StdError" else "StdError"
  tibble(
    method = method,
    n_snps = nrow(dat),
    estimate = methods::slot(obj, "Estimate"),
    se = methods::slot(obj, se_name),
    p = methods::slot(obj, "Pvalue")
  )
}

paths <- list(
  c("DBP", "WMH", 10),
  c("SBP", "WMH", 10),
  c("DBP", "VaD", 10),
  c("SBP", "VaD", 10),
  c("WMH", "VaD", 1)
)

est_rows <- list()
for (spec in paths) {
  dat <- iv %>% filter(exposure == spec[[1]], outcome == spec[[2]])
  scale <- as.numeric(spec[[3]])
  for (method in c("IVW", "Penalized_IVW", "Robust_IVW", "Weighted_median")) {
    row <- fit_one(dat, method)
    row$exposure <- spec[[1]]
    row$outcome <- spec[[2]]
    row$estimate <- row$estimate * scale
    row$se <- row$se * scale
    est_rows[[length(est_rows) + 1]] <- row
  }
}
estimates <- bind_rows(est_rows)

sobel <- function(a, sa, b, sb) {
  ind <- a * b
  se <- sqrt((a * sb)^2 + (b * sa)^2)
  lo <- ind - 1.96 * se
  hi <- ind + 1.96 * se
  p <- 2 * pnorm(-abs(ind / se))
  tibble(
    indirect_logOR = ind,
    indirect_se = se,
    indirect_p = p,
    indirect_OR = exp(ind),
    indirect_OR_lower = exp(lo),
    indirect_OR_upper = exp(hi)
  )
}

products <- list()
for (bp in c("DBP", "SBP")) {
  btab <- estimates %>% filter(.data$exposure == "WMH", .data$outcome == "VaD")
  atab <- estimates %>% filter(.data$exposure == bp, .data$outcome == "WMH")
  tot <- estimates %>% filter(.data$exposure == bp, .data$outcome == "VaD", .data$method == "IVW")
  for (am in c("IVW", "Penalized_IVW", "Robust_IVW", "Weighted_median")) {
    for (bm in c("IVW", "Weighted_median")) {
      a <- atab %>% filter(method == am)
      b <- btab %>% filter(method == bm)
      prod <- sobel(a$estimate, a$se, b$estimate, b$se)
      prop <- prod$indirect_logOR / tot$estimate
      products[[length(products) + 1]] <- tibble(
        exposure = bp,
        a_method = am,
        b_method = bm,
        n_a = a$n_snps,
        n_b = b$n_snps,
        a_beta = a$estimate,
        a_se = a$se,
        b_logOR = b$estimate,
        b_se = b$se,
        indirect_logOR = prod$indirect_logOR,
        indirect_se = prod$indirect_se,
        indirect_p = prod$indirect_p,
        indirect_OR = prod$indirect_OR,
        indirect_OR_lower = prod$indirect_OR_lower,
        indirect_OR_upper = prod$indirect_OR_upper,
        ivw_total_logOR = tot$estimate,
        descriptive_proportion_vs_ivw_total = prop,
        or_excludes_1 = prod$indirect_OR_lower > 1
      )
    }
  }
}
products <- bind_rows(products)

write_tsv(estimates, file.path(out_dir, "method_estimates.tsv"))
write_tsv(products, file.path(out_dir, "method_products.tsv"))

message("IVW DBP product check")
print(products %>% filter(exposure == "DBP", a_method == "IVW", b_method == "IVW") %>%
        select(indirect_OR, indirect_OR_lower, indirect_OR_upper, descriptive_proportion_vs_ivw_total))
message("All products")
print(products %>% select(exposure, a_method, b_method, indirect_OR, indirect_OR_lower, indirect_OR_upper, or_excludes_1, descriptive_proportion_vs_ivw_total))
