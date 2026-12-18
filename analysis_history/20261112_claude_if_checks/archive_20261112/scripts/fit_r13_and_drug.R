# -*- coding: utf-8 -*-
.libPaths(c("G:/projects/dementia/renv/library", .libPaths()))
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(MendelianRandomization)
})

out_dir <- "G:/projects/dementia/analysis_history/20261112_claude_if_checks/results"
dat <- read_tsv(file.path(out_dir, "lookup_harmonized.tsv"), show_col_types = FALSE)

slot1 <- function(obj, name, idx = 1) {
  v <- tryCatch(methods::slot(obj, name), error = function(e) NULL)
  if (is.null(v) || length(v) < idx) return(NA_real_)
  as.numeric(v)[idx]
}

ivw_fit <- function(bx, bxse, by, byse, scale = 1) {
  ok <- is.finite(bx) & is.finite(bxse) & is.finite(by) & is.finite(byse) & bxse > 0 & byse > 0
  bx <- bx[ok]; bxse <- bxse[ok]; by <- by[ok]; byse <- byse[ok]
  if (length(bx) == 1) {
    est <- by[1] / bx[1] * scale
    se <- byse[1] / abs(bx[1]) * scale
    return(data.frame(n = 1L, method = "Wald", beta = est, se = se,
                       lo = est - 1.96 * se, hi = est + 1.96 * se,
                       p = 2 * pnorm(-abs(est / se)), OR = exp(est),
                       OR_lo = exp(est - 1.96 * se), OR_hi = exp(est + 1.96 * se)))
  }
  if (length(bx) < 2) {
    return(data.frame(n = length(bx), method = "not_estimable", beta = NA, se = NA,
                       lo = NA, hi = NA, p = NA, OR = NA, OR_lo = NA, OR_hi = NA))
  }
  obj <- mr_ivw(mr_input(bx = bx, bxse = bxse, by = by, byse = byse), model = "random")
  est <- slot1(obj, "Estimate") * scale
  se <- slot1(obj, "StdError") * scale
  lo <- slot1(obj, "CILower") * scale
  hi <- slot1(obj, "CIUpper") * scale
  # MendelianRandomization scales CI with the estimate only if we scale inputs.
  # Scale the inputs instead so CI matches.
  obj <- mr_ivw(mr_input(bx = bx / scale, bxse = bxse / scale, by = by, byse = byse), model = "random")
  est <- slot1(obj, "Estimate")
  se <- slot1(obj, "StdError")
  lo <- slot1(obj, "CILower")
  hi <- slot1(obj, "CIUpper")
  p <- slot1(obj, "Pvalue")
  data.frame(n = length(bx), method = "IVW", beta = est, se = se, lo = lo, hi = hi, p = p,
             OR = exp(est), OR_lo = exp(lo), OR_hi = exp(hi))
}

tw <- dat %>% filter(role == "twostep", source == "R13", align %in% c("same", "flip", "comp_same", "comp_flip"))
locked_a <- tribble(
  ~exposure, ~a, ~a_se,
  "DBP", 0.1755891962191872, 0.03094679461317501,
  "SBP", 0.09126866134081264, 0.016807364502734554
)
# WMH -> VaD b is estimated below. a above is the locked APOE-excluded BP -> WMH IVW per 10 mm Hg.

rows <- list()
for (exposure in c("DBP", "SBP", "WMH")) {
  sub <- tw %>% filter(exposure == !!exposure)
  scale <- if (exposure == "WMH") 1 else 10
  fit_r13 <- ivw_fit(sub$bx, sub$bxse, sub$by, sub$byse, scale)
  fit_r12 <- ivw_fit(sub$bx, sub$bxse, sub$r12_beta_locked, sub$r12_se_locked, scale)
  rows[[length(rows) + 1]] <- cbind(exposure = exposure, outcome = "R13", fit_r13)
  rows[[length(rows) + 1]] <- cbind(exposure = exposure, outcome = "R12_locked_same_snps", fit_r12)
}
est <- bind_rows(rows)

brow <- est %>% filter(exposure == "WMH", outcome == "R13")
products <- list()
set.seed(13)
for (i in seq_len(nrow(locked_a))) {
  exposure <- locked_a$exposure[i]
  a <- locked_a$a[i]
  a_se <- locked_a$a_se[i]
  b <- brow$beta
  b_se <- brow$se
  ind <- a * b
  se0 <- sqrt(b^2 * a_se^2 + a^2 * b_se^2)
  se1 <- sqrt(b^2 * a_se^2 + a^2 * b_se^2 + 2 * a * b * a_se * b_se)
  draws <- replicate(20000, {
    aa <- rnorm(1, a, a_se)
    bb <- rnorm(1, b, b_se)
    aa * bb
  })
  total <- est %>% filter(exposure == !!exposure, outcome == "R13")
  products[[i]] <- data.frame(
    exposure = exposure,
    b_n = brow$n,
    b_OR = brow$OR, b_lo = brow$OR_lo, b_hi = brow$OR_hi, b_p = brow$p,
    indirect_OR = exp(ind),
    indirect_lo = exp(ind - 1.96 * se0),
    indirect_hi = exp(ind + 1.96 * se0),
    indirect_p = 2 * pnorm(-abs(ind / se0)),
    rho1_lo = exp(ind - 1.96 * se1),
    rho1_hi = exp(ind + 1.96 * se1),
    boot_lo = exp(quantile(draws, 0.025)),
    boot_hi = exp(quantile(draws, 0.975)),
    total_OR = total$OR, total_lo = total$OR_lo, total_hi = total$OR_hi, total_p = total$p,
    proportion = ind / total$beta
  )
}
prod <- bind_rows(products)

drug <- dat %>% filter(role == "drug", align %in% c("same", "flip", "comp_same", "comp_flip"))
drug_rows <- list()
for (gene in unique(drug$gene)) {
  for (source in c("WMH", "R12", "R13")) {
    sub <- drug %>% filter(gene == !!gene, source == !!source)
    fit <- ivw_fit(sub$bx, sub$bxse, sub$by, sub$byse, scale = 10)
    # Per-SNP Wald as well
    if (nrow(sub) >= 1) {
      for (j in seq_len(nrow(sub))) {
        w <- ivw_fit(sub$bx[j], sub$bxse[j], sub$by[j], sub$byse[j], scale = 10)
        drug_rows[[length(drug_rows) + 1]] <- cbind(
          gene = gene, source = source, rsid = sub$rsid[j], level = "Wald", w
        )
      }
    }
    drug_rows[[length(drug_rows) + 1]] <- cbind(
      gene = gene, source = source, rsid = "combined", level = fit$method, fit
    )
  }
}
drug_out <- bind_rows(drug_rows)

miss <- dat %>% filter(role == "twostep", source == "R13", !align %in% c("same", "flip", "comp_same", "comp_flip"))
write_tsv(est, file.path(out_dir, "r13_ivw.tsv"))
write_tsv(prod, file.path(out_dir, "r13_products.tsv"))
write_tsv(drug_out, file.path(out_dir, "drug_target_mr.tsv"))
write_tsv(miss, file.path(out_dir, "r13_unmatched.tsv"))
message("IVW")
print(est %>% select(exposure, outcome, n, method, beta, lo, hi, p, OR, OR_lo, OR_hi))
message("PRODUCTS")
print(prod)
message("DRUG combined")
print(drug_out %>% filter(rsid == "combined") %>% select(gene, source, n, method, OR, OR_lo, OR_hi, p))
message("UNMATCHED")
print(miss %>% select(exposure, rsid, align))
