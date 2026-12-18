#!/usr/bin/env Rscript
# Prespecified additions for the BP -> WMH -> VaD manuscript.
# Instruments stay the existing APOE-excluded sets. No new instrument selection.

suppressPackageStartupMessages({
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) == 1) {
    script_path <- normalizePath(sub("^--file=", "", file_arg))
    hist_dir <- dirname(dirname(script_path))
    root <- dirname(dirname(hist_dir))
    setwd(root)
  } else {
    hist_dir <- file.path(getwd(), "analysis_history", "20261027_if_upgrade_checks")
    root <- getwd()
  }
  local_lib <- file.path("renv", "library")
  if (dir.exists(local_lib)) .libPaths(c(normalizePath(local_lib), .libPaths()))
  library(dplyr)
  library(readr)
  library(data.table)
  library(MendelianRandomization)
})

dir_results <- file.path(hist_dir, "results")
dir.create(dir_results, recursive = TRUE, showWarnings = FALSE)

APOE_LO <- 44909039
APOE_HI <- 45912650
in_apoe <- function(chrom, pos) {
  ch <- gsub("^chr", "", as.character(chrom))
  ch == "19" & !is.na(pos) & pos >= APOE_LO & pos <= APOE_HI
}

comp <- function(a) chartr("ACGT", "TGCA", toupper(a))

orient_beta <- function(beta, se, eaf, ea, oa, want_ea, want_oa) {
  ea <- toupper(ea); oa <- toupper(oa)
  want_ea <- toupper(want_ea); want_oa <- toupper(want_oa)
  same <- ea == want_ea & oa == want_oa
  flip <- ea == want_oa & oa == want_ea
  comp_same <- comp(ea) == want_ea & comp(oa) == want_oa
  comp_flip <- comp(ea) == want_oa & comp(oa) == want_ea
  out_b <- ifelse(same | comp_same, beta, ifelse(flip | comp_flip, -beta, NA_real_))
  out_e <- ifelse(same | comp_same, eaf, ifelse(flip | comp_flip, 1 - eaf, NA_real_))
  data.frame(beta = out_b, se = se, eaf = out_e, ok = !is.na(out_b))
}

slot1 <- function(obj, name) {
  v <- tryCatch(methods::slot(obj, name), error = function(e) NULL)
  if (is.null(v) || length(v) < 1) return(NA_real_)
  as.numeric(v)[1]
}

ivw_one <- function(bx, bxse, by, byse, scale = 1, binary = FALSE) {
  ok <- is.finite(bx) & is.finite(bxse) & is.finite(by) & is.finite(byse) & bxse > 0 & byse > 0
  bx <- bx[ok]; bxse <- bxse[ok]; by <- by[ok]; byse <- byse[ok]
  obj <- mr_ivw(mr_input(bx = bx, bxse = bxse, by = by, byse = byse), model = "random")
  est <- slot1(obj, "Estimate") * scale
  se <- slot1(obj, "StdError") * scale
  lo <- slot1(obj, "CILower") * scale
  hi <- slot1(obj, "CIUpper") * scale
  data.frame(
    n = length(bx),
    estimate = est,
    se = se,
    lower = lo,
    upper = hi,
    effect = if (binary) exp(est) else est,
    effect_lower = if (binary) exp(lo) else lo,
    effect_upper = if (binary) exp(hi) else hi,
    p = slot1(obj, "Pvalue"),
    stringsAsFactors = FALSE
  )
}

cond_f <- function(bx, sebx) {
  # Sanderson, Spiller, Bowden 2021 conditional F, gencov fixed at 0. Two exposures.
  n <- nrow(bx)
  k <- 2
  delta <- numeric(k)
  sig2 <- matrix(0, n, k)
  q <- numeric(k)
  for (i in 1:k) {
    fit <- lm(bx[, i] ~ bx[, -i] - 1)
    delta[i] <- coef(fit)[1]
    sig2[, i] <- sebx[, -i]^2 * delta[i]^2 + sebx[, i]^2
    fitted <- as.numeric(bx[, -i] * delta[i])
    q[i] <- sum((bx[, i] - fitted)^2 / sig2[, i]) / (n - k + 1)
  }
  q
}

lookup_bp <- function(path, targets) {
  wanted <- unique(paste(targets$chrom_hg19, targets$pos_hg19, "SNP", sep = ":"))
  con <- gzfile(path, open = "rt")
  on.exit(close(con), add = TRUE)
  header <- strsplit(readLines(con, n = 1, warn = FALSE), " ", fixed = TRUE)[[1]]
  idx <- setNames(seq_along(header), header)
  rows <- list()
  repeat {
    lines <- readLines(con, n = 200000, warn = FALSE)
    if (length(lines) == 0) break
    keys <- sub(" .*", "", lines)
    keep <- which(keys %in% wanted)
    if (length(keep) == 0) next
    parts <- strsplit(lines[keep], " ", fixed = TRUE)
    for (p in parts) {
      rows[[length(rows) + 1]] <- data.frame(
        MarkerName = p[idx[["MarkerName"]]],
        Allele1 = p[idx[["Allele1"]]],
        Allele2 = p[idx[["Allele2"]]],
        Freq1 = as.numeric(p[idx[["Freq1"]]]),
        Effect = as.numeric(p[idx[["Effect"]]]),
        StdErr = as.numeric(p[idx[["StdErr"]]]),
        P = as.numeric(p[idx[["P"]]]),
        TotalSampleSize = as.numeric(p[idx[["TotalSampleSize"]]]),
        stringsAsFactors = FALSE
      )
    }
  }
  dt <- bind_rows(rows)
  split_id <- strsplit(dt$MarkerName, ":", fixed = TRUE)
  dt$chrom_hg19 <- vapply(split_id, `[[`, character(1), 1)
  dt$pos_hg19 <- as.numeric(vapply(split_id, `[[`, character(1), 2))
  dt
}

load_iv <- function(exposure) {
  dat <- read_tsv(file.path("data/RData", paste0(exposure, "_gwas_ivs.tsv")), show_col_types = FALSE)
  dat$in_apoe <- in_apoe(dat$chrom_hg19, dat$pos_hg19)
  dat
}

load_pair <- function(exposure, outcome) {
  read_tsv(file.path("data/RData", paste0(outcome, "_", exposure, "_gwas_iv.tsv")), show_col_types = FALSE)
}

message("Loading instruments")
iv_dbp <- load_iv("DBP")
iv_sbp <- load_iv("SBP")
iv_wmh <- load_iv("WMH")
pair <- list(
  WMH_DBP = load_pair("DBP", "WMH"),
  VaD_DBP = load_pair("DBP", "VaD"),
  WMH_SBP = load_pair("SBP", "WMH"),
  VaD_SBP = load_pair("SBP", "VaD"),
  VaD_WMH = load_pair("WMH", "VaD")
)

exclude_join <- function(iv) {
  iv %>% transmute(rsid, chrom_hg19, pos_hg19, in_apoe, exp_ea = effect, exp_oa = other, exp_beta = beta, exp_se = se, exp_eaf = eaf)
}

dbp_key <- exclude_join(iv_dbp)
sbp_key <- exclude_join(iv_sbp)
wmh_key <- exclude_join(iv_wmh)

prep_bp <- function(bp_name, key, wmh_pair, vad_pair) {
  w <- wmh_pair %>% transmute(rsid, wmh_beta = beta, wmh_se = se, wmh_bx = bx, wmh_bxse = bxse, wmh_ea = effect, wmh_oa = other)
  v <- vad_pair %>% transmute(rsid, vad_beta = beta, vad_se = se, vad_bx = bx, vad_bxse = bxse, vad_ea = effect, vad_oa = other)
  dat <- key %>%
    inner_join(w, by = "rsid") %>%
    inner_join(v, by = "rsid") %>%
    filter(!in_apoe, is.finite(vad_bx), is.finite(wmh_beta), is.finite(vad_beta))
  # Both pair files were harmonized to the exposure allele. Flip WMH if its bx opposes the VaD bx.
  same <- abs(dat$wmh_bx - dat$vad_bx) <= pmax(1e-6, 0.02 * abs(dat$vad_bx))
  flip <- abs(dat$wmh_bx + dat$vad_bx) <= pmax(1e-6, 0.02 * abs(dat$vad_bx))
  dat$wmh_beta <- ifelse(flip, -dat$wmh_beta, ifelse(same, dat$wmh_beta, NA_real_))
  dat$orient_ok <- same | flip
  dat %>%
    transmute(
      rsid, chrom_hg19, pos_hg19, source = paste0(bp_name, "_iv"),
      ea = vad_ea, oa = vad_oa,
      bx_bp = vad_bx, bxse_bp = vad_bxse,
      bx_wmh = wmh_beta, bxse_wmh = wmh_se,
      by = vad_beta, byse = vad_se,
      orient_ok
    )
}

message("Looking up WMH instruments in Evangelou BP")
lookup_file <- file.path(dir_results, "wmh_iv_bp_lookup.tsv")
if (file.exists(lookup_file)) {
  bp_hits <- read_tsv(lookup_file, show_col_types = FALSE)
} else {
  bp_hits <- rbind(
    cbind(trait = "DBP", lookup_bp("data/GWAS/Evangelou_30224653_DBP.txt.gz", iv_wmh)),
    cbind(trait = "SBP", lookup_bp("data/GWAS/Evangelou_30224653_SBP.txt.gz", iv_wmh))
  )
  write_tsv(bp_hits, lookup_file)
}

prep_wmh <- function(bp_name, hits) {
  h <- hits %>% filter(trait == bp_name)
  dat <- wmh_key %>%
    mutate(chrom_hg19 = as.character(chrom_hg19), pos_hg19 = as.numeric(pos_hg19)) %>%
    filter(!in_apoe) %>%
    inner_join(pair$VaD_WMH %>% transmute(
      rsid, by = beta, byse = se, bx_wmh = bx, bxse_wmh = bxse, ea = effect, oa = other
    ), by = "rsid") %>%
    inner_join(h %>% transmute(
      chrom_hg19 = as.character(chrom_hg19),
      pos_hg19 = as.numeric(pos_hg19),
      bp_beta = Effect, bp_se = StdErr, bp_eaf = Freq1,
      bp_ea = Allele1, bp_oa = Allele2
    ), by = c("chrom_hg19", "pos_hg19"))
  ori <- orient_beta(dat$bp_beta, dat$bp_se, dat$bp_eaf, dat$bp_ea, dat$bp_oa, dat$ea, dat$oa)
  dat$bx_bp <- ori$beta
  dat$bxse_bp <- ori$se
  dat$orient_ok <- ori$ok
  dat %>%
    transmute(
      rsid, chrom_hg19, pos_hg19, source = "WMH_iv",
      ea, oa, bx_bp, bxse_bp, bx_wmh, bxse_wmh, by, byse, orient_ok
    )
}

build_union <- function(bp_rows, wmh_rows) {
  bp_rows$chrom_hg19 <- as.character(bp_rows$chrom_hg19)
  wmh_rows$chrom_hg19 <- as.character(wmh_rows$chrom_hg19)
  both <- bind_rows(bp_rows, wmh_rows) %>%
    filter(orient_ok, is.finite(bx_bp), is.finite(bx_wmh), is.finite(by), bxse_bp > 0, bxse_wmh > 0, byse > 0)
  both %>% group_by(rsid) %>% slice(1) %>% ungroup()
}

run_mvmr_block <- function(bp_name, dat) {
  # Exposure unit is 10 mm Hg: divide the mm Hg betas, which multiplies the causal estimate by 10.
  dat$bx_bp10 <- dat$bx_bp / 10
  dat$bxse_bp10 <- dat$bxse_bp / 10
  uni <- ivw_one(dat$bx_bp10, dat$bxse_bp10, dat$by, dat$byse, scale = 1, binary = TRUE)
  wmh_only <- dat %>% filter(source == "WMH_iv")
  uni_wmh <- if (nrow(wmh_only) >= 3) {
    ivw_one(wmh_only$bx_wmh, wmh_only$bxse_wmh, wmh_only$by, wmh_only$byse, scale = 1, binary = TRUE)
  } else {
    NULL
  }
  mv_in <- mr_mvinput(
    bx = as.matrix(dat[, c("bx_bp10", "bx_wmh")]),
    bxse = as.matrix(dat[, c("bxse_bp10", "bxse_wmh")]),
    by = dat$by, byse = dat$byse,
    exposure = c(bp_name, "WMH"), outcome = "VaD", snps = dat$rsid
  )
  methods <- list(
    MV_IVW = function() mr_mvivw(mv_in),
    MV_Egger = function() mr_mvegger(mv_in),
    MV_median = function() mr_mvmedian(mv_in)
  )
  rows <- list()
  for (nm in names(methods)) {
    obj <- tryCatch(methods[[nm]](), error = function(e) {
      message(bp_name, " ", nm, " failed: ", conditionMessage(e))
      NULL
    })
    if (is.null(obj)) next
    est <- as.numeric(methods::slot(obj, "Estimate"))
    se <- tryCatch(as.numeric(methods::slot(obj, "StdError")), error = function(e) rep(NA_real_, length(est)))
    if (any(!is.finite(se))) {
      se2 <- tryCatch(as.numeric(methods::slot(obj, "StdError.Est")), error = function(e) NULL)
      if (!is.null(se2) && length(se2) == length(est)) se <- se2
    }
    lo <- tryCatch(as.numeric(methods::slot(obj, "CILower")), error = function(e) est - 1.96 * se)
    hi <- tryCatch(as.numeric(methods::slot(obj, "CIUpper")), error = function(e) est + 1.96 * se)
    p <- tryCatch(as.numeric(methods::slot(obj, "Pvalue")), error = function(e) rep(NA_real_, length(est)))
    for (i in seq_along(est)) {
      rows[[length(rows) + 1]] <- data.frame(
        bp = bp_name, method = nm, exposure = c(bp_name, "WMH")[i],
        n = nrow(dat),
        log_or = est[i], se = se[i], lower = lo[i], upper = hi[i],
        OR = exp(est[i]), OR_lower = exp(lo[i]), OR_upper = exp(hi[i]),
        p = p[i], stringsAsFactors = FALSE
      )
    }
  }
  mv <- bind_rows(rows)
  direct <- mv %>% filter(method == "MV_IVW", exposure == bp_name)
  indirect <- uni$estimate - direct$log_or
  # Difference-method SE treating the two estimates as dependent and using the larger, conservative SE.
  indirect_se <- sqrt(uni$se^2 + direct$se^2)
  fcond <- cond_f(as.matrix(dat[, c("bx_bp10", "bx_wmh")]), as.matrix(dat[, c("bxse_bp10", "bxse_wmh")]))
  theta <- c(direct$log_or, mv %>% filter(method == "MV_IVW", exposure == "WMH") %>% pull(log_or))
  resid <- dat$by - dat$bx_bp10 * theta[1] - dat$bx_wmh * theta[2]
  q <- sum((resid / dat$byse)^2)
  summary_row <- data.frame(
    bp = bp_name,
    n_union = nrow(dat),
    n_bp_iv = sum(dat$source == paste0(bp_name, "_iv")),
    n_wmh_iv = sum(dat$source == "WMH_iv"),
    cor_bx = cor(dat$bx_bp10, dat$bx_wmh),
    cond_F_bp = fcond[1],
    cond_F_wmh = fcond[2],
    mean_F_bp = mean((dat$bx_bp10 / dat$bxse_bp10)^2),
    mean_F_wmh = mean((dat$bx_wmh / dat$bxse_wmh)^2),
    total_log_or = uni$estimate,
    total_OR = uni$effect,
    total_OR_lower = uni$effect_lower,
    total_OR_upper = uni$effect_upper,
    total_p = uni$p,
    direct_log_or = direct$log_or,
    direct_OR = direct$OR,
    direct_OR_lower = direct$OR_lower,
    direct_OR_upper = direct$OR_upper,
    direct_p = direct$p,
    indirect_log_or = indirect,
    indirect_se = indirect_se,
    indirect_OR = exp(indirect),
    indirect_OR_lower = exp(indirect - 1.96 * indirect_se),
    indirect_OR_upper = exp(indirect + 1.96 * indirect_se),
    prop = indirect / uni$estimate,
    Q = q,
    Q_df = nrow(dat) - 2,
    Q_p = pchisq(q, nrow(dat) - 2, lower.tail = FALSE),
    stringsAsFactors = FALSE
  )
  list(snps = dat, estimates = mv, summary = summary_row, uni_wmh = uni_wmh)
}

message("Building unions")
dbp_bp <- prep_bp("DBP", dbp_key, pair$WMH_DBP, pair$VaD_DBP)
sbp_bp <- prep_bp("SBP", sbp_key, pair$WMH_SBP, pair$VaD_SBP)
dbp_wmh <- prep_wmh("DBP", bp_hits)
sbp_wmh <- prep_wmh("SBP", bp_hits)
dbp_u <- build_union(dbp_bp, dbp_wmh)
sbp_u <- build_union(sbp_bp, sbp_wmh)

message("DBP union n=", nrow(dbp_u), " SBP union n=", nrow(sbp_u))
dbp_res <- run_mvmr_block("DBP", dbp_u)
sbp_res <- run_mvmr_block("SBP", sbp_u)

# Locked univariable checks on the original APOE-excluded pair files.
check_one <- function(pair_df, key, scale, binary) {
  dat <- pair_df %>% inner_join(key %>% select(rsid, in_apoe), by = "rsid") %>% filter(!in_apoe)
  ivw_one(dat$bx, dat$bxse, dat$beta, dat$se, scale = scale, binary = binary)
}
checks <- bind_rows(
  cbind(path = "DBP_WMH", check_one(pair$WMH_DBP, dbp_key, 10, FALSE)),
  cbind(path = "SBP_WMH", check_one(pair$WMH_SBP, sbp_key, 10, FALSE)),
  cbind(path = "DBP_VaD", check_one(pair$VaD_DBP, dbp_key, 10, TRUE)),
  cbind(path = "SBP_VaD", check_one(pair$VaD_SBP, sbp_key, 10, TRUE)),
  cbind(path = "WMH_VaD", check_one(pair$VaD_WMH, wmh_key, 1, TRUE))
)

write_tsv(dbp_res$snps, file.path(dir_results, "mvmr_snps_DBP_WMH_VaD.tsv"))
write_tsv(sbp_res$snps, file.path(dir_results, "mvmr_snps_SBP_WMH_VaD.tsv"))
write_tsv(bind_rows(dbp_res$estimates, sbp_res$estimates), file.path(dir_results, "mvmr_estimates.tsv"))
write_tsv(bind_rows(dbp_res$summary, sbp_res$summary), file.path(dir_results, "mvmr_summary.tsv"))
write_tsv(checks, file.path(dir_results, "locked_ivw_reproduction.tsv"))

message("Locked IVW reproduction:")
print(checks)
message("MVMR summary:")
print(bind_rows(dbp_res$summary, sbp_res$summary))
message("DONE")
