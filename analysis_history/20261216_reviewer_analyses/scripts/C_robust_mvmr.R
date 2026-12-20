# C. Pleiotropy-robust multivariable estimators for the BP-adjusted WMH -> VaD step.
# Instrument sets are those fixed in 20261215_bp_wmh_mvmr/results/matrices.tsv.
# BP columns are per 10 mmHg; WMH on the deposited scale; outcome log OR.
suppressPackageStartupMessages(library(MendelianRandomization))
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
if (length(script) != 1L) stop("Run with Rscript --vanilla C_robust_mvmr.R")
root <- normalizePath(file.path(dirname(script), "../../.."), mustWork = TRUE)
m <- read.delim(file.path(root, "analysis_history/20261215_bp_wmh_mvmr/results/matrices.tsv"))
out <- file.path(root, "analysis_history/20261216_reviewer_analyses/results/C_robust_mvmr.tsv")
rows <- list()
add <- function(model, grid, ep, method, est, se, lo, hi, p, extra = "NA") {
  rows[[length(rows) + 1]] <<- data.frame(model, grid, release = ep, method, n = nrow(d),
    b = est, se = se, OR = exp(est), lo = exp(lo), hi = exp(hi), p = p, note = extra)
}
for (model in c("DBP", "SBP", "DBP+SBP")) {
  bp <- strsplit(model, "\\+")[[1]]
  traits <- c(bp, "WMH")
  for (grid in c("full", "100", "25", "nonpal")) {
    d <- m[m$model == model & m$grid == grid, ]
    if (!nrow(d)) next
    bx <- as.matrix(d[, traits]); sx <- as.matrix(d[, paste0("s", traits)])
    k <- length(traits)
    for (ep in c("R12", "R13")) {
      inp <- mr_mvinput(bx = bx, bxse = sx, by = d[[ep]], byse = d[[paste0("s", ep)]],
                        exposure = traits, outcome = paste0("VaD_", ep), snps = d$rsid)
      w <- k
      f <- mr_mvivw(inp, model = "random")
      add(model, grid, ep, "IVW", f@Estimate[w], f@StdError[w], f@CILower[w], f@CIUpper[w], f@Pvalue[w])
      e <- mr_mvegger(inp, orientate = k)
      add(model, grid, ep, "Egger", e@Estimate[w], e@StdError.Est[w], e@CILower.Est[w], e@CIUpper.Est[w], e@Pvalue.Est[w],
          sprintf("intercept=%.4g p=%.3g", e@Intercept, e@Pvalue.Int))
      set.seed(20261216)
      md <- mr_mvmedian(inp, iterations = 5000)
      add(model, grid, ep, "Median", md@Estimate[w], md@StdError[w], md@CILower[w], md@CIUpper[w], md@Pvalue[w])
      la <- tryCatch(mr_mvlasso(inp), error = function(err) NULL)
      if (!is.null(la)) add(model, grid, ep, "Lasso", la@Estimate[w], la@StdError[w], la@CILower[w], la@CIUpper[w], la@Pvalue[w],
                            sprintf("valid=%s/%d", paste(la@Valid, collapse=","), nrow(d)))
      rho <- diag(k + 1)
      if (length(bp) == 2) rho[1, 2] <- rho[2, 1] <- 0.5
      if (!(grid %in% c("25", "100"))) { cat(model, grid, ep, "done\n"); flush.console(); next }
      cm <- tryCatch(mr_mvcML(inp, n = 37322, DP = TRUE, num_pert = 100, K_vec = 0:min(20, nrow(d) - k - 2), rho_mat = rho, seed = 20261216),
                     error = function(err) {message(model, grid, ep, " cML: ", conditionMessage(err)); NULL})
      if (!is.null(cm)) add(model, grid, ep, "cML-DP", cm@Estimate[w], cm@StdError[w], cm@CILower[w], cm@CIUpper[w], cm@Pvalue[w],
                            sprintf("invalid=%d", length(cm@BIC_invalid)))
      cat(model, grid, ep, "done\n"); flush.console()
    }
  }
}
res <- do.call(rbind, rows)
write.table(res, out, sep = "\t", quote = FALSE, row.names = FALSE)
print(res[res$grid %in% c("full", "25"), c("model", "grid", "release", "method", "OR", "lo", "hi", "p", "note")], digits = 3)
