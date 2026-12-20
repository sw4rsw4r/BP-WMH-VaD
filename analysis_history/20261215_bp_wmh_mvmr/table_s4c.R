# Table S4C. Fit the original FinnGen R13 MR-Egger and weighted-median
# models with the archived ordering of the harmonized WMH instruments.
suppressPackageStartupMessages(library(MendelianRandomization))
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
stopifnot(length(script) == 1L)
here <- dirname(normalizePath(script))
hist <- dirname(here)
instruments <- read.delim(file.path(hist, "20260830_r13_bp_indep_wmh_vad_bryois",
                                    "results", "instruments_used_r13.tsv"))
lookup <- read.delim(file.path(hist, "20261112_claude_if_checks", "results", "lookup_harmonized.tsv"))
wmh <- subset(lookup, role == "twostep" & exposure == "WMH" & source == "R13")
sets <- list(all16 = instruments$keep_unrestricted, bp_screen10 = instruments$keep_bpindep_5e8)
stopifnot(sum(sets$all16) == 16L, sum(sets$bp_screen10) == 10L)
results <- list()
for (key in names(sets)) {
  d <- instruments[sets[[key]], ]
  z <- wmh[match(d$rsid, wmh$rsid), ]
  stopifnot(all(z$rsid == d$rsid))
  for (v in c("bx", "bxse", "by", "byse")) stopifnot(max(abs(d[[v]] - z[[v]])) < 1e-9)
  fit <- mr_input(bx = d$bx, bxse = d$bxse, by = d$by, byse = d$byse, snps = d$rsid)
  med <- mr_median(fit, weighting = "weighted")
  egger <- mr_egger(fit)
  results[[key]] <- data.frame(
    model = key, n = nrow(d), method = c("Weighted median", "MR-Egger"),
    OR = exp(c(med@Estimate, egger@Estimate)),
    lo = exp(c(med@CILower, egger@CILower.Est)),
    hi = exp(c(med@CIUpper, egger@CIUpper.Est)))
}
out <- do.call(rbind, results)
print(out)
write.table(out, file.path(here, "results", "s4c_robust.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
