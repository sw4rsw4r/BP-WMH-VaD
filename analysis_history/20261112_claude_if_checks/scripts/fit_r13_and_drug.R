#!/usr/bin/env Rscript
# Refit marginal IVW paths on fixed instruments. No BP adjustment is made in b.
# Outputs are separate from any multivariable mediation analysis.
args <- commandArgs(trailingOnly = FALSE)
script <- sub("^--file=", "", grep("^--file=", args, value = TRUE))
stopifnot(length(script)==1)
here <- dirname(dirname(normalizePath(script)))
root <- dirname(dirname(here))
.libPaths(c(file.path(root, "renv", "library"), .libPaths()))
out_dir <- file.path(here, "results")
dat <- read.delim(file.path(out_dir, "lookup_harmonized.tsv"), check.names=FALSE)
stopifnot(all(dat$align %in% c("same", "flip")), all(is.finite(dat$by)),
          all(is.finite(dat$byse)), all(dat$byse > 0), all(dat$bxse > 0))
dat$palindromic <- as.logical(dat$palindromic)
dat$near_half <- as.logical(dat$near_half)
stopifnot(!anyNA(dat$palindromic), !anyNA(dat$near_half))
pkg <- requireNamespace("MendelianRandomization", quietly=TRUE)
if (!pkg && !"--base-only" %in% commandArgs(trailingOnly=TRUE)) {
    stop("Install MendelianRandomization or request --base-only for the independent formula.")
}
if ("--base-only" %in% commandArgs(trailingOnly=TRUE)) pkg <- FALSE
versions <- c(R.version.string, if (pkg) paste("MendelianRandomization", as.character(packageVersion("MendelianRandomization"))) else "base R only")
message(paste(versions,collapse="\n"))
bp <- c("DBP","SBP","PP")

fit <- function(d, binary=TRUE) {
    n <- nrow(d)
    stopifnot(n>0, length(unique(d$exposure))==1L, !anyDuplicated(d$rsid))
    unit <- if (d$exposure[1]=="WMH") 1 else 10
    x <- d$bx/unit
    y <- d$by
    w <- 1/d$byse^2
    theta <- sum(x*y*w)/sum(x^2*w)
    q <- sum(w*(y-theta*x)^2)
    se <- sqrt((if (n>1) max(1, q/(n-1)) else 1) / sum(x^2*w))
    if (pkg && n>1) {
        input <- MendelianRandomization::mr_input(bx=x, bxse=d$bxse/unit, by=y, byse=d$byse)
        check <- MendelianRandomization::mr_ivw(input, model="random")
        stopifnot(abs(theta-check@Estimate) < 1e-10, abs(se-check@StdError) < 1e-10)
    }
    lo <- theta - qnorm(.975)*se
    hi <- theta + qnorm(.975)*se
    data.frame(n=n, method=if (n>1) "IVW" else "Wald", beta=theta, se=se,
      lo=lo, hi=hi, p=2*pnorm(-abs(theta/se)),
      OR=if (binary) exp(theta) else NA_real_, OR_lo=if (binary) exp(lo) else NA_real_,
      OR_hi=if (binary) exp(hi) else NA_real_,
      Q=if (n>1) q else NA_real_, Q_p=if (n>1) pchisq(q,n-1,lower.tail=FALSE) else NA_real_,
      mean_F=mean((d$bx/d$bxse)^2), min_F=min((d$bx/d$bxse)^2))
}

paths <- function(d) {
    first <- do.call(rbind, lapply(bp,function(x) {
        g <- d[d$role=="first_step" & d$exposure==x,]
        cbind(exposure=x, outcome="WMH",fit(g,FALSE))
    }))
    final <- do.call(rbind,lapply(c("R13","R12"), function(ep) {
        do.call(rbind,lapply(c(bp,"WMH"),function(x) {
            g <- d[d$role=="twostep" & d$exposure==x & d$source==ep,]
            cbind(exposure=x,outcome=ep,fit(g))
        }))
    }))
    rbind(first,final)
}

products <- function(p, ndraw=20000L) {
    # Same seed and alternating a,b draws as in the November code for R13 DBP/SBP.
    # R12 and PP added after these two calculations. Normal draws are independent.
    set.seed(13)
    rows <- list()
    for (ep in c("R13","R12")) {
        b <- p[p$outcome==ep & p$exposure=="WMH",]
        for (x in bp) {
            a <- p[p$outcome=="WMH" & p$exposure==x,]
            total <- p[p$outcome==ep & p$exposure==x,]
            stopifnot(nrow(a)==1,nrow(b)==1,nrow(total)==1)
            ind <- a$beta*b$beta
            se0 <- sqrt((a$beta*b$se)^2 + (b$beta*a$se)^2)
            se1 <- abs(a$beta*b$se + b$beta*a$se)
            # Undefined for PP because the total is close to zero. Delta ratio
            # intervals assume Cov(indirect,total)=0 and are descriptive only.
            prop <- if (x=="PP") NA_real_ else ind/total$beta
            sp <- sqrt((se0/total$beta)^2 + (prop*total$se/total$beta)^2)
            draws <- matrix(rnorm(2L*ndraw, c(a$beta,b$beta), c(a$se,b$se)), nrow=2)
            ci <- exp(quantile(draws[1,]*draws[2,], c(.025,.975), names=FALSE))
            rows[[length(rows)+1L]] <- data.frame(
                exposure=x, outcome=ep, a_n=a$n, a_beta=a$beta, a_se=a$se,
                b_n=b$n, b_logOR=b$beta, b_se=b$se, b_OR=b$OR, b_lo=b$OR_lo, b_hi=b$OR_hi, b_p=b$p,
                indirect_logOR=ind, indirect_se=se0,
                indirect_OR=exp(ind), indirect_lo=exp(ind-1.96*se0), indirect_hi=exp(ind+1.96*se0),
                indirect_p=2*pnorm(-abs(ind/se0)), rho1_lo=exp(ind-1.96*se1), rho1_hi=exp(ind+1.96*se1),
                boot_lo=ci[1], boot_hi=ci[2], n_draw=ndraw,
                total_n=total$n, total_OR=total$OR, total_lo=total$OR_lo, total_hi=total$OR_hi, total_p=total$p,
                proportion=prop, proportion_lo=prop-1.96*sp, proportion_hi=prop+1.96*sp)
        }
    }
    do.call(rbind,rows)
}

base <- dat[dat$role!="drug",]
primary <- paths(base)
stopifnot(identical(primary$n,c(454L,449L,403L,446L,441L,397L,16L,446L,441L,397L,16L)))
calc <- products(primary)
# Check the R12 primary effects from the frozen August run.
locked <- read.delim(file.path(root, "analysis_history", "20260830_twostep_bp_wmh_vad_apoe_excl",
    "results", "product_of_coefficients.tsv"))
anchor <- locked[locked$outcome=="VaD" & locked$a_iv_set=="apoe_excluded" & locked$b_iv_set=="apoe_excluded",]
for (x in c("DBP","SBP")) {
    saved <- anchor[anchor$exposure==x,]
    current <- calc[calc$outcome=="R12" & calc$exposure==x,]
    stopifnot(nrow(saved)==1L)
    for (k in c("a_beta","a_se","b_logOR","b_se","indirect_OR","total_OR")) {
        stopifnot(abs(saved[[k]]-current[[k]]) < 1e-10)
    }
}

# Same exclusion applied to both IVW steps and to BP totals.
sets <- list(no_palindromes=base[!base$palindromic,],
             exploratory_EAF_screen=base[!base$near_half & base$eaf_gap<=.10,])
est <- lapply(sets,paths)
sensitivity <- do.call(rbind, lapply(names(est), function(k) cbind(scenario=k, products(est[[k]]))))
sensitivity_ivw <- do.call(rbind, lapply(names(est), function(k) cbind(scenario=k, est[[k]])))

# Historical exploratory cis analyses only. WMH is continuous, so report
# beta, not an exponentiated odds ratio, for this outcome.
drug <- dat[dat$role=="drug",]
dr <- list()
for (gene in unique(drug$gene)) {
    for (ep in c("WMH","R12","R13")) {
        g <- drug[drug$gene==gene & drug$source==ep,]
        for (i in seq_len(nrow(g))) {
            dr[[length(dr)+1L]] <- cbind(gene=gene,source=ep,rsid=g$rsid[i],
                level="Wald", fit(g[i,],ep!="WMH"))
        }
        combined <- fit(g,ep!="WMH")
        dr[[length(dr)+1L]] <- cbind(gene=gene,source=ep,rsid="combined",level=combined$method,combined)
    }
}
drug_out <- do.call(rbind,dr)
save_tsv <- function(x,name) write.table(x,file.path(out_dir,paste0(name,".tsv")),
    sep="\t",quote=FALSE,row.names=FALSE,na="NA",fileEncoding="UTF-8")
save_tsv(primary[primary$outcome!="WMH",],"r13_ivw")
save_tsv(primary[primary$outcome=="WMH",],"bp_wmh_ivw")
save_tsv(calc[calc$outcome=="R13",],"r13_products")
save_tsv(calc[calc$outcome=="R12",],"r12_products")
save_tsv(sensitivity,"sensitivity_products")
save_tsv(sensitivity_ivw,"sensitivity_ivw")
save_tsv(drug_out,"drug_target_mr")
save_tsv(dat[dat$source=="R13" & dat$role=="twostep" & !dat$align %in% c("same","flip"),],"r13_unmatched")
writeLines(c(versions, "Normal bootstrap: 20,000 draws, seed 13, R13 then R12, DBP/SBP/PP in each release",
             "Exposure units: 10 mm Hg, one input WMH unit. Marginal product. Cov(a,b)=Cov(indirect,total)=0."),
           file.path(out_dir,"run_info.txt"))
print(primary[,c("exposure","outcome","n","beta","se","OR","OR_lo","OR_hi","p","Q","Q_p")],digits=5)
print(calc[,c("exposure","outcome","indirect_OR","indirect_lo","indirect_hi","indirect_p",
             "boot_lo","boot_hi","rho1_lo","rho1_hi","proportion","proportion_lo","proportion_hi")],digits=6)
