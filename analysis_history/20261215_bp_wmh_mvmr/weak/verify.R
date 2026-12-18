# Independent numerical validation in base R. Use Rscript --vanilla verify.R.
# For each fixed tau^2, minimize Q directly with R's numerical optimization,
# then find additive heterogeneity variance by scalar profile root-finding.
file <- sub("^--file=", "",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
here <- dirname(normalizePath(file))
root <- normalizePath(file.path(here, "../../.."))
audit <- file.path(root,"manuscript_review_20261215")
tab <- function(...) read.delim(file.path(...),stringsAsFactors=FALSE,check.names=FALSE)
expected <- tab(here, "summary.tsv")
fg <- tab(audit,"allele_check.tsv")
sets <- tab(audit,"strength_sets.tsv")
jack <- tab(here,"leave_one.tsv")
out <- list()
for (trait in c("DBP","SBP")) {
    m <- tab(root,"analysis_history/20261027_if_upgrade_checks/results",
             paste0("mvmr_snps_",trait,"_WMH_VaD.tsv"))
    m$trait <- sub("_iv$","",m$source)
    for(ep in c("R12","R13")){
        f <- merge(m,fg[fg$endpoint==ep,],by=c("rsid","trait"))
        stopifnot(nrow(f)==nrow(m),all(f$ea==f$effect),all(f$oa==f$other))
        ex <- expected[expected$bp==trait & expected$release==ep,]
        jk <- jack[jack$bp==trait & jack$release==ep,]
        for (i in seq_len(nrow(ex))) {
            t <- ex[i,]
            sub <- sets[sets$BP==trait & sets$grid==t$grid,]
            d <- f[f$rsid %in% sub$rsid,]
            stopifnot(nrow(d)==t$n)
            obj <- function(b,tau2){
                r <- d$aligned_beta - d$bx_bp10*b[1] - d$bx_wmh*b[2]
                s1 <- d$bxse_bp10*b[1]
                s2 <- d$bxse_wmh*b[2]
                sum(r*r / (d$raw_se^2+s1*s1+s2*s2+2*t$rho*s1*s2+tau2))
            }
            # Independent of Python's IVW initialization and analytic gradients.
            opt <- function(h) optim(c(0,0),obj,tau2=h,method="Nelder-Mead",
                                     control=list(reltol=1e-14,maxit=1000))
            target <- t$n-2
            profile <- function(h) opt(h)$value-target
            tau2 <- if (t$method=="Qhet" && profile(0)>0) {
                uniroot(profile,c(0,1),tol=1e-14)$root
            } else 0
            theta <- opt(tau2)
            loo <- jk[jk$grid==t$grid & jk$rho==t$rho & jk$method==t$method,]
            stopifnot(theta$convergence==0, nrow(loo)==t$n, setequal(loo$rsid,d$rsid))
            seb <- sd(loo$b)*(t$n-1)/sqrt(t$n)
            sed <- sd(loo$direct)*(t$n-1)/sqrt(t$n)
            out[[length(out)+1L]] <- data.frame(bp=trait,release=ep,grid=t$grid,rho=t$rho,
                method=t$method,b_delta=theta$par[2]-t$b,direct_delta=theta$par[1]-t$direct,
                tau2_delta=tau2-t$tau2,q_delta=theta$value-t$q,
                se_b_delta=seb-t$se_b,se_direct_delta=sed-t$se_direct)
        }
    }
}
checks <- do.call(rbind,out)
print(apply(abs(checks[,6:11]),2,max))
stopifnot(nrow(checks)==80, max(abs(checks[,6:7])) < 1e-5,
          max(abs(checks$tau2_delta)) < 1e-10, max(abs(checks$q_delta))<1e-7,
          max(abs(checks[,10:11])) < 1e-10)
write.table(checks, file.path(here,"r_checks.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
message("All ",nrow(checks)," estimates passed.")
