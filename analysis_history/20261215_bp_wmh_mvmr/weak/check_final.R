# Validate the new joint-pruning matrices in base R, independently of Python.
# Every Q and Qhet estimate is obtained with derivative-free optimization.
file <- sub("^--file=", "",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
here <- dirname(normalizePath(file))
src <- file.path(here, "..", "results")
load_tsv <- function(name) read.delim(file.path(src,name), stringsAsFactors=FALSE,
                                      check.names=FALSE)
mat <- load_tsv("matrices.tsv")
ld <- load_tsv("ld.tsv")
out <- list()
grids <- unique(mat$grid)
for (gridname in grids) for (modelname in c("DBP","SBP","DBP+SBP")) {
    d <- mat[mat$grid==gridname & mat$model==modelname,]
    stopifnot(nrow(d)>0, !anyDuplicated(d$rsid))
    pairs <- ld[ld$snp1 %in% d$rsid & ld$snp2 %in% d$rsid,]
    stopifnot(!any(pairs$r2>=.001))
    names_x <- c(strsplit(modelname,"+",fixed=TRUE)[[1]],"WMH")
    x <- as.matrix(d[,names_x])
    sx <- as.matrix(d[,paste0("s",names_x)])
    k <- ncol(x)
    df <- nrow(x)-k
    profiles <- data.frame(rho=c(0,.045),rb=if(k==3) .5 else 0)
    if(gridname=="full") {
        extra <- if(k==3) data.frame(rho=0,rb=c(0,.75)) else
                data.frame(rho=if(modelname=="DBP") .138 else .042,rb=0)
        profiles <- rbind(profiles,extra)
    }
    for (ep in c("R12","R13")) for (i in seq_len(nrow(profiles))) {
        rho <- profiles$rho[i]
        rb <- profiles$rb[i]
        y <- d[[ep]]
        sy <- d[[paste0("s",ep)]]
        cors <- matrix(rho,k,k)
        if (k==3) cors[1,2] <- cors[2,1] <- rb
        diag(cors) <- 1
        stopifnot(min(eigen(cors, symmetric=TRUE,only.values=TRUE)$values)>0)
        ivw <- lm.wfit(x,y,1/sy^2)$coefficients
        objective <- function(b,tau2) {
            diff <- y - as.vector(x %*% b)
            err <- t(t(sx)*b)
            vy <- sy^2 + tau2 + rowSums((err %*% cors)*err)
            sum(diff^2/vy)
        }
        opt <- function(h,start=rep(0,k)) {
            optim(start,objective,tau2=h,method="Nelder-Mead",
                  control=list(reltol=2e-14,maxit=1600))
        }
        q0 <- opt(0)
        target <- function(h) opt(h,start=q0$par)$value - df
        h <- if(q0$value>df) uniroot(target,c(0,.1),tol=1e-14)$root else 0
        for (methodname in c("Q","Qhet")) {
            tau2 <- if(methodname=="Q") 0 else h
            fit <- if(tau2==0) q0 else opt(tau2)
            other <- opt(tau2,start=ivw)
            stopifnot(fit$convergence==0,other$convergence==0,
                      abs(fit$value-other$value)<1e-7,
                      max(abs(fit$par-other$par))<2e-5,
                      tau2==0 || abs(fit$value-df)<1e-6)
            names(fit$par) <- names_x
            out[[length(out)+1]] <- data.frame(model=modelname,release=ep,grid=gridname,
                n=nrow(d),rho_bp_wmh=rho,rho_bp_bp=if(k==3) rb else NA,
                method=methodname,Q=fit$value,Q_df=df,
                p_het=if(methodname=="Q") pchisq(fit$value,df,lower.tail=FALSE) else NA,
                tau2=tau2,DBP=unname(fit$par["DBP"]),SBP=unname(fit$par["SBP"]),
                WMH=unname(fit$par["WMH"]),OR_WMH=unname(exp(fit$par["WMH"])),
                from_ivw_max_delta=max(abs(fit$par-other$par)))
        }
    }
}
checks <- do.call(rbind,out)
write.table(checks, file.path(here,"final_r_fits.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
print(checks[checks$grid=="full" & checks$rho_bp_wmh==0 &
             (is.na(checks$rho_bp_bp) | checks$rho_bp_bp==.5),],digits=6)
message(nrow(checks)," joint-LD fits validated in R")
if (file.exists(file.path(src,"models.tsv"))) {
    target <- load_tsv("models.tsv")
    target <- target[target$method %in% c("Q","Qhet"),]
    checks$rho <- checks$rho_bp_wmh
    checks$r_BP <- ifelse(is.na(checks$rho_bp_bp),0,checks$rho_bp_bp)
    cmp <- merge(target,checks,by=c("model","grid","release","rho","r_BP","method"))
    stopifnot(nrow(cmp)==nrow(target),all(cmp$n.x==cmp$n.y))
    cmp$dbp_delta <- cmp$DBP-log(cmp$direct_DBP)
    cmp$sbp_delta <- cmp$SBP-log(cmp$direct_SBP)
    cmp$wmh_delta <- cmp$WMH-log(cmp$WMH_OR)
    cmp$Q_delta <- cmp$Q-cmp$Qstat
    cmp$tau2_delta <- cmp$tau2.y-cmp$tau2.x
    stopifnot(max(abs(cmp$dbp_delta),na.rm=TRUE)<1e-5, max(abs(cmp$sbp_delta),na.rm=TRUE)<1e-5,
              max(abs(cmp$wmh_delta))<1e-5, max(abs(cmp$Q_delta))<1e-6,
              max(abs(cmp$tau2_delta))<1e-10)
    keep <- cmp[,c("model","grid","release","rho","r_BP","method",
                   "dbp_delta","sbp_delta","wmh_delta","Q_delta","tau2_delta")]
    write.table(keep,file.path(here,"final_validation.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
    print(apply(abs(keep[,7:11]),2,max,na.rm=TRUE))
    message(nrow(keep)," corresponding Python model estimates independently validated.")
}
