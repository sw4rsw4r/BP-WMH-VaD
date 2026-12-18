# Independently evaluate profile minima at the endpoints and null in R.
file <- sub("^--file=", "",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
here <- dirname(normalizePath(file))
d <- read.delim(file.path(here,"..","results","matrices.tsv"),stringsAsFactors=FALSE)
ar <- read.delim(file.path(here,"ar_projection.tsv"),stringsAsFactors=FALSE)
out <- lapply(seq_len(nrow(ar)),function(i){
    row <- ar[i,]
    s <- d[d$model==row$model & d$grid=="full",]
    terms <- strsplit(row$model,"+",fixed=TRUE)[[1]]
    x <- as.matrix(s[,terms,drop=FALSE])
    sx <- as.matrix(s[,paste0("s",terms),drop=FALSE])
    y <- s[[row$release]]
    sy <- s[[paste0("s",row$release)]]
    n <- nrow(s)
    k <- ncol(x)
    stopifnot(n==row$n)
    profile <- function(b) {
        obj <- function(a) {
            diff <- y - as.vector(x %*% a) - b*s$WMH
            bp <- t(t(sx)*a)
            wmh <- b*s$sWMH
            v <- sy^2 + rowSums(bp^2) + wmh^2 + 2*row$rho_bp_wmh*rowSums(bp)*wmh
            if (k==2) v <- v + 2*row$rho_bp_bp*bp[,1]*bp[,2]
            sum(diff^2/v)
        }
        if(k==1) return(optimize(obj,c(-4,4),tol=1e-11)$objective)
        optim(rep(0,k),obj,method="Nelder-Mead",
              control=list(reltol=1e-14,maxit=1000))$value
    }
    null <- profile(0)
    critical <- qchisq(.95,n)
    data.frame(model=row$model,release=row$release,rho_bp_wmh=row$rho_bp_wmh,
               q0_delta=null-row$q0,lower_delta=profile(row$log_lo)-critical,
               upper_delta=profile(row$log_hi)-critical,
               p_delta=pchisq(null,n,lower.tail=FALSE)-row$p_projected)
})
out <- do.call(rbind,out)
print(apply(abs(out[,4:7]),2,max))
stopifnot(max(abs(out[,4:7]))<1e-6)
write.table(out,file.path(here,"ar_validation.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
