# Run in this folder. Independent Nelder-Mead Qhet fits and paired jackknife.
# The original single-pressure step 1 uses the deposited IVW replicates.
p <- "../20261215_bp_wmh_mvmr/results"
raw <- function(f) read.delim(file.path(p,paste0(f,".tsv")),check.names=FALSE)
pick <- function(d) subset(d,grid=="full" & method=="Qhet" & rho==0 & r_BP==0)
orig <- pick(raw("models"))
del <- pick(raw("chromosome_jackknife"))
bp <- merge(raw("aligned"),subset(raw("bp_only_selection"),as.logical(keep)),
            by=c("source","rsid"))
mat <- subset(raw("matrices"),grid=="full")
est <- read.delim("results/intercepts.tsv")
py <- read.delim("results/indirect.tsv")
jk <- read.delim("results/jackknife.tsv")
stopifnot(nrow(bp)==479,nrow(py)==16,nrow(jk)==352)
corr <- function(s,ep){
  keys <- c("DBP","SBP","WMH",ep)
  r <- diag(4)
  dimnames(r) <- list(keys,keys)
  for(i in which(est$x %in% keys & est$y %in% keys)){
    x <- est$x[i]
    y <- est$y[i]
    v <- if(s=="LDSC") est$cross_intercept[i]/sqrt(est$int_x[i]*est$int_y[i]) else
      if(x=="DBP" && y=="SBP") 0.5 else 0
    r[x,y] <- r[y,x] <- v
  }
  r
}
fit <- function(d,xx,yy,R){
  traits <- c(xx,yy)
  x <- as.matrix(d[,xx])
  y <- d[[yy]]
  ss <- as.matrix(d[,paste0("s",traits)])
  C <- R[traits,traits]
  df <- nrow(d)-length(xx)
  w <- lm.wfit(x,y,1/d[[paste0("s",yy)]]^2)$coefficients
  obj <- function(b,v){
    z <- t(t(ss)*c(-b,1))
    sum((y-drop(x%*%b))^2/(v+rowSums((z%*%C)*z)))
  }
  opt <- function(v,start=w) optim(start,obj,v=v,method="Nelder-Mead",
                                  control=list(reltol=2e-14,maxit=2000))
  q <- opt(0)
  tau <- if(q$value<=df) 0 else uniroot(function(v)opt(v,q$par)$value-df,c(0,.1),tol=1e-14)$root
  result <- opt(tau,rep(0,length(xx)))
  stopifnot(result$convergence==0,tau==0 || abs(result$value-df)<1e-5)
  result$par
}
out <- list()
for(s in c("original","LDSC")){
 for(ep in c("R13","R12")){
  r <- corr(s,ep)
  for(m in c("DBP","SBP","DBP+SBP")){
   traits <- strsplit(m,"+",fixed=TRUE)[[1]]
   a <- matrix(nrow=23,ncol=length(traits))
   if(length(traits)==1){
    u <- subset(del,release==ep & model==m)
    a[,1] <- c(subset(orig,release==ep & model==m)$a,u$a[order(u$omitted)])
   }
   b <- numeric(23)
   for(i in 0:22){
    if(length(traits)==2) a[i+1,] <- fit(subset(bp,chr!=i),traits,"WMH",r)
    b[i+1] <- tail(fit(subset(mat,model==m & chr!=i),c(traits,"WMH"),ep,r),1)
   }
   for(k in seq_along(traits)){
    t1 <- traits[k]
    q <- subset(py,scenario==s & release==ep & model==m & trait==t1)
    j <- subset(jk,scenario==s & release==ep & model==m & trait==t1)
    j <- j[order(j$omitted),]
    stopifnot(nrow(q)==1,nrow(j)==22)
    max_delta <- max(abs(a[,k]-c(q$step1,j$step1)),abs(b-c(q$step2,j$step2)))
    z <- a[,k]*b
    limits <- exp(z[1]+c(0,-1,1)*qt(.975,21)*sd(z[-1])*21/sqrt(22))
    err <- max(abs(limits-c(q$indirect_OR,q$indirect_OR_lo,q$indirect_OR_hi)))
    stopifnot(max_delta<1e-5,err<1e-5)
    out[[length(out)+1]] <- data.frame(scenario=s,release=ep,model=m,trait=t1,
         OR=limits[1],lower=limits[2],upper=limits[3],max_coef_delta=max_delta,max_OR_delta=err)
   }
  }
 }
}
res <- do.call(rbind,out)
print(res)
write.table(res,"results/R_check.tsv",quote=FALSE,sep="\t",row.names=FALSE)
