# Independent R refit of both stages and the 22 paired deletions by Nelder-Mead.
d=read.delim('results/matrix.tsv',check.names=FALSE)
d$first=as.logical(d$first)
d$second=as.logical(d$second)
res=read.delim('results/jackknife.tsv')
qhet=function(dat,xn,yn){
 x=as.matrix(dat[,xn])
 se=as.matrix(dat[,paste0('s',xn)])
 y=dat[[yn]]; sy=dat[[paste0('s',yn)]]
 n=nrow(x); k=ncol(x)
 w=lm.wfit(x,y,1/sy^2)$coefficients
 obj=function(b,v){
   z=t(t(se)*b)
   sum((y-drop(x%*%b))^2/(sy^2+v+rowSums(z^2)+z[,1]*z[,2]))
 }
 opt=function(v,start=w)optim(start,obj,v=v,method="Nelder-Mead",control=list(reltol=2e-14,maxit=1500))
 q=opt(0)
 h=if(q$value<=n-k)0 else uniroot(function(v)opt(v,q$par)$value-(n-k),c(0,.1),tol=1e-14)$root
 fit=opt(h,rep(0,k))
 stopifnot(fit$convergence==0,h==0 || abs(fit$value-(n-k))<1e-6)
 fit$par
}
out=list()
for (j in 0:22){
 a=qhet(d[d$first & d$chr!=j,],c("MAP","PP"),"WMH")
 for (co in c("R13","UKB")){
  b=qhet(d[d$second & !is.na(d[[co]]) & d$chr!=j,],c("MAP","PP","WMH"),co)
  out[[length(out)+1]]=data.frame(cohort=co,omitted=j,a_MAP=a[1],a_PP=a[2],b=b[3],indirect_MAP=exp(a[1]*b[3]),indirect_PP=exp(a[2]*b[3]))
 }
}
rr=do.call(rbind,out)
check=merge(rr,res[res$label=='main',],by=c("cohort","omitted"),suffixes=c(".R",".py"))
stopifnot(nrow(check)==46)
for (x in c('a_MAP','a_PP','b','indirect_MAP','indirect_PP')){
 delta=max(abs(check[[paste0(x,'.R')]]-check[[paste0(x,'.py')]]))
 print(c(x,delta));stopifnot(delta<1e-5)
}
write.table(check,'results/R_check.tsv',quote=FALSE,sep="\t",row.names=FALSE)
print(rr[rr$omitted==0,])
for(co in c('R13','UKB')){
 r=rr[rr$cohort==co,]
 se=sd(log(r$indirect_MAP[-1]))*21/sqrt(22)
 est=log(r$indirect_MAP[1])
 print(c(co, exp(est+c(-1,1)*qt(.975,21)*se),2*pt(-abs(est/se),21)))
}
