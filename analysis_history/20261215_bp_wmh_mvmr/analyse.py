"""BP-adjusted WMH models and joint uncertainty for the two-step product.

All sets fixed before deletion. For a and total c, maintain the manuscript sets
for each BP, except the symmetric exclusions indicated in the output table.
Use only the joint model's WMH term as b. In the triple model no univariable
a is combined with a jointly conditioned b to estimate BP-specific mediation.
"""
from prepare import *
from weak.qfit import fit
from scipy.optimize import least_squares, brentq
from scipy.stats import t, chi2
from math import exp
import platform, scipy

def multq(x,sx,y,sy,cor,start):
    """Generalized Q and overdispersion-adjusted Q for the three-trait test."""
    def calc(theta,tau):
        z=sx*theta
        v=sy**2+tau+((z@cor)*z).sum(axis=1)
        r=y-x@theta
        jac=-(x+(z@cor)*sx*(r/v)[:,None])/np.sqrt(v[:,None])
        return r/np.sqrt(v),jac
    def profile(tau):
        res=least_squares(lambda p: calc(p,tau)[0],start,jac=lambda p:calc(p,tau)[1],
                          gtol=1e-11,ftol=1e-13,xtol=1e-13,max_nfev=300)
        if not res.success or res.optimality>.002: raise ValueError(res.message,res.optimality)
        return res.x,2*res.cost
    theta,q=profile(0.)
    target=len(y)-x.shape[1]
    if q<=target:return theta,theta,0.
    tau=brentq(lambda v:profile(v)[1]-target,0.,np.sum((y-x@start)**2)/target,xtol=1e-14)
    return theta,profile(tau)[0],tau

def coefficients(x,sx,y,sy,cor):
    u=x/sy[:,None]
    iv=np.linalg.lstsq(u,y/sy,rcond=None)[0]
    if x.shape[1]==2:
        q,qh=fit(x,sx,y,sy,cor[0,1])
        return np.stack([iv,q[:2],qh[:2]]),qh[2]
    q,qh,tau=multq(x,sx,y,sy,cor,iv)
    return np.stack([iv,q,qh]),tau

def condf(x,sx,cor):
    f=[]
    for i in range(x.shape[1]):
        rest=np.delete(x,i,axis=1)
        slope=np.linalg.lstsq(rest,x[:,i],rcond=None)[0]
        w=np.insert(-slope,i,1.)
        v=sx*w
        f.append(sum((x@w)**2/((v@cor)*v).sum(axis=1))/(len(x)-len(w)+1))
    return f

def bp_inputs(t,ep,grid,tab,sites):
    vals=[]
    for target in ['WMH',ep]:
        d=tab[(tab.exposure==t)&(tab.source==target)&tab.role.isin(['first_step','twostep'])].copy()
        if grid=='nonpal': d=d[~d.palindromic]
        if grid in ('screened','no17q'):
            iv=pd.read_table(DATA/f'RData/{t}_gwas_ivs.tsv')
            d=d.merge(iv[['chrom','position','pos_hg19']],on=['chrom','position'],validate='1:1')
            if grid=='no17q': d=d[~((d.chrom==17)&d.pos_hg19.between(43000000,46000000))]
            else:
                for site in sites.itertuples():
                    d=d[~((d.chrom==site.chrom_hg19)&((d.pos_hg19-site.pos_hg19).abs()<=10_000_000))]
        x=d.bx.to_numpy()/10
        y=d.by.to_numpy()
        wt=d.byse.to_numpy()**-2
        def calc(keep):
            return (x[keep]*y[keep]*wt[keep]).sum()/(x[keep]**2*wt[keep]).sum()
        vals.append((len(d),np.array([calc(d.chrom.to_numpy()!=ch) for ch in range(23)])))
    return vals

def ci(row,name,est,reps,linear=False):
    """Joint delete-one-autosome pseudo-sample standard error, t(21)."""
    se=np.std(reps,ddof=0)*np.sqrt(21)
    span=t.ppf(.975,21)*se
    trans=(lambda x:x) if linear else exp
    row.update({name:trans(est),name+'_lo':trans(est-span),name+'_hi':trans(est+span),
                name+'_se':se,name+'_p':2*t.sf(abs(est/se),21) if se>0 else np.nan})

def run():
    tab=pd.read_table(HIST/'20261112_claude_if_checks/results/lookup_harmonized.tsv')
    sites=pd.read_table(OUT/'bp_loci.tsv')
    dat=pd.read_table(OUT/'matrices.tsv')
    plots=[]; deletions=[]
    for (model,grid),d in dat.groupby(['model','grid'],sort=False):
        bp=model.split('+')
        traits=bp+['WMH']
        x=d[traits].to_numpy()
        sx=d[['s'+z for z in traits]].to_numpy()
        ch=d.chr.to_numpy()
        for ep in ['R12','R13']:
            y=d[ep].to_numpy()
            sy=d['s'+ep].to_numpy()
            if len(bp)==1:
                (na,a),(nc,c)=bp_inputs(model,ep,grid,tab,sites)
                if grid=='full':assert (na,nc)==({'DBP':(454,446),'SBP':(449,441)}[model])
            if len(bp)==1:
                rho_cases=[(0.,0.),(.045,0.)] + ([(.138 if model=='DBP' else .042,0.)] if grid=='full' else [])
            else:
                rho_cases=[(0.,.5),(.045,.5)]+([(0.,0.),(0.,.75)] if grid=='full' else [])
            for rho,rb in rho_cases:
                corr=np.full((len(traits),len(traits)),rho)
                np.fill_diagonal(corr,1.)
                if len(bp)==2:corr[0,1]=corr[1,0]=rb
                assert np.linalg.eigvalsh(corr).min()>0
                fs=condf(x,sx,corr)
                delete=[]
                for omit in range(23):
                    idx=ch!=omit
                    betas,tau=coefficients(x[idx],sx[idx],y[idx],sy[idx],corr)
                    if omit==0: tau0=tau
                    delete.append(betas)
                delete=np.array(delete)
                for i,meth in enumerate(['IVW','Q','Qhet']):
                    th=delete[:,i,:]
                    b=th[:,-1]
                    g=sx*th[0]
                    q=np.sum((y-x@th[0])**2/(sy**2+(0 if meth=='IVW' else ((g@corr)*g).sum(axis=1))+(tau0 if meth=='Qhet' else 0)))
                    key=dict(model=model,release=ep,grid=grid,method=meth,rho=rho,r_BP=rb)
                    row=dict(**key,n=len(d),n_wmh=(d.source=='WMH').sum(),n_chr=len(set(ch)),F_WMH=fs[-1],
                             tau2=tau0 if meth=='Qhet' else 0.,Qstat=q,
                             Q_p=chi2.sf(q,len(d)-len(traits)) if meth!='Qhet' else np.nan)
                    ci(row,'WMH_OR',b[0],b[1:])
                    for j,name in enumerate(bp):
                        row['F_'+name]=fs[j]
                        ci(row,'direct_'+name,th[0,j],th[1:,j])
                    if len(bp)==1:
                        row.update(n_a=na,n_total=nc,a=a[0],total_OR=exp(c[0]),
                                   corr_ab=np.corrcoef(a[1:],b[1:])[0,1])
                        product=a*b
                        ci(row,'indirect_OR',product[0],product[1:])
                        # Use a delta interval, preserving the covariance of a,b,c.
                        # A descriptive ratio of log coefficients only.
                        if model=='DBP':
                            linear=product[0]/c[0]+(product-product[0])/c[0]-(c-c[0])*product[0]/c[0]**2
                            ci(row,'log_share',linear[0],linear[1:],True)
                            del row['log_share_p']
                        difference=c-th[:,0]
                        ci(row,'difference_OR',difference[0],difference[1:])
                    for k in range(1,23):
                        z=dict(**key,omitted=k,b=b[k],direct_first=th[k,0])
                        if len(bp)==1:z.update(a=a[k],c=c[k],indirect_OR=exp(a[k]*b[k]))
                        else:z.update(direct_second=th[k,1])
                        deletions.append(z)
                    plots.append(row)
    df=pd.DataFrame(plots)
    df.to_csv(OUT/'models.tsv',sep='\t',index=False)
    pd.DataFrame(deletions).to_csv(OUT/'chromosome_jackknife.tsv',sep='\t',index=False)
    central=df[(df.rho==0)&(df.r_BP==np.where(df.model=='DBP+SBP',.5,0.))&(df.method=='Qhet')]
    central.to_csv(OUT/'adjusted.tsv',sep='\t',index=False)
    assert len(central)==48
    print(central[['model','release','grid','n','F_WMH','WMH_OR','WMH_OR_lo','WMH_OR_hi','indirect_OR','indirect_OR_lo','indirect_OR_hi']].round(4).to_string(index=False))
    (OUT/'environment.txt').write_text(f'Python {platform.python_version()}\nnumpy {np.__version__}\npandas {pd.__version__}\nscipy {scipy.__version__}\n')

if __name__=='__main__':run()
