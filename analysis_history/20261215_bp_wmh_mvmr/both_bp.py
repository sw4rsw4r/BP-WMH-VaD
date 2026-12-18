"""Exploratory component-specific products, conditional on the other BP.
First stage: separately LD-prune the BP union without selecting on WMH. Fit
DBP and SBP jointly on WMH. Second: all three jointly on VaD. Uncertainty is
paired across stages, using the same 22 chromosome deletions in both models.
"""
from analyse import *
from design import choose

def first(x,sx,y,sy,rb,rw):
    c=np.array([[1.,rb],[rb,1.]])
    # Include potential covariance between BP association errors and WMH
    # association errors. Var(y - x b)=sy^2+b'Vx b - 2 b'Cov(x,y).
    cov_xy=rw*sx*sy[:,None]
    def residual(b,tau):
        u=sx*b
        v=sy**2+tau+np.sum((u@c)*u,axis=1)-2*cov_xy@b
        r=y-x@b
        return r/np.sqrt(v),-(x+((u@c)*sx-cov_xy)*(r/v)[:,None])/np.sqrt(v[:,None])
    start=np.linalg.lstsq(x/sy[:,None],y/sy,rcond=None)[0]
    def minim(tau):
        m=least_squares(lambda b:residual(b,tau)[0],start,jac=lambda b:residual(b,tau)[1],
                        gtol=1e-11,ftol=1e-13,xtol=1e-13,max_nfev=300)
        assert m.success and m.optimality<.002
        return m.x,2*m.cost-(len(y)-2)
    b0,r=minim(0.)
    tau=0. if r<=0 else brentq(lambda v:minim(v)[1],0.,sum((y-x@start)**2)/(len(y)-2),xtol=1e-15)
    return minim(tau)[0],tau

def run():
    alliv=pd.read_table(OUT/'aligned.tsv')
    bp=alliv[alliv.source!='WMH'].copy()
    ld=pd.read_table(OUT/'ld.tsv')
    base,selection=choose(bp,ld,list(BP))
    selection.to_csv(OUT/'bp_only_selection.tsv',sep='\t',index=False)
    trip=pd.read_table(OUT/'matrices.tsv')
    trip=trip[(trip.model=='DBP+SBP')&(trip.grid=='full')]
    results=[]
    for design,d in [('bp_union',base),('bp_in_joint',trip[trip.source!='WMH'])]:
        x=d[['DBP','SBP']].to_numpy()
        sx=d[['sDBP','sSBP']].to_numpy()
        y=d.WMH.to_numpy()
        sy=d.sWMH.to_numpy()
        for rb,rw in [(.5,0.),(.5,.045),(.75,0.),(.0,.0)]:
            corr=np.array([[1.,rb],[rb,1.]])
            fs=condf(x,sx,corr)
            coeff=[]
            for omit in range(23):
                idx=d.chr.to_numpy()!=omit
                aa,tau=first(x[idx],sx[idx],y[idx],sy[idx],rb,rw)
                if omit==0 and rw==0:
                    ref=fit(x,sx,y,sy,rb)[1,:2]
                    assert np.max(np.abs(aa-ref))<1e-5
                coeff.append(aa)
            coeff=np.array(coeff)
            for ep in ['R12','R13']:
                bx=trip[['DBP','SBP','WMH']].to_numpy()
                se=trip[['sDBP','sSBP','sWMH']].to_numpy()
                by=trip[ep].to_numpy()
                sy2=trip['s'+ep].to_numpy()
                c3=np.array([[1.,rb,rw],[rb,1.,rw],[rw,rw,1.]])
                bs=[]
                for omit in range(23):
                    idx=trip.chr.to_numpy()!=omit
                    bs.append(coefficients(bx[idx],se[idx],by[idx],sy2[idx],c3)[0][2,2])
                b=np.array(bs)
                for j,t1 in enumerate(BP):
                    a=coeff[:,j]
                    row=dict(design=design,release=ep,trait=t1,n_a=len(x),n_b=len(trip),rho_bp_bp=rb,
                             rho_bp_wmh=rw,F_bp_a=fs[j],b=b[0])
                    ci(row,'a',a[0],a[1:],True)
                    ci(row,'product_OR',a[0]*b[0],a[1:]*b[1:])
                    results.append(row)
    out=pd.DataFrame(results)
    print(out[(out.rho_bp_bp==.5)&(out.rho_bp_wmh==0)].round(5).to_string(index=False))
    out.to_csv(OUT/'both_bp.tsv',sep='\t',index=False)

if __name__=='__main__':run()
