"""2-step Qhet using de novo Pan UKB MAP + PP instruments. Units 10 mmHg.
Primary mirrors the previous BP model's error correlations. The exploratory
sensitivity grid is fixed across both cohorts; inference uses matched autosome
jackknife deletions with refitting. No selection using outcome effect sizes.
"""
from select_ivs import RES,HIST
import numpy as np,pandas as pd,sys
from scipy.optimize import least_squares,brentq
from scipy.stats import t
sys.path.insert(0,str(HIST/'20261215_bp_wmh_mvmr'))
from analyse import coefficients,condf
from both_bp import first
BP=['MAP','PP']
dat=pd.read_table(RES/'matrix.tsv')
def tempfit(x,sx,y,sy,r,ry):
    """Qhet, including exposure-outcome covariance in Q when specified."""
    assert np.linalg.eigvalsh(np.block([[r,ry[:,None]],[ry[None,:],np.ones((1,1))]])).min()>0
    iv=np.linalg.lstsq(x/sy[:,None],y/sy,rcond=None)[0]
    cov=sx*sy[:,None]*ry
    def calc(b,tau):
        v=sy**2+tau+np.sum(((sx*b)@r)*(sx*b),axis=1)-2*cov@b
        e=y-x@b
        return e/np.sqrt(v),-(x+(((sx*b)@r)*sx-cov)*(e/v)[:,None])/np.sqrt(v[:,None])
    df=len(x)-x.shape[1]
    def opt(tau):
        z=least_squares(lambda b:calc(b,tau)[0],iv,jac=lambda b:calc(b,tau)[1],gtol=1e-11,ftol=1e-13,xtol=1e-13,max_nfev=400)
        if not z.success or z.optimality>.005:raise ValueError((z.message,z.optimality,z.x))
        return z.x,2*z.cost-df
    q,res=opt(0.)
    var=0. if res<=0 else brentq(lambda tau:opt(tau)[1],0.,np.sum((y-x@iv)**2)/df,xtol=1e-15)
    return opt(var)[0],var,iv
def CI(row,name,vals,exponent=True):
    n=len(vals)-1
    se=np.sqrt(n-1)*np.std(vals[1:])
    bound=t.ppf(.975,n-1)*se
    point=vals[0]
    a=point+np.array([0,-1,1])*bound
    row[name],row[name+'_lo'],row[name+'_hi']=np.exp(a) if exponent else a
    row[name+'_se']=se;row[name+'_p']=2*t.sf(abs(point/se),n-1) if se else np.nan
def fitstep(d,target,names,R,ry,omits,verify=False):
    x=d[names].to_numpy(float);sx=d[['s'+key for key in names]].to_numpy(float)
    y=d[target].to_numpy(float);sy=d['s'+target].to_numpy(float)
    assert np.isfinite(x).all() and (sx>0).all() and np.isfinite(y).all() and (sy>0).all()
    cond=condf(x,sx,R);scores=[];ivs=[]
    for ch in omits:
        k=d.chr.to_numpy()!=ch
        b,v,iv=tempfit(x[k],sx[k],y[k],sy[k],R,ry)
        if verify:
            if len(names)==2:other=first(x[k],sx[k],y[k],sy[k],R[0,1],ry[0])[0]
            else:other=coefficients(x[k],sx[k],y[k],sy[k],R)[0][2]
            assert np.allclose(b,other,atol=1e-6), (b,other)
        if ch==0:tau=v
        scores.append(b);ivs.append(iv)
    return np.array(scores),cond,tau,np.array(ivs)
def correlation():
    df=pd.read_table(RES/'overlap.tsv')
    d=df[df.max_chisq==30]
    return tuple((d.r/np.sqrt(d.intercept_x*d.intercept_y)).values)
def grid():
    r,m,p=correlation()
    for label,bp,mw,pw,ybp,ywm in [
        ('main',.5,0,0,0,0),('estimated',r,m,p,0,0),
        ('no_corr',0,0,0,0,0),('rho75',.75,0,0,0,0),
        ('wmh_overlap',.5,.045,.045,0,0),
        ('outcome_pos',r,m,p,.03,.03),('outcome_neg',r,m,p,-.03,-.03),
        ('no_pal',.5,0,0,0,0),('no_chr4',.5,0,0,0,0),
        ('common_outcome',.5,0,0,0,0),('common_all',.5,0,0,0,0),
        ('top100',.5,0,0,0,0),('top200',.5,0,0,0,0),
        ('no_shared_loci',.5,0,0,0,0),('no_17q',.5,0,0,0,0),
        ('leave_strong_PP',.5,0,0,0,0),('leave_strong_MAP',.5,0,0,0,0)
    ]:
        yield label,np.array([[1.,bp,mw],[bp,1.,pw],[mw,pw,1.]]),np.array([ybp,ybp,ywm])
def select(label,rel):
    d=dat.copy()
    if label=='no_pal':d=d[~d.pal]
    if label=='no_chr4':d=d[d.chr!=4]
    if label=='no_17q':d=d[~((d.chr==17)&d.pos.between(43_000_000,46_000_000))]
    if label=='no_shared_loci':
        targets=d[d.wasWMH & (d.priority>-np.log10(5e-8))]
        for row in targets.itertuples():
            d=d[~((d.chr==row.chr)&(abs(d.pos-row.pos)<=10_000_000))]
    if label.startswith('leave_strong_'):
        col='logp_'+label.split('_')[-1]
        lead=d[d['first']][col].idxmax()
        d=d[~((d.chr==d.loc[lead,'chr'])&(abs(d.pos-d.loc[lead,'pos'])<=10_000_000))]
    a=d[d['first']].copy()
    b=d[d.second].copy()
    if label in ('top100','top200'):
        n=int(label[3:])
        a=a.nlargest(n,'priority')
        b=pd.concat([b[b.wasWMH],b[~b.wasWMH].nlargest(n,'priority')])
    b=b.dropna(subset=['R13','UKB'] if label.startswith('common') else [rel])
    if label=='common_all':a=b[~b.wasWMH]
    return a,b
def run():
    rows=[];all_reps=[];sets=[]
    cache={}
    for label,R,ry in grid():
        for rel in ['R13','UKB']:
            if rel=='R13' and label.startswith('outcome_'):continue
            a,b=select(label,rel)
            omits=[0]+sorted(set(a.chr)|set(b.chr))
            key=(tuple(a.rsid),tuple(omits),tuple(R.ravel()))
            if key not in cache:
                cache[key]=fitstep(a,'WMH',BP,R[:2,:2],R[:2,2],omits,label=='main')
            aa,fa,ta,ia=cache[key]
            ycorr=ry if rel=='UKB' else np.zeros(3)
            bb,fb,tb,ib=fitstep(b,rel,BP+['WMH'],R,ycorr,omits,label=='main')
            for index in range(2 if label=='main' else 1):
                A,B=(aa,bb) if index==0 else (ia,ib)
                tag=label if index==0 else 'IVW'
                row=dict(label=tag,cohort=rel,n_a=len(a),n_b=len(b),n_wmh=int(b.wasWMH.sum()),n_chr=len(omits)-1,
                    rho_mp=R[0,1],rho_mw=R[0,2],rho_pw=R[1,2],rho_by=ycorr[0],rho_wy=ycorr[2],
                    F1_MAP=fa[0],F1_PP=fa[1],F2_MAP=fb[0],F2_PP=fb[1],F2_WMH=fb[-1],tau2_first=ta if not index else 0,tau2_second=tb if not index else 0)
                CI(row,'WMH_OR',B[:,-1])
                CI(row,'MAP_vs_PP',(A[:,0]-A[:,1])*B[:,-1])
                for j,bp in enumerate(BP):
                    CI(row,'a_'+bp,A[:,j],False)
                    CI(row,'indirect_'+bp,A[:,j]*B[:,-1])
                    CI(row,'direct_'+bp,B[:,j])
                rows.append(row)
                for k,ch in enumerate(omits):
                    all_reps.append(dict(label=tag,cohort=rel,omitted=ch,a_MAP=A[k,0],a_PP=A[k,1],b=B[k,-1],indirect_MAP=np.exp(A[k,0]*B[k,-1]),indirect_PP=np.exp(A[k,1]*B[k,-1])))
            sets.append(dict(label=label,cohort=rel,first=','.join(a.rsid),second=','.join(b.rsid)))
            print(label,rel,len(a),len(b),round(fb[-1],2),*[round(rows[-1-(label=='main')][nm],5) for nm in ['a_MAP','indirect_MAP','indirect_MAP_lo','indirect_MAP_hi','indirect_PP']],flush=True)
            df=pd.DataFrame(rows)
            df.to_csv(RES/'sensitivity.tsv',sep='\t',index=False)
            df[df.label=='main'].to_csv(RES/'main.tsv',sep='\t',index=False)
            pd.DataFrame(all_reps).to_csv(RES/'jackknife.tsv',sep='\t',index=False)
            pd.DataFrame(sets).to_csv(RES/'model_variants.tsv',sep='\t',index=False)
if __name__=='__main__':run()
