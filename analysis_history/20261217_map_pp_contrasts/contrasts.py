"""Post hoc linear contrasts of the two-step DBP+SBP Qhet analyses.
This does not construct a MAP GWAS. All original instruments and correlations
are fixed within each specification. PP here is SBP - DBP by definition.
Run from project root with python -B analysis_history/20261217_map_pp_contrasts/contrasts.py
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.linalg import block_diag
from scipy.stats import t

HERE = Path(__file__).resolve().parent
HIST = HERE.parent
BASE = HIST / '20261215_bp_wmh_mvmr'
NEW = HIST / '20261216_reviewer_analyses'
sys.path[:0] = [str(BASE), str(NEW/'scripts')]
from both_bp import first
from analyse import ci
from design import choose
from AB_analysis import mv, outcome

def read(name):
    return pd.read_table(BASE/'results'/f'{name}.tsv')
al, ld, mats = map(read, ('aligned','ld','matrices'))
base, _ = choose(al[al.source!='WMH'].copy(),ld,['DBP','SBP'])
second = mats[(mats.model=='DBP+SBP') & (mats.grid=='full')].reset_index(drop=True)
assert len(base)==479 and len(second)==473
old = read('both_bp')
uk = pd.read_table(NEW/'results'/'G_ukb_results.tsv')
uk = uk[uk.analysis=='B_indirect_joint'].set_index('exposure')
B = ['DBP','SBP']
M = np.array([[2/3,-1],[1/3,1.]])  # rows D,S and columns MAP,PP
C = np.array([[1.,1.],[-1/3,2/3]]) # coefficient transformation
np.testing.assert_allclose(M@C,np.eye(2),atol=1e-14)

def params(d,exposures,rb,rw):
    x = d[exposures].to_numpy()
    sx = d[['s'+n for n in exposures]].to_numpy()
    r = np.full((len(exposures),len(exposures)),rw,dtype=float)
    np.fill_diagonal(r,1.)
    r[0,1]=r[1,0]=rb
    v = sx[:,:,None]*r[None,:,:]*sx[:,None,:]
    return x,sx,r,v

def fstats(x,v):
    out = []
    for j in range(x.shape[1]):
        fit = np.linalg.lstsq(np.delete(x,j,axis=1),x[:,j],rcond=None)[0]
        c = np.insert(-fit,j,1.)
        out.append(np.sum((x@c)**2 / ((v@c)@c))/(len(x)-len(c)+1))
    return out

def convert(theta,x,v,a,k):
    # Re-expression of every fitted model, including deletions.
    # Validate invariance of fitted values and propagated exposure variances.
    xp,vp=x@a,a.T@v@a
    new=theta@k.T
    np.testing.assert_allclose(xp@new.T,x@theta.T,atol=1e-12)
    np.testing.assert_allclose(np.einsum('ri,nij,rj->nr',new,vp,new),
                               np.einsum('ri,nij,rj->nr',theta,v,theta),atol=1e-12)
    return new, fstats(xp,vp)

def first_stage(d,rb,rw):
    x,sx,_,v=params(d,B,rb,rw)
    y,sy=d.WMH.to_numpy(),d.sWMH.to_numpy()
    out=[]
    for omit in range(23):
        ok=d.chr.to_numpy()!=omit
        out.append(first(x[ok],sx[ok],y[ok],sy[ok],rb,rw)[0])
    aa=np.array(out)
    aug,fa=convert(aa,x,v,M,C)
    return aa,aug,fa

def outcome_stage(rel,rb,rw):
    d=second.copy()
    y,sy=outcome(d,rel,'VaD')
    ok=np.isfinite(y) & np.isfinite(sy)
    d=d[ok].reset_index(drop=True)
    assert len(d)==(473 if rel=='R13' else 428)
    if rel=='R13':
        np.testing.assert_allclose(y[ok],d.R13)
        np.testing.assert_allclose(sy[ok],d.sR13)
    x,sx,r,v=params(d,B+['WMH'],rb,rw)
    th=mv(x,sx,y[ok],sy[ok],d.chr.to_numpy(),r)
    new,fb=convert(th,x,v,block_diag(M,1.),block_diag(C,1.))
    assert np.isclose(fstats(x,v)[2],fb[2])
    return new,fb,len(d)

rows,checks,reps=[],[],[]
for rb,rw in [(.5,0.),(.5,.045),(.75,0.),(0.,0.)]:
    a_by_design={}
    for design,d in [('bp_union',base),('bp_in_joint',second[second.source!='WMH'])]:
        a_by_design[design] = (len(d),*first_stage(d,rb,rw))
    for rel in ['R13','UKB']:
        th,fb,nv=outcome_stage(rel,rb,rw)
        b=th[:,2]
        for design,(na,aa,a,fa) in a_by_design.items():
            for j,trait in enumerate(B):
                if rel=='R13':
                    target=old[(old.design==design)&(old.release==rel)&(old.trait==trait)&
                               (old.rho_bp_bp==rb)&(old.rho_bp_wmh==rw)].iloc[0]
                    expected=target[['product_OR','product_OR_lo','product_OR_hi']].to_numpy(float)
                    np.testing.assert_allclose(aa[0,j],target.a,atol=1e-9)
                elif (design,rb,rw)==('bp_union',.5,0.):
                    expected=uk.loc[trait,['OR','OR_lo','OR_hi']].to_numpy(float)
                else: continue
                vals={}
                ci(vals,'p',aa[0,j]*b[0],aa[1:,j]*b[1:])
                actual=np.array([vals['p'],vals['p_lo'],vals['p_hi']])
                np.testing.assert_allclose(actual,expected,rtol=1e-7)
                checks.append(np.max(abs(actual-expected)))
            for j,trait in enumerate(['MAP_at_fixed_PP','PP_at_fixed_MAP']):
                key=dict(outcome=rel,design=design,r_bp=rb,r_bp_wmh=rw,contrast=trait)
                row=dict(**key,n_first=na,n_second=nv,F_first=fa[j],F_second=fb[j],F_WMH=fb[2])
                z=a[:,j]*b
                ci(row,'a',a[0,j],a[1:,j],True)
                ci(row,'WMH_OR',b[0],b[1:])
                ci(row,'indirect_OR',z[0],z[1:])
                ci(row,'direct_OR',th[0,j],th[1:,j])
                # Independent check: apply contrast to the joint covariance
                # of the two original, paired log-products.
                cv=np.cov((aa[1:]*b[1:,None]).T,ddof=0)*21
                se=np.sqrt(C[j]@cv@C[j])
                np.testing.assert_allclose(row['indirect_OR_se'],se,atol=1e-11)
                np.testing.assert_allclose(np.exp((C[j]@aa[0])*b[0]+np.array([-1,1])*t.ppf(.975,21)*se),
                                           [row['indirect_OR_lo'],row['indirect_OR_hi']],atol=1e-11)
                rows.append(row)
                for k in range(23):
                    reps.append(dict(**key,omitted_chr=k,a_D=aa[k,0],a_S=aa[k,1],a_contrast=a[k,j],b=b[k],log_indirect=z[k]))
df=pd.DataFrame(rows)
assert len(df)==32 and len(checks)==18
main=df[(df.r_bp==.5)&(df.r_bp_wmh==0)&(df.design=='bp_union')]
print(main.round(5).to_string(index=False))
print('Baseline OR/CI triplets checked:',len(checks),'maximum absolute difference',max(checks))
print(df.groupby(['outcome','contrast'])[['indirect_OR','indirect_OR_lo','indirect_OR_hi']].agg(['min','max']).round(5).to_string())
print('A single first step is shared. Neither a new GWAS nor independent replication of both steps.')
df.to_csv(HERE/'sensitivity.tsv',sep='\t',index=False)
main.to_csv(HERE/'primary_contrasts.tsv',sep='\t',index=False)
pd.DataFrame(reps).to_csv(HERE/'jackknife.tsv',sep='\t',index=False)

