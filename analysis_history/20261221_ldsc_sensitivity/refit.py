"""Reproduce the original full models, then change only estimation-error correlations.
Reads processed inputs only. No genome-wide files or LDSC installation required.
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.optimize import brentq, least_squares

HERE = Path(__file__).resolve().parent
OUT = HERE/'results'
BASE = HERE.parent/'20261215_bp_wmh_mvmr'
sys.path.insert(0,str(BASE))
from analyse import ci, condf
from both_bp import first

RESULTS = BASE/'results'
TRAITS = ['DBP','SBP','WMH']


def outcome_fit(x, sx, y, sy, r, ry):
    """Qhet with exposure–outcome sampling covariance, as in the MAP/PP analysis."""
    start = np.linalg.lstsq(x/sy[:,None],y/sy,rcond=None)[0]
    cov = sx*sy[:,None]*ry
    df = len(x)-x.shape[1]

    def residual(b, tau):
        u = sx*b
        v = sy**2+tau+np.sum((u@r)*u,axis=1)-2*cov@b
        z = y-x@b
        return z/np.sqrt(v), -(x+((u@r)*sx-cov)*(z/v)[:,None])/np.sqrt(v[:,None])

    def minimize(tau):
        fit = least_squares(lambda b:residual(b,tau)[0],start,
                            jac=lambda b:residual(b,tau)[1],
                            gtol=1e-11,ftol=1e-13,xtol=1e-13,max_nfev=400)
        if not fit.success or fit.optimality>.005:
            raise RuntimeError((fit.message,fit.optimality))
        return fit.x,2*fit.cost-df

    b,delta = minimize(0.)
    if delta<=0:
        return b
    tau = brentq(lambda v:minimize(v)[1],0.,np.sum((y-x@start)**2)/df,xtol=1e-15)
    return minimize(tau)[0]


def correlations(ep, scenario, rho):
    mat = np.eye(4)
    names = TRAITS+[ep]
    for i,x in enumerate(names):
        for j in range(i+1,len(names)):
            val = rho.at[(x,names[j])] if scenario=='LDSC' else float(i==0 and j==1)*.5
            mat[i,j] = mat[j,i] = val
    assert np.linalg.eigvalsh(mat).min()>0
    return mat


def run():
    rho = pd.read_table(OUT/'intercepts.tsv').set_index(['x','y']).rho
    m = pd.read_table(RESULTS/'matrices.tsv').query("grid=='full'")
    selection = pd.read_table(RESULTS/'bp_only_selection.tsv')
    bp = pd.read_table(RESULTS/'aligned.tsv').merge(
        selection.loc[selection.keep,['rsid','source']],on=['rsid','source'],validate='1:1')
    assert len(bp)==479
    base = pd.read_table(RESULTS/'models.tsv').query(
        "grid=='full' and method=='Qhet' and rho==0 and r_BP==0")
    jk = pd.read_table(RESULTS/'chromosome_jackknife.tsv').query(
        "grid=='full' and method=='Qhet' and rho==0 and r_BP==0")
    joint = pd.read_table(RESULTS/'both_bp.tsv').query(
        "design=='bp_union' and rho_bp_bp==0.5 and rho_bp_wmh==0")
    rows, deletions = [], []
    for ep in ('R13','R12'):
        for scenario in ('original','LDSC'):
            c = correlations(ep,scenario,rho)
            for model in ('DBP','SBP','DBP+SBP'):
                names = model.split('+')+['WMH']
                idx = [TRAITS.index(t) for t in names]
                r = c[np.ix_(idx,idx)]
                ry = c[idx,-1]
                d = m.loc[m.model==model]
                x = d[names].to_numpy()
                sx = d[['s'+t for t in names]].to_numpy()
                y,sy,ch = d[ep].to_numpy(),d['s'+ep].to_numpy(),d.chr.to_numpy()
                f = condf(x,sx,r)[-1]
                b = []
                for omit in range(23):
                    k = ch!=omit
                    b.append(outcome_fit(x[k],sx[k],y[k],sy[k],r,ry)[-1])
                b = np.asarray(b)
                if len(names)==2:
                    # IVW step 1 uses outcome variances only. Keep the original
                    # full estimate and the same paired chromosome deletions.
                    orig = base[(base.model==model)&(base.release==ep)]
                    loo = jk[(jk.model==model)&(jk.release==ep)].sort_values('omitted')
                    assert list(loo.omitted)==list(range(1,23))
                    a = np.r_[orig.a.item(),loo.a.to_numpy()][:,None]
                else:
                    # Support distinct DBP-WMH and SBP-WMH error correlations.
                    assert len(d)==473
                    a = []
                    for omit in range(23):
                        q = bp[bp.chr!=omit]
                        a.append(first(q[['DBP','SBP']].to_numpy(),q[['sDBP','sSBP']].to_numpy(),
                                       q.WMH.to_numpy(),q.sWMH.to_numpy(),c[0,1],c[:2,2])[0])
                    a = np.asarray(a)
                for i,t in enumerate(names[:-1]):
                    key = dict(release=ep,scenario=scenario,model=model,trait=t)
                    vals = a[:,i]*b
                    row = dict(**key,n_step2=len(d),F_WMH=f,step1=a[0,i],step2=b[0])
                    ci(row,'indirect_OR',vals[0],vals[1:])
                    if scenario=='original':
                        for end in ('','_lo','_hi'):
                            if len(names)==3:
                                target = joint.loc[(joint.trait==t)&(joint.release==ep),'product_OR'+end].item()
                            else:
                                target = orig['indirect_OR'+end].item()
                            np.testing.assert_allclose(row['indirect_OR'+end],target,rtol=0,atol=1e-6)
                    rows.append(row)
                    for j in range(1,23):
                        deletions.append(dict(**key,omitted=j,step1=a[j,i],step2=b[j],log_indirect=vals[j]))
    out = pd.DataFrame(rows)
    assert len(out)==16 and np.isfinite(out.indirect_OR).all()
    print(out[['release','scenario','model','trait','F_WMH','indirect_OR','indirect_OR_lo','indirect_OR_hi']].round(6).to_string(index=False))
    out.to_csv(OUT/'indirect.tsv',sep='\t',index=False,lineterminator='\n')
    pd.DataFrame(deletions).to_csv(OUT/'jackknife.tsv',sep='\t',index=False,lineterminator='\n')


if __name__=='__main__':
    run()
