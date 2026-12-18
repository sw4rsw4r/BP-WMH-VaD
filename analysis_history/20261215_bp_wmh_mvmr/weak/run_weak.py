"""Estimate WMH adjusted for BP across all audited cross-LD-filtered grids."""
from pathlib import Path
from math import erfc, sqrt, exp
import numpy as np
import pandas as pd
from scipy.stats import chi2
from qfit import fit

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
AUDIT = ROOT / "manuscript_review_20261215"
SRC = ROOT / "analysis_history/20261027_if_upgrade_checks/results"
METHODS = ["Q", "Qhet"]


def datasets():
    sets = pd.read_table(AUDIT/"strength_sets.tsv", dtype={"grid":str})
    # The unfiltered model contains correlated instruments and is not a valid
    # sensitivity for an estimator assuming independent SNPs.
    sets = sets[sets.grid!="as_saved"]
    strength = pd.read_table(AUDIT/"strength_grid.tsv", dtype={"grid":str})
    fg = pd.read_table(AUDIT/"allele_check.tsv")
    bpdata = pd.read_table(SRC/"wmh_iv_bp_lookup.tsv")
    ld = pd.read_table(AUDIT/"cross_trait_ld.tsv")
    for bp in ("DBP","SBP"):
        model = pd.read_table(SRC/f"mvmr_snps_{bp}_WMH_VaD.tsv")
        model["trait"] = model.source.str.split("_").str[0]
        shared = model[model.trait=="WMH"].merge(bpdata[bpdata.trait==bp],
                    on=["chrom_hg19","pos_hg19"],validate="1:1")
        same = (shared.ea==shared.Allele1.str.upper()) & (shared.oa==shared.Allele2.str.upper())
        flip = (shared.ea==shared.Allele2.str.upper()) & (shared.oa==shared.Allele1.str.upper())
        assert len(shared)==15 and (same|flip).all()
        np.testing.assert_allclose(shared.bx_bp, np.where(same,shared.Effect,-shared.Effect))
        bp_a = fg[(fg.endpoint=="WMH")&(fg.trait==bp)]
        checked = model[model.trait==bp].merge(bp_a, on="rsid", validate="1:1")
        assert len(checked)==(model.trait==bp).sum() and (checked.ea==checked.effect).all()
        np.testing.assert_allclose(checked.bx_wmh, checked.aligned_beta)
        for release in ("R12","R13"):
            m = model.merge(fg[fg.endpoint==release],on=["rsid","trait"],validate="1:1",
                            suffixes=("","_audit"))
            assert len(m)==len(model) and (m.ea==m.effect).all() and (m.oa==m.other).all()
            np.testing.assert_allclose(m.bx,np.where(m.trait=="WMH",m.bx_wmh,m.bx_bp))
            if release=="R12":
                np.testing.assert_allclose(m.aligned_beta,m.by)
                np.testing.assert_allclose(m.raw_se,m.byse)
            banned = ld[(ld.BP==bp)&(ld.r2>=.001)].BP_SNP
            for grid, snp in sets[sets.BP==bp].groupby("grid",sort=False):
                d=m[m.rsid.isin(snp.rsid)].reset_index(drop=True)
                assert len(d)==len(snp) and not d.rsid.isin(banned).any()
                x=d[["bx_bp10","bx_wmh"]].to_numpy()
                sx=d[["bxse_bp10","bxse_wmh"]].to_numpy()
                y=d.aligned_beta.to_numpy()
                sy=d.raw_se.to_numpy()
                for rho in (0., .045):
                    param = strength[(strength.BP==bp)&(strength.grid==grid)&(strength.rho==rho)]
                    assert len(param)==1
                    key=dict(bp=bp,release=release,grid=grid,rho=rho,
                             F_bp=param.F_BP.item(),F_wmh=param.F_WMH.item())
                    yield key,d.rsid.to_numpy(),x,sx,y,sy


def objective(b,tau2,x,sx,y,sy,rho):
    denom = sy**2 + tau2 + (sx**2)@(b**2) + 2*rho*b.prod()*sx[:,0]*sx[:,1]
    return np.sum((y-x@b)**2/denom)


def run():
    summary,loo=[],[]
    for key,ids,x,sx,y,sy in datasets():
        n = len(y)
        acc = fit(x,sx,y,sy,key["rho"])
        jack = np.empty((n,2,3))
        for i,rsid in enumerate(ids):
            keep = np.arange(n)!=i
            jack[i] = fit(x[keep],sx[keep],y[keep],sy[keep],key["rho"])
            for k,method in enumerate(METHODS):
                direct,b,tau2 = jack[i,k]
                loo.append(dict(**key,method=method,rsid=rsid,direct=direct,b=b,tau2=tau2))
        se = np.sqrt((n-1)*np.mean((jack-jack.mean(axis=0))**2,axis=0))
        for k,method in enumerate(METHODS):
            direct,b,tau2=acc[k]
            q=objective(acc[k,:2],tau2,x,sx,y,sy,key["rho"])
            phet=chi2.sf(q,n-2) if method=="Q" else np.nan
            if tau2 > 0:
                assert abs(q-(n-2)) < 1e-6
            row=dict(**key,method=method,n=n,direct=direct,b=b,tau2=tau2,
                     se_direct=se[k,0],se_b=se[k,1],q=q,q_df=n-2,p_het=phet,
                     jk_min_b=jack[:,k,1].min(),jk_max_b=jack[:,k,1].max(),
                     jk_cov_b_direct=np.cov(jack[:,k,:2].T,ddof=0)[0,1]*(n-1))
            for name,theta,s in [("b",b,se[k,1]),("direct",direct,se[k,0])]:
                row.update({f"OR_{name}":exp(theta),f"lo_{name}":exp(theta-1.96*s),
                            f"hi_{name}":exp(theta+1.96*s),
                            f"p_{name}":erfc(abs(theta)/s/sqrt(2))})
            summary.append(row)
    frame = pd.DataFrame(summary)
    frame.to_csv(HERE/"summary.tsv",sep="\t",index=False)
    pd.DataFrame(loo).to_csv(HERE/"leave_one.tsv",sep="\t",index=False)
    print(frame.query("method=='Qhet' and rho==0")[["bp","release","grid","F_wmh","b",
            "se_b","OR_b","lo_b","hi_b","p_b","tau2"]].round(6).to_string(index=False))


if __name__=="__main__":
    run()
