"""Independent consistency checks for the December MVMR analyses.

Run with python -B verify.py after the production fits and weak/check_final.R.
No imports from the analytical scripts. Reads the local GWAS/LD references.
"""
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations
from pathlib import Path
import gzip

import numpy as np
import pandas as pd
from scipy.optimize import root
from scipy.stats import t

BASE=Path(__file__).resolve().parent
ROOT=BASE.parents[1]
DATA=ROOT/"data"
OUT=BASE/"results"
REPAIR=BASE.parent/"20261112_claude_if_checks/results"
BP=("DBP","SBP")
KEY=["model","release","grid","method","rho","r_BP"]
JOIN=["chrom","position","ea","oa"]
LOG=[]


def record(line):
    print(line,flush=True)
    LOG.append(line)


def check(test,context):
    if not test:
        raise AssertionError(context)


def close(x,y,tol=2e-10,ctx="numeric mismatch"):
    np.testing.assert_allclose(x,y,atol=tol,rtol=0,equal_nan=True,err_msg=ctx)


def read(name):
    return pd.read_table(OUT/(name+".tsv"))


def raw_exposure(bp,keys):
    """Verify the raw saved BP lookups against both original Evangelou files."""
    found={}
    with gzip.open(DATA/f"GWAS/Evangelou_30224653_{bp}.txt.gz","rb") as f:
        header=f.readline().decode().split()
        for line in f:
            marker,_,rest=line.partition(b" ")
            if marker in keys:
                check(marker not in found,"duplicate BP site")
                found[marker]=dict(zip(header[1:],rest.decode().split()))
    raw=read("raw_"+bp)
    check(len(found)==len(raw),"BP lookup row count")
    for r in raw.itertuples():
        hit=found[f"{r.chr}:{r.pos}:SNP".encode()]
        check((r.ea,r.oa)==(hit["Allele1"].upper(),hit["Allele2"].upper()),"BP allele pair")
        close([r.coef,r.se,r.eaf,r.p],[float(hit[c]) for c in ("Effect","StdErr","Freq1","P")])
    return bp,len(raw)


def alignment(a,lookup):
    check(not a.duplicated(["source","chr","pos"]).any(),"duplicated aligned rows")
    check((a.key==a.chr.astype(str)+":"+a.pos.astype(str)+":SNP").all(),"BP marker keys")
    check(not ((a.chr==19)&a.pos.between(44909039,45912650)).any(),"APOE exclusion")
    check((a.pal==(a.ea+a.oa).isin(["AT","TA","CG","GC"])).all(),"palindromes")
    for source,d in a.groupby("source"):
        iv=pd.read_table(DATA/f"RData/{source}_gwas_ivs.tsv").rename(columns={
            "chrom_hg19":"chr","pos_hg19":"pos","effect":"ea","other":"oa"})
        original=d.merge(iv,on=["rsid","chr","pos"]+JOIN,validate="1:1",suffixes=("","_iv"))
        check(len(original)==len(d),"exposure GRCh37/38 linkage")
        for c in ["beta","se","eaf"]:
            close(original[c],original[c+"_iv"])
        candidate=None
        for ep in (["R12","R13"] if source=="WMH" else ["R12","R13","WMH"]):
            ref=lookup[(lookup.source==ep)&(lookup.exposure==source)].rename(
                columns={"effect":"ea","other":"oa"})
            coordinates=set(ref[JOIN].itertuples(index=False,name=None))
            candidate=coordinates if candidate is None else candidate & coordinates
            m=d.merge(ref,on=JOIN,validate="1:1",suffixes=("","_frozen"))
            check(len(m)==len(d),"lost November rows")
            for c1,c2 in [("beta","bx"),("se","bxse"),("eaf","exposure_eaf"),(ep,"by"),("s"+ep,"byse")]:
                close(m[c1],m[c2])
            if source=="WMH":
                close(m.WMH,m.bx)
                close(m.sWMH,m.bxse)
        check(set(d[JOIN].itertuples(index=False,name=None))==candidate,"whole eligible intersection")
        record(f"PASS  {source} eligible intersection {len(d)}. GRCh37 and GRCh38, both alleles, exposure, WMH and both FinnGen releases agree.")
    for bp in BP:
        raw=read("raw_"+bp)
        joint=a.merge(raw,on=["chr","pos"],how="left",validate="m:1",suffixes=("","_raw"))
        same=(joint.ea==joint.ea_raw)&(joint.oa==joint.oa_raw)
        swap=(joint.ea==joint.oa_raw)&(joint.oa==joint.ea_raw)
        ok=same|swap
        check((ok==joint[bp].notna()).all(),"cross-exposure match")
        close(joint.loc[same,bp]*10,joint.loc[same,"coef"])
        close(joint.loc[swap,bp]*10,-joint.loc[swap,"coef"])
        close(joint.loc[ok,"s"+bp]*10,joint.loc[ok,"se_raw"])
        close(joint.loc[same,"freq_"+bp],joint.loc[same,"eaf_raw"])
        close(joint.loc[swap,"freq_"+bp],1-joint.loc[swap,"eaf_raw"])
        pal=joint[ok&joint.pal]
        check(((pal.eaf-.5)*(pal["freq_"+bp]-.5)>0).all(),"BP palindromic orientation")
        record(f"PASS  {bp} cross-trait lookup, /10 scaling and EAF. Missing: "+", ".join(joint.loc[~ok,"rsid"]))


def ld_reference(a):
    """Decode BED independently via bit unpacking, then normalize and dot dosages."""
    path=DATA/"ld_ref/EUR"
    n=sum(bool(line.strip()) for line in path.with_suffix(".fam").read_bytes().splitlines())
    stride=(n+3)//4
    coords=a.drop_duplicates(["chr","pos"])
    check(coords.rsid.is_unique and len(coords)==a.rsid.nunique(),"non-unique reference loci")
    ids=dict(zip(coords.rsid.str.encode("ascii"),zip(coords.chr,coords.pos)))
    geno={}
    with path.with_suffix(".bim").open("rb") as bim, path.with_suffix(".bed").open("rb") as f:
        check(f.read(3)==bytes([108,27,1]),"BED variant-major layout")
        for row,line in enumerate(bim):
            key=line.split(None,2)[1]
            if key not in ids:
                continue
            ch,_,_,pos,*_=line.split()
            if ids[key]!=(int(ch),int(pos)):
                continue
            f.seek(3+stride*row)
            bits=np.unpackbits(np.frombuffer(f.read(stride),dtype="u1"),bitorder="little").reshape(-1,2)[:n]
            dose=bits.sum(1).astype(float)
            dose[(bits[:,0]==1)&(bits[:,1]==0)]=np.nan
            geno[key.decode()]=dose
    check(len(geno)==len(coords),"missed reference genotypes")
    saved=read("ld").set_index(["snp1","snp2"])
    checked={}
    for _,group in coords.groupby("chr"):
        for i,j in combinations(group.sort_values("pos").itertuples(),2):
            if j.pos-i.pos>10_000_000:
                continue
            x,y=geno[i.rsid],geno[j.rsid]
            good=np.isfinite(x)&np.isfinite(y)
            x=x[good]-x[good].mean()
            y=y[good]-y[good].mean()
            checked[(i.rsid,j.rsid)]=(j.pos-i.pos,good.sum(),(x@y)**2/(x@x)/(y@y))
    check(saved.index.is_unique and set(saved.index)==set(checked),"incomplete pairwise LD")
    close(saved[["distance","n","r2"]].values,[checked[k] for k in saved.index],tol=1e-12)
    record(f"PASS  Independent EUR BED decoding, {n} people, {len(geno)} sites and all {len(saved)} pairs within 10 Mb.")
    return saved.reset_index()


def design(a,mat,ld,sites):
    nsets=0
    peak=0.
    for (model,grid),d in mat.groupby(["model","grid"]):
        label=f"{model}/{grid}"
        check(d.rsid.is_unique and d.key.is_unique,label+" duplicates")
        original=a.set_index(["source","rsid"])
        sub=d[list(a)].set_index(["source","rsid"])
        pd.testing.assert_frame_equal(sub,original.loc[sub.index],check_exact=False,rtol=0,atol=1e-12)
        check(not d[model.split("+")+["WMH","R12","R13"]].isna().any().any(),label+" missing")
        pairs=ld[ld.snp1.isin(d.rsid)&ld.snp2.isin(d.rsid)]
        check((pairs.r2<.001).all(),label+" LD conflict")
        peak=max(peak,pairs.r2.max())
        full=mat[(mat.model==model)&(mat.grid=="full")]
        expected=full
        if grid.isdigit():
            b=full[full.source!="WMH"].nlargest(int(grid),"score")
            expected=pd.concat([b,full[full.source=="WMH"]])
        elif grid=="screened":
            for s in sites.itertuples():
                expected=expected[~((expected.chr==s.chrom_hg19)&((expected.pos-s.pos_hg19).abs()<=10000000))]
        elif grid=="nonpal":
            expected=full[~full.pal]
        elif grid=="no17q":
            expected=full[~((full.chr==17)&full.pos.between(43000000,46000000))]
        check(set(d.rsid)==set(expected.rsid),label+" exclusions")
        nsets+=1
    check(nsets==24,"expected 24 joint matrices")
    sel=read("bp_only_selection")
    sel=sel[sel.keep]
    check(sel.rsid.is_unique,"BP-only duplicated SNP")
    check((ld[ld.snp1.isin(sel.rsid)&ld.snp2.isin(sel.rsid)].r2<.001).all(),"BP-only LD conflict")
    record(f"PASS  {nsets} matrices and BP-only union without within-set or cross-trait conflicts. Maximum joint r2 within 10 Mb = {peak:.8f}.")
    return sel.merge(a,on=["source","rsid"],validate="1:1")


def r_checks(models):
    r=pd.read_table(BASE/"weak/final_r_fits.tsv").rename(columns={"rho_bp_wmh":"rho","rho_bp_bp":"r_BP"})
    r["r_BP"]=r.r_BP.fillna(0.)
    p=models[models.method.isin(["Q","Qhet"])]
    check(len(p)==len(r)==208,"R sensitivity grid incomplete")
    d=r.merge(p,on=KEY,validate="1:1",suffixes=("_R",""))
    check(len(d)==len(r),"R/Python key discrepancy")
    check((d.n_R==d.n).all(),"different SNP count")
    max_abs=0.
    for name,col in [("WMH","WMH_OR"),("DBP","direct_DBP"),("SBP","direct_SBP")]:
        diff=d[name]-np.log(d[col])
        check(d[name].isna().equals(d[col].isna()),"unreported coefficient")
        max_abs=max(max_abs,diff.abs().max())
        close(d[name],np.log(d[col]),tol=5e-6)
    close(d.Q,d.Qstat,tol=1e-6)
    close(d.tau2_R,d.tau2,tol=1e-9)
    close(d.p_het,d.Q_p,tol=1e-6)
    record(f"PASS  All {len(d)} independent R Q/Qhet fits (192 standard and 16 additional full-grid fits). Max abs log coefficient discrepancy {max_abs:.3g}, Q discrepancy {(d.Q-d.Qstat).abs().max():.3g}.")


def audit_ci(row,name,centre,rep,linear=False,tol=1e-9):
    # Equivalent jackknife expressed using the 22 pseudo-observations.
    pseudo=22*centre-21*rep
    se=np.std(pseudo,ddof=1)/np.sqrt(22)
    p=2*t.cdf(-abs(centre/se),21)
    v=centre+np.array([0.,-1.,1.])*t.isf(.025,21)*se
    if not linear:
        v=np.exp(v)
    close([row[name],row[name+"_lo"],row[name+"_hi"],row[name+"_se"]],[*v,se],tol,ctx=name)
    if name+"_p" in row:
        close(row[name+"_p"],p,tol,ctx=name+" p")


def marginal(bp,grid,ep,source,sites):
    d=source[(source.exposure==bp)&(source.source==ep)]
    if grid=="nonpal":
        d=d[~d.palindromic]
    if grid in ["screened","no17q"]:
        ref=pd.read_table(DATA/f"RData/{bp}_gwas_ivs.tsv")
        d=d.merge(ref[["chrom","position","chrom_hg19","pos_hg19"]],on=["chrom","position"],validate="1:1")
        if grid=="screened":
            for site in sites.itertuples():
                d=d[~((d.chrom_hg19==site.chrom_hg19)&((d.pos_hg19-site.pos_hg19).abs()<=10000000))]
        else:
            d=d[~((d.chrom_hg19==17)&d.pos_hg19.between(43000000,46000000))]
    x=d.bx/(d.byse*10)
    y=d.by/d.byse
    xy=np.bincount(d.chrom,weights=x*y,minlength=23)
    xx=np.bincount(d.chrom,weights=x*x,minlength=23)
    return len(d),(xy.sum()-xy)/(xx.sum()-xx)


def jackknife(models,jk,source,sites):
    check(len(jk)==22*len(models) and not jk.duplicated(KEY+["omitted"]).any(),"22 deletion keys")
    groups={key:g.sort_values("omitted") for key,g in jk.groupby(KEY)}
    cache={}
    n=0
    for row in models.to_dict("records"):
        key=tuple(row[k] for k in KEY)
        g=groups[key]
        check(list(g.omitted)==list(range(1,23)),"missing chromosome deletion")
        b=np.log(row["WMH_OR"])
        audit_ci(row,"WMH_OR",b,g.b.to_numpy())
        for name,field in zip(row["model"].split("+"),["direct_first","direct_second"]):
            v="direct_"+name
            audit_ci(row,v,np.log(row[v]),g[field].to_numpy())
        if row["model"]=="DBP+SBP":
            for col in ["a","total_OR","indirect_OR","difference_OR","log_share"]:
                check(np.isnan(row[col]),"marginal claim in joint-BP model")
            check(g[["a","c","indirect_OR"]].isna().all().all(),"mixed marginal deletions")
            continue
        mat=[]
        for ep in ["WMH",row["release"]]:
            item=(row["model"],row["grid"],ep)
            if item not in cache:
                cache[item]=marginal(*item,source,sites)
            mat.append(cache[item])
        (na,a),(nc,c)=mat
        close([row["n_a"],row["n_total"],row["a"],np.log(row["total_OR"])],[na,nc,a[0],c[0]])
        close(g.a,a[1:])
        close(g.c,c[1:])
        ind=a*np.r_[b,g.b.to_numpy()]
        close(g.indirect_OR,np.exp(ind[1:]))
        audit_ci(row,"indirect_OR",ind[0],ind[1:])
        audit_ci(row,"difference_OR",c[0]-np.log(row["direct_"+row["model"]]),c[1:]-g.direct_first.to_numpy())
        if row["model"]=="DBP":
            audit_ci(row,"log_share",ind[0]/c[0],ind[1:]/c[0]-ind[0]*(c[1:]-c[0])/c[0]**2,True)
        n+=1
    record(f"PASS  Reconstructed first stages, totals, all 22 paired deletions, {n} single-BP product and difference intervals and {len(models)} WMH intervals. Triple fits contain no marginal products.")
    return groups


def stage_one(d,rb,rw):
    """Independent score equations for the two-BP -> WMH Qhet estimator."""
    x=d[["DBP","SBP"]].values
    sx=d[["sDBP","sSBP"]].values
    y=d.WMH.values
    sy=d.sWMH.values
    cov=np.array([[1.,rb],[rb,1.]])*sx[:,None,:]*sx[:,:,None]
    c=rw*sx*sy[:,None]
    def scores(z,estimate_tau):
        b=z[:2]
        v=sy**2+(z[2]*1e-4 if estimate_tau else 0)+(cov@b-2*c)@b
        e=y-x@b
        g=x.T@(e/v)+(cov@b-c).T@((e/v)**2)
        return np.r_[g,(e/v)@e-(len(y)-2)] if estimate_tau else g
    start=np.linalg.solve((x.T/sy**2)@x,(x.T/sy**2)@y)
    b=root(scores,start,args=(False,),tol=1e-11).x
    if scores(np.r_[b,0.],True)[2]>0:
        est=root(scores,np.r_[b,0.],args=(True,),tol=1e-11)
        check(est.x[2]>0 and abs(est.fun).max()<1e-6,"first stage score convergence")
        return est.x[:2]
    check(abs(scores(b,False)).max()<1e-6,"first stage score convergence")
    return b


def both_bps(mat,bp_union,models,groups):
    both=read("both_bp")
    trip=mat[(mat.model=="DBP+SBP")&(mat.grid=="full")]
    md=models.set_index(KEY)
    for (design,rb,rw),rows in both.groupby(["design","rho_bp_bp","rho_bp_wmh"]):
        a=bp_union if design=="bp_union" else trip[trip.source!="WMH"]
        aa=np.stack([stage_one(a[a.chr!=ch],rb,rw) for ch in range(23)])
        for row in rows.to_dict("records"):
            key=("DBP+SBP",row["release"],"full","Qhet",rw,rb)
            b=np.r_[np.log(md.loc[key,"WMH_OR"]),groups[key].b.to_numpy()]
            first=aa[:,BP.index(row["trait"])]
            check(len(a)==row["n_a"] and len(trip)==row["n_b"],"both-BP stage count")
            close(row["b"],b[0])
            audit_ci(row,"a",first[0],first[1:],True,tol=5e-6)
            audit_ci(row,"product_OR",first[0]*b[0],first[1:]*b[1:],tol=5e-6)
    check(len(both)==32 and ((both.product_OR_lo<1)&(both.product_OR_hi>1)).all(),"reassess the simultaneous BP interpretation")
    record(f"PASS  {len(both)} simultaneous BP products using independently refitted conditional first stages. Every 95% CI spans 1. No component-specific claim from marginal estimates.")


def main():
    if not __debug__:
        raise RuntimeError("Run without optimization flags")
    a,mat=read("aligned"),read("matrices")
    source=pd.read_table(REPAIR/"lookup_harmonized.tsv")
    source=source[source.role!="drug"].copy()
    sites=read("bp_loci")
    check(len(sites)==6,"BP loci")
    with ProcessPoolExecutor(max_workers=2) as pool:
        jobs=[pool.submit(raw_exposure,bp,set(a.key.str.encode("ascii"))) for bp in BP]
        alignment(a,source)
        ld=ld_reference(a)
        bp_union=design(a,mat,ld,sites)
        for job in jobs:
            name,n=job.result()
            record(f"PASS  {name} raw GWAS indexed by genomic marker, {n} matching loci.")
    models=read("models")
    check(models.shape[0]==312,"unexpected scenario count")
    primary=models[(models.rho==0)&(models.r_BP==np.where(models.model=="DBP+SBP",.5,0.))&(models.method=="Qhet")]
    pd.testing.assert_frame_equal(primary.reset_index(drop=True),read("adjusted"))
    r_checks(models)
    groups=jackknife(models,read("chromosome_jackknife"),source,sites)
    both_bps(mat,bp_union,models,groups)
    record("Sparse sensitivity sets include 16 to 21 represented chromosomes. The paired jackknife retains the same 22 blocks, including unchanged replicates when a stage has no SNP on one chromosome.")
    record("These checks concern numerical and data integrity. They cannot establish instrument validity, causal identification or independent replication.")
    (OUT/"verification.txt").write_text("\n".join(LOG)+"\n",encoding="utf-8")


if __name__=="__main__":
    main()
