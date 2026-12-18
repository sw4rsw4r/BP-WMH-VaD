"""Empirical nuisance estimates. Approximate weighted cross-trait LD-score intercepts;
not intended to estimate heritability. The common variant Z products are matched by
position/allele (BP), and by rsID/allele/frequency (WMH)."""
from extract import RES,D
from ldfetch import ld
import polars as pl, numpy as np,pandas as pd
def merge():
    x=pl.concat([pl.read_csv(ld/f'{i}.l2.ldscore.gz',separator='\t',columns=['CHR','SNP','BP','MAF','L2'],schema_overrides={'CHR':pl.Int32,'BP':pl.Int32,'L2':pl.Float64,'MAF':pl.Float64}) for i in range(1,23)])
    x=x.rename({'CHR':'chr','SNP':'rs_w','BP':'pos'}).filter((pl.col('MAF')>=.05)&~((pl.col('chr')==6)&pl.col('pos').is_between(25000000,34000000)))
    m=pl.read_parquet(RES/'MAP.parquet').join(x,on=['chr','pos'])
    q=pl.read_parquet(RES/'PP.parquet').join(m,on=['chr','pos','ref','alt'])
    q=q.filter(pl.col('af_MAP').is_between(.05,.95)&~pl.concat_str('ref','alt').is_in(['AT','TA','CG','GC']))
    print('LD score with both BP',len(q))
    z=pl.read_parquet(RES/'WMH.parquet').select('rs_w','chrom','freq_w','info_w','WMHraw','sWMH','ea_w','oa_w').filter((pl.col('info_w')>=.9)&(pl.col('sWMH')>0))
    d=q.join(z,on='rs_w').filter(pl.col('chrom')==pl.col('chr'))
    d=d.with_columns(pl.when((pl.col('alt')==pl.col('ea_w'))&(pl.col('ref')==pl.col('oa_w'))).then(1).when((pl.col('ref')==pl.col('ea_w'))&(pl.col('alt')==pl.col('oa_w'))).then(-1).otherwise(0).alias('sign'))
    d=d.filter((pl.col('sign')!=0)&((pl.col('af_MAP')-.5-pl.col('sign')*(pl.col('freq_w')-.5)).abs()<.05)).unique('rs_w')
    d=d.with_columns((pl.col('b_MAP')/pl.col('s_MAP')).alias('MAP'),(pl.col('b_PP')/pl.col('s_PP')).alias('PP'),(pl.col('WMHraw')*pl.col('sign')/pl.col('sWMH')).alias('WMH'))
    d=d.select('chr','pos','rs_w','L2','MAP','PP','WMH').drop_nulls().sort('chr','pos')
    assert len(d)>400000
    print('LD score overlap',len(d))
    d.write_parquet(RES/'ldz.parquet')
    return d
def fit(d,x,y,lim):
    l=d['L2'].to_numpy();u=d[x].to_numpy();v=d[y].to_numpy()
    idx=(u*u<lim)&(v*v<lim)&np.isfinite(l)
    l,u,v=l[idx],u[idx],v[idx];ch=d['chr'].to_numpy()[idx]
    X=np.column_stack([np.ones(len(l)),l])
    z=np.column_stack([u*u,v*v,u*v])
    weights=1/np.maximum(l,1.)
    for _ in range(3):
        A=np.linalg.solve(X.T@(weights[:,None]*X), X.T@(weights[:,None]*z))
        a,b,c=(X@A).T
        weights=1/np.maximum(l,1.)/(np.maximum(a,1)*np.maximum(b,1)+c*c)
    # Per chromosome normal equations, fixed weights.
    s=np.vstack([np.bincount(ch,weights=weights*term,minlength=23)[1:] for term in [np.ones(len(l)),l,l*l,u*v,l*u*v]]).T
    def intercept(t):
        a,b,c,d,e=t
        return (c*d-b*e)/(a*c-b*b)
    jk=[intercept(s.sum(axis=0)-r) for r in s]
    return dict(x=x,y=y,max_chisq=lim,n=len(l),r=intercept(s.sum(axis=0)),se=np.std(jk)*np.sqrt(21),intercept_x=A[0,0],intercept_y=A[0,1])
if __name__=='__main__':
    d=merge()
    rows=[fit(d,x,y,lim) for x,y in [('MAP','PP'),('MAP','WMH'),('PP','WMH')] for lim in [30,80]]
    df=pd.DataFrame(rows)
    print(df.to_string(index=False))
    df.to_csv(RES/'overlap.tsv',sep='\t',index=False)
