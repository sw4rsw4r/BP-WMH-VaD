"""Joint selection. Only MAP, PP, WMH and EUR LD used. No VaD associations read here."""
from extract import RES,D
import polars as pl
import sys,numpy as np,pandas as pd
from pyliftover import LiftOver
from pathlib import Path
HIST=RES.parents[1]
sys.path.insert(0,str(HIST/'20261216_reviewer_analyses/scripts'))
import common as c
from scipy.stats import norm
def pdframe(df):
    return pd.DataFrame(df.to_dict(as_series=False))
def main():
    key=['chr','pos','ref','alt']
    want=pl.read_csv(HIST/'20261215_bp_wmh_mvmr/results/aligned.tsv',separator='\t').filter(pl.col('source')=='WMH')
    assert len(want)==16
    filt=pl.col("chr").cast(pl.Int64)*1000000000+pl.col("pos").cast(pl.Int64)
    keys=(want['chr']*1000000000+want['pos']).to_list()
    df=pl.read_parquet(RES/'MAP.parquet').join(pl.read_parquet(RES/'PP.parquet'),on=key)
    print('MAP,PP common QC',len(df))
    flags=pl.concat_str('ref','alt').is_in(['AT','TA','GC','CG'])
    sig=-np.log10(5e-8)
    df=df.filter(~((pl.col('chr')==19)&pl.col('pos').is_between(44909039,45912650)))
    df=df.with_columns(flags.alias('pal'),filt.is_in(keys).alias("wasWMH"),pl.max_horizontal('logp_MAP','logp_PP').alias('priority'))
    df=df.filter(((pl.col('priority')>sig)&(~flags|~pl.col("af_MAP").is_between(.42,.58,closed='none')))|pl.col("wasWMH"))
    print('above threshold or WMH',len(df))
    d=pdframe(df)
    assert (d.af_MAP-d.af_PP).abs().max()<.002
    d=d[(d.af_MAP-d.af_PP).abs()<.002].copy()
    print('MAP and PP GWS counts',sum(d.logp_MAP>sig),sum(d.logp_PP>sig))
    b=c.bim_lookup(set(zip(d.chr,d.pos)))
    d=d.merge(b,on=['chr','pos'])
    d=d[((d.a1==d.alt)&(d.a2==d.ref))|((d.a2==d.alt)&(d.a1==d.ref))].copy()
    d=d.sort_values(['priority','rsid'],ascending=[False,True]).drop_duplicates(['chr','pos'])
    print('LD reference matched',len(d))
    lifter=LiftOver(str(Path.home()/'.pyliftover/hg19ToHg38.over.chain.gz'))
    def convert(ch,pos):
        it=lifter.convert_coordinate('chr'+str(ch),pos-1)
        if not it or len(it)!=1 or it[0][0]!='chr'+str(ch) or it[0][2]!='+':return None
        return int(it[0][1]+1)
    d['position']=[convert(int(r.chr),int(r.pos)) for r in d.itertuples()]
    d=d.dropna(subset=['position']).astype({'position':int});d['chrom']=d.chr
    print('lifted forward; inherited WMH',len(d),sum(d.wasWMH))
    u=pl.read_parquet(RES/'WMH.parquet').join(pl.DataFrame({'chrom':d.chrom.to_numpy(),'position':d.position.to_numpy()}).cast(pl.Int32),on=['chrom','position'],how='semi')
    z=d.merge(pdframe(u),on=['chrom','position'])
    sign=np.where((z.ea_w==z.alt)&(z.oa_w==z.ref),1,np.where((z.ea_w==z.ref)&(z.oa_w==z.alt),-1,0))
    z['WMH']=z.WMHraw*sign;z['af_WMH']=np.where(sign==1,z.freq_w,1-z.freq_w)
    z=z[(sign!=0)&(z.sWMH>0)&np.isfinite(z.WMH)].copy()
    print('WMH matched',len(z),'WMH IVs',sum(z.wasWMH),'largest freq diff',abs(z.af_WMH-z.af_MAP).max())
    z=z[(abs(z.af_WMH-z.af_MAP)<.10)&(~z.pal|(abs(z.af_WMH-z.af_MAP)<abs(z.af_WMH+z.af_MAP-1)))].copy()
    want=pdframe(want)
    wm=z[z.wasWMH].merge(want[['rsid','ea','oa','beta','se','position']],on=['rsid','position'])
    assert sum(z.wasWMH)==len(wm)
    assert np.allclose(wm.beta*np.where(wm.alt==wm.ea,1,-1),wm.WMH) and np.allclose(wm.sWMH,wm.se)
    print('Validated WMH',len(wm),'absent',set(want.rsid)-set(wm.rsid))
    assert not z.duplicated(['chr','pos']).any() and not z.rsid.duplicated().any()
    z['MAP']=z.b_MAP/10;z['sMAP']=z.s_MAP/10;z['PP']=z.b_PP/10;z['sPP']=z.s_PP/10
    z['source']=np.where(z.wasWMH,'WMH',np.where(z.logp_MAP>=z.logp_PP,'MAP','PP'))
    z['ea']=z.alt;z['oa']=z.ref
    z=z.sort_values(['priority','rsid'],ascending=[False,True])
    geno=c.genotypes(z.idx)
    z['ld_valid']=[np.nanstd(geno[i])>0 and np.isfinite(geno[i]).sum()>=490 for i in z.idx]
    z=z[z.ld_valid].copy()
    assert np.all(z[~z.wasWMH].priority>sig)
    print('passing',len(z))
    w=z[z.wasWMH].copy()
    bp=z[(z.priority>sig)&(~z.pal|~z.af_MAP.between(.42,.58,inclusive='neither'))]
    # Calculate pairwise r2 exactly in the 503-person reference and skip any variant with an LD conflict.
    def greedy(variants,prior):
        held=[]
        accepted=[]
        tab=pd.concat([prior,variants]).drop_duplicates('rsid')
        for chrom,tmp in tab.groupby('chr'):
            idx=tmp.idx.to_numpy();pos=tmp.pos.to_numpy()
            g=np.stack([geno[i] for i in idx])
            assert not np.isnan(g).any()
            m=g-g.mean(axis=1)[:,None];m/=np.linalg.norm(m,axis=1)[:,None]
            current=[]
            for j in range(len(idx)):
                near=[k for k in current if abs(pos[k]-pos[j])<=10_000_000]
                if near and ((m[near]@m[j])**2 >= .001).any():continue
                current.append(j)
            accepted.extend(tmp.iloc[current].rsid.tolist())
        out=tab[tab.rsid.isin(accepted)]
        for chrom,tmp in out.groupby('chr'):
            g=np.stack([geno[i] for i in tmp.idx])
            if len(g)>1:
                dist=abs(np.subtract.outer(tmp.pos.to_numpy(),tmp.pos.to_numpy()))
                assert not ((np.corrcoef(g)**2>=.001)&(dist>0)&(dist<=10_000_000)).any()
        return out
    first=greedy(bp,bp.iloc[:0])
    second=greedy(bp,w)
    z['first']=z.rsid.isin(first.rsid);z['second']=z.rsid.isin(second.rsid)
    assert set(w.rsid)<=set(second.rsid)
    print('first and second',len(first),len(second),second.source.value_counts().to_dict(), 'both',sum(z['first']&z.second))
    print('WMH min info',z[z['first']|z.second].info_w.min())
    z.to_csv(RES/'eligible.tsv',sep='\t',index=False)
    z[z['first']|z.second].to_csv(RES/'instruments.tsv',sep='\t',index=False)
if __name__=='__main__':main()
