"""Assemble harmonised exposure/outcome matrices by genomic position and alleles."""
from pathlib import Path
import gzip
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd

BASE = Path(__file__).resolve().parent
ROOT = BASE.parents[1]
DATA = ROOT/'data'
HIST = ROOT/'analysis_history'
HARMONIZED = HIST/'20261112_claude_if_checks/results/lookup_harmonized.tsv'
OUT = BASE/'results'
OUT.mkdir(exist_ok=True)
BP = ('DBP','SBP')

def rawbp(t,wanted):
    out=[]
    with gzip.open(DATA/f'GWAS/Evangelou_30224653_{t}.txt.gz','rb') as f:
        assert f.readline().startswith(b'MarkerName Allele1 Allele2 Freq1 Effect StdErr')
        for line in f:
            if line.split(b' ',1)[0] in wanted:
                m,a,b,freq,e,se,p,*_=line.decode().split()
                ch,pos,_=m.split(':')
                out.append([int(ch),int(pos),a.upper(),b.upper(),float(freq),float(e),float(se),float(p)])
    return pd.DataFrame(out,columns=['chr','pos','ea','oa','eaf','coef','se','p'])

def ld(d):
    target=set(zip(d.chr.astype(str).str.encode('ascii'),d.pos.astype(str).str.encode('ascii')))
    ref=DATA/'ld_ref/EUR'
    n=sum(1 for line in ref.with_suffix('.fam').read_bytes().splitlines() if line.strip())
    size=(n+3)//4
    geno={}
    needed=dict(zip(zip(d.chr,d.pos),d.rsid))
    with ref.with_suffix('.bim').open('rb') as bim, ref.with_suffix('.bed').open('rb') as bed:
        assert bed.read(3)==b'\x6c\x1b\x01'
        for i,line in enumerate(bim):
            c,name,_,p,*_=line.split()
            if (c,p) not in target or needed[(int(c),int(p))]!=name.decode():
                continue
            bed.seek(3+i*size)
            b=np.frombuffer(bed.read(size),dtype=np.uint8)
            geno[name.decode()]=np.array([0,np.nan,1,2])[((b[:,None] >> np.array([0,2,4,6])) & 3).ravel()[:n]]
    missing=set(d.rsid)-set(geno)
    assert not missing,missing
    pairs=[]
    for _,grp in d.groupby('chr'):
        ids=list(grp.sort_values('pos').itertuples())
        for i,s in enumerate(ids):
            for j in ids[i+1:]:
                if j.pos-s.pos>10_000_000: break
                x,y=geno[s.rsid],geno[j.rsid]
                ok=np.isfinite(x+y)
                pairs.append((s.rsid,j.rsid,j.pos-s.pos,ok.sum(),np.corrcoef(x[ok],y[ok])[0,1]**2))
    r=pd.DataFrame(pairs,columns=['snp1','snp2','distance','n','r2'])
    assert r.r2.notna().all()
    r.to_csv(OUT/'ld.tsv',sep='\t',index=False)

def prepare():
    # Use the corrected GRCh38 lookup for all three endpoints. The archived
    # November extraction did not contain R12 or first-step rows.
    z=pd.read_table(HARMONIZED)
    z=z[z.role.isin(['twostep','first_step']) & z.exposure.isin([*BP,'WMH'])]
    assert z['align'].isin(['same','flip']).all()
    assert np.isfinite(z[['by','byse']]).all().all() and (z.byse>0).all()
    # Start with matched R12 instruments. Require a WMH lookup for every BP instrument.
    mats=[]
    for t in [*BP,'WMH']:
        iv=pd.read_table(DATA/f'RData/{t}_gwas_ivs.tsv')
        v=iv[['rsid','chrom_hg19','pos_hg19','chrom','position','effect','other','beta','se','eaf']].rename(
            columns={'chrom_hg19':'chr','pos_hg19':'pos','effect':'ea','other':'oa'})
        v=v[~((v.chr==19)&v.pos.between(44909039,45912650))].copy()
        for ep in ['R12','R13']+(['WMH'] if t!='WMH' else []):
            role='first_step' if ep=='WMH' else 'twostep'
            m=z[(z.exposure==t)&(z.source==ep)&(z.role==role)][
                ['chrom','position','effect','other','bx','bxse','exposure_eaf','by','byse']].rename(
                columns={'effect':'ea','other':'oa','by':ep,'byse':'s'+ep})
            v=v.merge(m,on=['chrom','position','ea','oa'],validate='1:1')
            assert np.allclose(v.beta,v.bx)
            assert np.allclose(v.se,v.bxse) and np.allclose(v.eaf,v.exposure_eaf)
            v=v.drop(columns=['bx','bxse','exposure_eaf'])
        assert len(v)=={'DBP':445,'SBP':441,'WMH':16}[t], (t,len(v))
        if t=='WMH':
            v['WMH'],v['sWMH']=v.beta,v.se
        v['source']=t
        mats.append(v)
    alliv=pd.concat(mats,ignore_index=True)
    alliv['key']=alliv.chr.astype(str)+':'+alliv.pos.astype(str)+':SNP'
    targets=set(alliv.key.str.encode('ascii'))
    with ProcessPoolExecutor(max_workers=2) as pool:
        jobs={t:pool.submit(rawbp,t,targets) for t in BP}
        for t in BP:
            lookup=jobs[t].result()
            lookup.to_csv(OUT/f'raw_{t}.tsv',sep='\t',index=False)
            d=alliv.merge(lookup,on=['chr','pos'],how='left',validate='m:1',suffixes=['','_raw'])
            same=(d.ea==d.ea_raw)&(d.oa==d.oa_raw)
            flip=(d.ea==d.oa_raw)&(d.oa==d.ea_raw)
            sign=np.where(same,1,np.where(flip,-1,np.nan))
            alliv[t]=sign*d.coef/10
            alliv['s'+t]=d.se_raw/10
            alliv['freq_'+t]=np.where(flip,1-d.eaf_raw,d.eaf_raw)
            s=alliv.source==t
            assert np.allclose(alliv.loc[s,t]*10,d.loc[s,'beta'])
            assert np.allclose(alliv.loc[s,'s'+t]*10,d.loc[s,'se'])
    alliv['pal']=(alliv.ea+alliv.oa).isin(['AT','TA','CG','GC'])
    for t in BP:
        d=alliv[alliv.pal & alliv[t].notna()]
        assert ((d.eaf-d['freq_'+t]).abs()<(1-d.eaf-d['freq_'+t]).abs()).all()
    alliv.to_csv(OUT/'aligned.tsv',sep='\t',index=False)
    print(alliv.groupby('source')[['DBP','SBP','WMH','R12','R13']].count())
    print(alliv[alliv.DBP.isna()|alliv.SBP.isna()][['source','rsid','DBP','SBP']])
    ld(alliv.drop_duplicates(['chr','pos']))

if __name__=='__main__':prepare()
