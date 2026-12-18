"""LD pruning and specification of the entire analysis grid. No outcome estimates used for selection."""
from prepare import *
from collections import defaultdict

def choose(v,ld,traits):
    rows=v[v.source.isin(traits+['WMH'])].dropna(subset=traits+['WMH']).copy()
    rows['wmh_priority']=(rows.source=='WMH').astype(int)
    rows['score']=np.square(rows[traits].to_numpy()/rows[['s'+t for t in traits]].to_numpy()).max(axis=1)
    med=rows.source=='WMH'
    rows.loc[med,'score']=(rows.loc[med,'WMH']/rows.loc[med,'sWMH'])**2
    rows=rows.sort_values(['wmh_priority','score','rsid'],ascending=[False,False,True]).drop_duplicates(['chr','pos'])
    assert not rows.rsid.duplicated().any()
    conflicts=defaultdict(set)
    for a,b in ld.loc[(ld.r2>=.001),['snp1','snp2']].values:
        conflicts[a].add(b)
        conflicts[b].add(a)
    keep=set()
    decisions=[]
    for r in rows.itertuples():
        conflict=sorted(keep & conflicts[r.rsid])
        if not conflict:
            keep.add(r.rsid)
        decisions.append(dict(model='+'.join(traits),rsid=r.rsid,source=r.source,score=r.score,keep=not conflict,prior_in_LD=','.join(conflict)))
    rows=rows[rows.rsid.isin(keep)].copy()
    assert not ((ld.r2>=.001)&ld.snp1.isin(keep)&ld.snp2.isin(keep)).any()
    return rows,pd.DataFrame(decisions)

def main():
    v=pd.read_table(OUT/'aligned.tsv')
    ld=pd.read_table(OUT/'ld.tsv')
    mask=pd.read_table(HIST/'20260830_bp_indep_wmh_vad/results/instruments_used.tsv')
    risk=mask[mask.keep_unrestricted & (mask.bp_assoc_5e8|mask.in_17q2131)]
    assert len(risk)==6
    risk.to_csv(OUT/'bp_loci.tsv',sep='\t',index=False)
    sels=[]; dec=[]
    for t in [['DBP'],['SBP'],['DBP','SBP']]:
        model='+'.join(t)
        full,audit=choose(v,ld,t)
        dec.append(audit)
        wi=full[full.source=='WMH']
        bi=full[full.source!='WMH']
        print(model,'full',len(wi),len(bi))
        for grid in ['full','200','100','50','25','nonpal','screened','no17q']:
            d=full
            if grid.isnumeric():
                d=pd.concat([wi,bi.head(int(grid))])
            elif grid=='nonpal':
                d=d[~d.pal]
            elif grid=='screened':
                for site in risk.itertuples():
                    d=d[~((d.chr==site.chrom_hg19)&((d.pos-site.pos_hg19).abs()<=10_000_000))]
            elif grid=='no17q':
                d=d[~((d.chr==17)&d.pos.between(43000000,46000000))]
            sels.append(d.assign(model=model,grid=grid))
    pd.concat(dec).to_csv(OUT/'selection.tsv',sep='\t',index=False)
    pd.concat(sels).to_csv(OUT/'matrices.tsv',sep='\t',index=False)

if __name__=='__main__':main()
