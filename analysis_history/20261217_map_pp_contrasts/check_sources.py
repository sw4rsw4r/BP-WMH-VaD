"""Compare reported sample sizes and the published PP estimate on current BP instruments."""
from pathlib import Path
import csv, gzip, numpy as np, pandas as pd
here=Path(__file__).resolve().parent
base=here.parent/'20261215_bp_wmh_mvmr'/'results'
a=pd.read_table(base/'aligned.tsv')
s=pd.read_table(base/'bp_only_selection.tsv')
keys=a[a.rsid.isin(s.loc[s.keep,'rsid'])].drop_duplicates('rsid')
pairs={r.key.encode():(r.ea.upper(),r.oa.upper()) for r in keys.itertuples()}
assert len(pairs)==479
out=keys[['key','ea','oa','rsid','DBP','SBP']].copy()
for t in ['DBP','SBP','PP']:
    data={}
    with gzip.open(here.parents[1]/'data'/f'GWAS/Evangelou_30224653_{t}.txt.gz','rb') as fh:
        hdr=fh.readline().split()
        assert hdr[-2:]==[b'TotalSampleSize',b'N_effective']
        for b in fh:
            key=b.partition(b' ')[0]
            if key not in pairs:continue
            row=b.decode().strip().split()
            if len(row)!=9:continue
            p=tuple(q.upper() for q in row[1:3])
            if p==pairs[key]:sign=1
            elif p[::-1]==pairs[key]:sign=-1
            else:continue
            assert row[0] not in data
            data[row[0]]=(sign*float(row[4]),int(float(row[7])),int(float(row[8])))
    for j,n in enumerate(['b','N','Neff']):out[f'{n}_{t}']=out.key.map({k:v[j] for k,v in data.items()})
    print(t,len(data),out[f'N_{t}'].max(),flush=True)
    if t!='PP':np.testing.assert_allclose(out[t]*10,out['b_'+t],atol=1e-7)
out['PP_gap']=out.b_PP-(out.b_SBP-out.b_DBP)
print('Unequal nominal N',sum(out.N_SBP!=out.N_DBP),'Unequal effective N',sum(out.Neff_SBP!=out.Neff_DBP))
print('PP not within rounding error',sum(out.PP_gap.abs()>.00016),'of',out.PP_gap.count(),'median abs gap',out.PP_gap.abs().median())
out.to_csv(here/'sample_check.tsv',index=False,sep='\t')

