"""Paired comparison at equal 10-mmHg increments, with distinct directions of BP change."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t

here=Path(__file__).resolve().parent
rows=[]
g=pd.read_table(here/'jackknife.tsv')
keys=['outcome','design','r_bp','r_bp_wmh']
for key,d in g.groupby(keys,sort=False):
    vals=d.pivot(index='omitted_chr',columns='contrast',values='log_indirect')
    assert vals.index.tolist()==list(range(23))
    diff=(vals.MAP_at_fixed_PP-vals.PP_at_fixed_MAP).to_numpy()
    se=diff[1:].std()*np.sqrt(21)
    D=d[d.contrast=='MAP_at_fixed_PP'].sort_values('omitted_chr')
    check=D.b.to_numpy()*(4*D.a_D.to_numpy()+D.a_S.to_numpy())/3
    np.testing.assert_allclose(diff,check,atol=1e-12)
    z=np.exp(diff[0]+np.array([0,-1,1])*t.ppf(.975,21)*se)
    rows.append(dict(**dict(zip(keys,key)),ratio=z[0],lo=z[1],hi=z[2],p=2*t.sf(abs(diff[0]/se),21),
                     jackknife_correlation_DBP_SBP_first=D.a_D.iloc[1:].corr(D.a_S.iloc[1:])))
out=pd.DataFrame(rows)
print(out.iloc[:2].to_string(index=False))
out.to_csv(here/'paired_comparison.tsv',sep='\t',index=False)
for c,d in pd.read_table(here/'sensitivity.tsv').groupby(['outcome','contrast']):
    print(c,'Lower bound >1:',sum(d.indirect_OR_lo>1),'of',len(d))

