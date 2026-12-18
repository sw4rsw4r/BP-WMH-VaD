"""Match chromosome, position, both forward-strand alleles. Exclude ambiguous palindrome
frequencies and allele-frequency discrepancies, without selection on outcome effects."""
from select_ivs import RES
import pandas as pd,numpy as np
d=pd.read_table(RES/'instruments.tsv')
for rel in ['R13','UKB']:
    e=pd.read_table(RES/(rel+'.tsv')).rename(columns={'ref':'refy','alt':'alty'})
    u=d[d.second][['rsid','chrom','position','ea','oa','af_MAP','pal','source']].merge(e,on=['chrom','position'],how='left')
    sign=np.where((u.ea==u.alty)&(u.oa==u.refy),1,np.where((u.ea==u.refy)&(u.oa==u.alty),-1,0))
    u['sign']=sign
    u['af_'+rel]=np.where(sign==1,u.af_alt,1-u.af_alt)
    u['gap']=(u.af_MAP-u['af_'+rel]).abs()
    u['pass']=((sign!=0)&(u.se>0)&np.isfinite(u.beta)&(u.gap<.20)&(~u.pal|((u.gap<.10)&(u.gap<(1-u.af_MAP-u['af_'+rel]).abs()))))
    u[rel]=u.beta*sign;u['s'+rel]=u.se
    print(rel,'positions',u[u.beta.notna()].rsid.nunique(),'allele matches',sum(sign!=0),'freq fail',len(u[(sign!=0)&~u['pass']]),'retained',sum(u['pass']))
    print('WMH excluded',set(u[u.source=='WMH'].rsid)-set(u[u['pass']].rsid))
    print('large gaps',u[(sign!=0)&(u.gap>.1)][['rsid','pal','gap','source']].to_string(index=False)[:400])
    u.to_csv(RES/f'{rel}_harmonize.tsv',sep='\t',index=False)
    u=u[u['pass']].copy()
    assert u.rsid.nunique()==len(u)
    d=d.merge(u[['rsid',rel,'s'+rel,'af_'+rel]],on='rsid',how='left',validate='1:1')
print('common',len(d.dropna(subset=['R13','UKB'])))
d.to_csv(RES/'matrix.tsv',sep='\t',index=False)
