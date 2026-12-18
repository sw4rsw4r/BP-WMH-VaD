"""Decompose instrument-set sensitivity and check strict projected AR model compatibility."""
from fit import RES,BP,select,CI,grid
from weak.ar_projection import analyze,argmin
import numpy as np, pandas as pd
from scipy.stats import chi2
j=pd.read_table(RES/'jackknife.tsv')
out=[]
for rel in ('R13','UKB'):
    df=j[j.cohort==rel]
    def get(label,s):
        v=df[df.label==label].sort_values('omitted')
        return v.set_index("omitted")[s].reindex(omits,fill_value=v[s].iloc[0]).to_numpy()
    for fst,snd in [('main','main'),('main','top100'),('top100','main'),('top100','top100'),('main','top200'),('top200','main'),('top200','top200')]:
        omits=sorted(set(df[df.label.isin([fst,snd])].omitted))
        v={'cohort':rel,'stage1':fst,'stage2':snd}
        for t in BP:
            CI(v,'indirect_'+t,get(fst,'a_'+t)*get(snd,'b'))
        out.append(v)
sub=pd.DataFrame(out)
print(sub.iloc[:,:6].round(6).to_string(index=False))
sub.to_csv(RES/'stage_split.tsv',sep='\t',index=False)
ar=[]
R=next(grid())[1]
for rel in ['R13','UKB']:
    for label in ['main','top100']:
        a,d=select(label,rel)
        names=BP+['WMH']
        sy=d['s'+rel].to_numpy();y=d[rel].to_numpy()/sy
        x=d[names].to_numpy()/sy[:,None]
        sx=d[['s'+n for n in names]].to_numpy()/sy[:,None]
        cov=R[None,:,:]*sx[:,:,None]*sx[:,None,:]
        vals=dict(cohort=rel,label=label,n=len(d))
        theta,q=argmin(x,y,cov)
        vals.update(qmin=q,critical=chi2.ppf(.95,len(d)),q_p=chi2.sf(q,len(d)-3))
        if q<vals['critical']:
            vals.update(analyze(x,y,cov))
            vals['status']='nonempty'
        else:vals['status']='empty'
        ar.append(vals)
        print(vals)
pd.DataFrame(ar).to_csv(RES/'strict_AR.tsv',sep='\t',index=False)
