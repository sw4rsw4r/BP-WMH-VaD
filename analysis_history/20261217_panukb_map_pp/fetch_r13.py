from select_ivs import c,RES
import pandas as pd
d=pd.read_table(RES/'instruments.tsv')
d=d[d.second]
keys=set(zip(d.chrom,d.position))
fg=c.read_finngen(c.FINNGEN[('R13','VaD')],keys)
print('R13',len(fg),len(keys))
fg.to_csv(RES/'R13.tsv',sep='\t',index=False)
