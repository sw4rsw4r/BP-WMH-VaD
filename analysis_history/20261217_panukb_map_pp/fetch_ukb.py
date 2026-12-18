"""Fetch tabix blocks from the same GRCh38 F01 source GCST90473240. Cache per query."""
from select_ivs import c,HIST,RES
import pandas as pd,numpy as np
import sys,threading,requests,time,io
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0,str(HIST/'20261027_if_upgrade_checks/scripts'))
import fetch_ukb_tabix as tb
tx=threading.local()
def http(a,b):
    if not hasattr(tx,'s'):tx.s=requests.Session()
    for attempt in range(6):
        try:
            with tx.s.get(tb.URL,headers={'Range':f'bytes={a}-{b-1}'},timeout=(15,35)) as r:
                assert r.status_code==206 and r.headers['Content-Range'].startswith(f'bytes {a}-{b-1}/')
                assert len(r.content)==b-a
                return r.content
        except Exception as e:
            if attempt==5: raise
            time.sleep(1+2**attempt)
def pull(key):
    ch,p=key
    chunks=tb.chunks_for(index,str(ch),p)
    if not chunks:assert ch==4 and '4' not in index['names'] and 'chr4' not in index['names']
    hits=set()
    for st,en in chunks:
        a=st>>16
        b=(en>>16)+(65536 if en & 65535 else 0)
        if b<=a:b=a+65536
        assert b-a<8e6,(a,b)
        data=tb.inflate_bgzip(http(a,b),st&65535).decode(errors='replace')
        assert len(data)>0
        hits.update(l for l in data.splitlines() if l.startswith(f'{ch}\t{p}\t') and len(l.split('\t'))==len(cols))
    if not hits:hits.add('\t'.join([str(ch),str(p)]+['NA']*(len(cols)-2)))
    return ''.join(f'{ch}:{p}\t{line}\n' for line in sorted(hits))
if __name__=='__main__':
    d=pd.read_table(RES/'instruments.tsv')
    d=d[d.second]
    keys=set(zip(d.chrom,d.position))
    saved=RES/'ukb_raw.tsv'
    prior=HIST/'20261216_reviewer_analyses/results/ukb_f01_rows.tsv'
    if not saved.exists():
        old=pd.read_table(prior,dtype=str,keep_default_na=False)
        old[old['query'].isin([f'{ch}:{pos}' for ch,pos in keys]) & (old.beta!='NA')].to_csv(saved,sep='\t',index=False)
    done=pd.read_table(saved,dtype=str)
    new=[k for k in sorted(keys) if f'{k[0]}:{k[1]}' not in set(done['query'])]
    print(len(keys),'needed',len(new),'new lookups',flush=True)
    index=tb.parse_tbi((tb.HIST/'results/GCST90473240.h.tsv.gz.tbi').read_bytes())
    cols=tb.inflate_bgzip(http(0,65536),0).splitlines()[0].decode().lstrip('#').split('\t')
    assert cols==list(done.columns[1:])
    with saved.open('a',encoding='utf8') as h,ThreadPoolExecutor(8) as pool:
        for i,s in enumerate(pool.map(pull,new),1):
            h.write(s)
            if i%30==0:
                h.flush()
                print(i,len(new),time.ctime())
    z=pd.read_table(saved)
    assert z['query'].nunique()==len(keys)
    print('covered positions',z[z.beta.notna()]['query'].nunique(),len(keys))
    z=z[z.beta.notna()].rename(columns={'chromosome':'chrom','base_pair_location':'position','effect_allele':'alt','other_allele':'ref','standard_error':'se','effect_allele_frequency':'af_alt'})
    z[['chrom','position','alt','ref','beta','se','af_alt']].to_csv(RES/'UKB.tsv',sep='\t',index=False)
