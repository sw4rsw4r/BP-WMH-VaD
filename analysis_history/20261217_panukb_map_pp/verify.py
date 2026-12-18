from fetch_ukb import tb, RES
from metadata import D
import json, pandas as pd,numpy as np,hashlib
import gzip,sys,platform,scipy,polars
z=pd.read_table(RES/'matrix.tsv')
lines=[]
for source in json.loads((D/'source.json').read_text()):
    t=source['phenocode']
    ix=tb.parse_tbi((D/source['filename_tabix']).read_bytes())
    with gzip.open(D/source['filename'],'rt') as s:head=s.readline().strip().split('\t')
    k=[head.index(n+'_EUR') for n in ['af','beta','se','neglog10_pval','low_confidence']]
    n=0
    with (D/source['filename']).open('rb') as f:
        for row in z.itertuples():
            cand=set()
            for a,b in tb.chunks_for(ix,str(row.chr),row.pos):
                start=a>>16;end=(b>>16)+65536
                f.seek(start)
                for l in tb.inflate_bgzip(f.read(end-start),a&65535).decode().splitlines():
                    if l.startswith(f'{row.chr}\t{row.pos}\t{row.ref}\t{row.alt}\t'):cand.add(l)
            assert len(cand)==1,(t,row.rsid,len(cand))
            vals=next(iter(cand)).split('\t')
            assert vals[k[-1]]=='false'
            np.testing.assert_allclose([float(vals[i]) for i in k[:-1]],[getattr(row,m+t) for m in ['af_','b_','s_','logp_']],atol=1e-12)
            n+=1
    lines.append(f'{t}: {n} selected allele pairs, frequencies, beta, SE and -log10(P) checked via tabix. MD5 {source["md5_hex"]}')
for rel in ['R13','UKB']:
    a=pd.read_table(RES/'main.tsv').set_index('cohort').loc[rel]
    assert int(a.n_a)==sum(z['first'])
    assert int(a.n_b)==sum(z[rel].notna())
    assert int(a.n_wmh)==sum(z[rel].notna()&z.wasWMH)
    for bp in ['MAP','PP']:
        np.testing.assert_allclose(np.exp(a['a_'+bp]*np.log(a.WMH_OR)),a['indirect_'+bp])
    lines.append(f'{rel}: {int(a.n_b)} matched variants incl. {int(a.n_wmh)} WMH instruments; both indirect products checked.')
r=pd.read_table(RES/'R_check.tsv')
assert len(r)==46
for name in ['indirect_MAP','indirect_PP']:
    dif=(r[name+'.R']-r[name+'.py']).abs().max()
    assert dif<1e-5
    lines.append(f'{name}: max R vs Python delta over both cohorts, full data and chromosome deletions: {dif:.3g}')
lines.append(f'Python {platform.python_version()}, NumPy {np.__version__}, SciPy {scipy.__version__}, pandas {pd.__version__}, polars {polars.__version__}')
print('\n'.join(lines))
(RES/'verification.txt').write_text('\n'.join(lines)+'\n',encoding='utf8')
