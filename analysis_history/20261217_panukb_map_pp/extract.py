"""Read both complete verified Pan-UKB files. Preserve full QC-passing EUR autosomal SNPs MAF >= 0.01."""
from metadata import D
import io,gzip,time,json,hashlib,os,sys
os.environ.setdefault("POLARS_MAX_THREADS","5")
import polars as pl
from pathlib import Path
HERE=Path(__file__).parent.resolve()
RES=HERE/'results'
RES.mkdir(exist_ok=True)
def run(r):
    t=r['phenocode'];path=D/r['filename']
    for k in range(240):
        if path.is_file():break
        time.sleep(5)
    assert path.stat().st_size==int(r['size_in_bytes'])
    with path.open('rb') as fd: assert hashlib.file_digest(fd,'md5').hexdigest()==r['md5_hex']
    print('extract',t,time.ctime())
    renamed=['chr','pos','ref','alt','af_'+t,'b_'+t,'s_'+t,'logp_'+t,'low']
    cols=['chr','pos','ref','alt','af_EUR','beta_EUR','se_EUR','neglog10_pval_EUR','low_confidence_EUR']
    chunks=[];n=0
    with gzip.open(path,'rb') as f:
        head=f.readline()
        assert all(c in head.decode().strip().split('\t') for c in cols)
        while True:
            blob=f.read(2**25)
            if not blob:break
            if not blob.endswith(b'\n'):blob+=f.readline()
            x=pl.read_csv(head+blob,separator='\t',columns=cols,null_values='NA',
                   schema_overrides={**dict.fromkeys(head.decode().strip().split('\t'),pl.String),'pos':pl.Int32,**dict.fromkeys(cols[4:-1],pl.Float64)})
            x.columns=renamed;n+=len(x)
            x=x.filter((pl.col('low')=='false') & (pl.col('s_'+t)>0) & pl.col('af_'+t).is_between(.01,.99) & pl.col('chr').is_in([str(i) for i in range(1,23)]) & pl.col('ref').is_in(list('ATGC')) & pl.col('alt').is_in(list('ATGC'))).drop('low').drop_nulls().with_columns(pl.col('chr').cast(pl.Int32))
            chunks.append(x)
            if len(chunks)%40==0: print(t,n,time.ctime())
    df=pl.concat(chunks).rechunk()
    print(t,n,'pass',len(df),time.ctime())
    assert n>1e7 and len(df)>4e6
    df.write_parquet(RES/f'{t}.parquet')
    return {'trait':t,'total':n,'pass':len(df)}
if __name__=='__main__':
    jobs=json.loads((D/'source.json').read_text())
    counts=[run(r) for r in jobs if len(sys.argv)==1 or r['phenocode'] in sys.argv[1:]]
    (RES/'counts.json').write_text(json.dumps(counts,indent=2))
