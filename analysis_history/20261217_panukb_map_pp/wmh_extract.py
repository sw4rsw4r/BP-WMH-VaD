from extract import RES,D
import polars as pl,hashlib, gzip
import json
from pathlib import Path
src=D.parent/'GCST90472808.h.tsv.gz'
with src.open('rb') as f:assert hashlib.file_digest(f,'md5').hexdigest()=='4d2cff5912da1217efe9ef1860618ed6'
cols=['chromosome','base_pair_location','effect_allele','other_allele','beta','standard_error','effect_allele_frequency','rsid','rs_id','info','n']
with gzip.open(src,'rb') as f:
    h=f.readline();print(h)
    chunks=[]
    while True:
        blob=f.read(2**25)
        if not blob:break
        if not blob.endswith(b'\n'):blob+=f.readline()
        x=pl.read_csv(h+blob,separator='\t',columns=cols,null_values='NA',schema_overrides={**dict.fromkeys(h.decode().strip().split('\t'),pl.String),'base_pair_location':pl.Int32,'beta':pl.Float64,'standard_error':pl.Float64,'effect_allele_frequency':pl.Float64,'info':pl.Float64,'n':pl.Float64})
        x=x.filter(pl.col('chromosome').is_in([str(i) for i in range(1,23)]) & pl.col('effect_allele').is_in(list('ATGC')) & pl.col('other_allele').is_in(list('ATGC'))).with_columns(pl.col('chromosome').cast(pl.Int32))
        chunks.append(x)
df=pl.concat(chunks).select(cols)
df.columns=['chrom','position','ea_w','oa_w','WMHraw','sWMH','freq_w','rs_w','rs2_w','info_w','n_w']
print(df.head(3),len(df))
df.write_parquet(RES/'WMH.parquet')
