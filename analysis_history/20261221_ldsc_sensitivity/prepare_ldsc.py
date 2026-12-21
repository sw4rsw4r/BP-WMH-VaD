"""Create LDSC-formatted inputs from the study GWAS files. Run with Python 3.12."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from urllib.request import urlopen
import argparse
import gzip
import polars as pl

HIST = Path(__file__).resolve().parent.parent
DATA = HIST.parent / 'data' / 'GWAS'
URL = ('https://raw.githubusercontent.com/JonJala/mtag/'
       '9e17f3cf1fbcf57b6bc466daefdc51fd0de3c5dc/ld_ref_panel/eur_w_ld_chr/')
c = pl.col


def reference(work):
    ld = work / 'eur_w_ld_chr'
    ld.mkdir(exist_ok=True)
    def fetch(i):
        for suffix in ['ldscore.gz', 'M_5_50']:
            dst = ld / f'{i}.l2.{suffix}'
            if not dst.exists():
                with urlopen(URL + dst.name, timeout=90) as r:
                    raw = r.read()
                if suffix == 'ldscore.gz':
                    assert gzip.decompress(raw).startswith(b'CHR')
                else:
                    assert int(raw) > 0
                dst.write_bytes(raw)
    with ThreadPoolExecutor(5) as pool:
        list(pool.map(fetch, range(1, 23)))
    df = pl.concat([pl.read_csv(ld / f'{i}.l2.ldscore.gz', separator='\t',
                   columns=['CHR','BP','SNP','MAF'],
                   schema_overrides={'CHR':pl.Int32,'BP':pl.Int32,'MAF':pl.Float64})
                   for i in range(1, 23)])
    df = df.rename({'CHR':'chr','BP':'pos'}).filter(
        (c('MAF')>=0.05) & ~((c('chr')==6) & c('pos').is_between(25000000,34000000)))
    return df.unique(['chr','pos'],keep='none').unique('SNP',keep='none').with_columns(
        pl.concat_str('chr',pl.lit(':'),'pos',pl.lit(':SNP')).alias('MarkerName'))


def align(d, ea, oa, af, delta):
    sign = pl.when((c(ea)==c('A1')) & (c(oa)==c('A2'))).then(1.).when(
        (c(ea)==c('A2')) & (c(oa)==c('A1'))).then(-1.).otherwise(0.)
    return d.filter((sign!=0) & ((c(af)-.5-sign*(c('freq_w')-.5)).abs()<delta)).with_columns(sign.alias('sign'))


def exposures():
    ref = reference(work)
    for t in ('DBP','SBP'):
        bp = pl.scan_csv(DATA/f'Evangelou_30224653_{t}.txt.gz',separator=' ',
              null_values=['NA','NaN','nan','.'],schema_overrides={
              'Effect':pl.Float64,'StdErr':pl.Float64,'Freq1':pl.Float64,'TotalSampleSize':pl.Float64}
              ).select('MarkerName','Allele1','Allele2','Freq1','Effect','StdErr','TotalSampleSize')
        b = bp.join(ref.select('MarkerName').lazy(),on='MarkerName',how='semi').collect(
              engine='streaming').unique('MarkerName',keep='none').drop_nulls()
        b = b.filter((c('StdErr')>0) & c('Freq1').is_between(.05,.95) &
              (c('TotalSampleSize')>.67*b['TotalSampleSize'].max()))
        b = b.select('MarkerName',c('Allele1').str.to_uppercase().alias('a'+t),
              c('Allele2').str.to_uppercase().alias('b'+t),c('Freq1').alias('f'+t),
              (c('Effect')/c('StdErr')).alias('raw'+t),c('TotalSampleSize').alias('N'+t))
        ref = ref.join(b,on='MarkerName')
    w = pl.scan_parquet(HIST/'20261217_panukb_map_pp/results/WMH.parquet').filter(
        (c('info_w')>=.9)&(c('sWMH')>0)).select(c('rs_w').alias('SNP'),'chrom',
        c('ea_w').alias('A1'),c('oa_w').alias('A2'),'freq_w','WMHraw','sWMH',c('n_w').alias('NWMH')
        ).join(ref.select('SNP').lazy(),on='SNP',how='semi').collect(engine='streaming').unique('SNP',keep='none')
    d = ref.join(w,on='SNP').filter((c('chr')==c('chrom')) &
        ~pl.concat_str('A1','A2').is_in(['AT','TA','CG','GC'])).drop_nulls()
    for t in ('DBP','SBP'):
        d = align(d,'a'+t,'b'+t,'f'+t,.05).with_columns((c('sign')*c('raw'+t)).alias(t))
    return d.with_columns((c('WMHraw')/c('sWMH')).alias('WMH'))


def write(d, t):
    z = d.sort('chr','pos').select('SNP','A1','A2',c('N'+t).cast(pl.Int64).alias('N'),c(t).alias('Z'))
    assert len(z)>400000 and z['SNP'].n_unique()==len(z) and z['N'].min()>0
    assert z['Z'].is_finite().all() and d['chr'].n_unique()==22
    print(t, len(z), z['N'].min(), z['N'].max(), flush=True)
    z.write_csv(work/f'{t}.sumstats',separator='\t')


def outcomes(d):
    for t, file, n in [('R13',HIST/'20260830_b9d1_cis_finngen_svd/raw/finngen_R13_F5_VASCDEM.gz',4254+471080),
                       ('R12',DATA/'finngen_R12_F5_VASCDEM.gz',3624+475484)]:
        s = pl.scan_csv(file,separator='\t',null_values=['NA','NaN','.'],schema_overrides={
            '#chrom':pl.String,'beta':pl.Float64,'sebeta':pl.Float64,'af_alt':pl.Float64}).select(
            c('#chrom').cast(pl.Int32,strict=False).alias('chr'),c('rsids').alias('SNP'),
            'alt','ref','beta','sebeta','af_alt').join(d.select('SNP').lazy(),on='SNP',how='semi'
            ).collect(engine='streaming').drop_nulls().unique('SNP',keep='none')
        f = align(d.join(s,on=['chr','SNP']),'alt','ref','af_alt',.15).filter(
            (c('sebeta')>0)&c('af_alt').is_between(.05,.95))
        write(f.with_columns((c('sign')*c('beta')/c('sebeta')).alias(t),pl.lit(n).alias('N'+t)), t)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('work',type=Path)
    work=parser.parse_args().work
    work.mkdir(exist_ok=True,parents=True)
    d=exposures()
    for t in ('DBP','SBP','WMH'):
        write(d,t)
    outcomes(d.select('SNP','chr','pos','A1','A2','freq_w'))
