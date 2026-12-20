from pathlib import Path
from urllib.request import urlopen, Request
import gzip,io,csv,json
D=Path(__file__).resolve().parents[2]/'data/GWAS/pan_ukb_20261217'
prefix="https://pan-ukb-us-east-1.s3.amazonaws.com/"
if __name__=='__main__':
    D.mkdir(parents=True, exist_ok=True)
    data=urlopen(prefix+"sumstats_release/phenotype_manifest.tsv.bgz",timeout=40).read()
    (D/'phenotype_manifest.tsv.bgz').write_bytes(data)
    rows=[r for r in csv.DictReader(io.StringIO(gzip.decompress(data).decode()),delimiter='\t') if r['phenocode'] in ['MAP','PP'] and r['modifier']=='auto_medadj_raw' and r['pheno_sex']=='both_sexes']
    assert len(rows)==2
    (D/'source.json').write_text(json.dumps(rows,indent=2))
    for r in rows:
        print({k:v for k,v in r.items() if k in ['description_more','phenocode','n_cases_EUR'] or k in list(r.keys())[-8:]})
        url=prefix+next(v for v in r.values() if v.startswith('s3://') and not v.endswith('tbi')).split('amazonaws.com/')[-1].split('s3://pan-ukb-us-east-1/')[-1]
        print(url)
        with urlopen(Request(url,headers={"Range":"bytes=0-65535"}),timeout=20) as f:
            print(f.getheader("Content-Range"))
            if r['phenocode']=='MAP':
                x=gzip.GzipFile(fileobj=f)
                print(x.readline().decode()[:1600]); print(x.readline().decode()[:750])
