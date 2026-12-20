"""Download public GWAS Catalog summary statistics approved by the author on 2026-12-16."""
import hashlib, time, urllib.request, sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[3] / "data/GWAS/external_20261216"
B = "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/"
FILES = [
    (B + "GCST007001-GCST008000/GCST007098/gera-dbp.tsv.gz", ROOT / "gera_dbp/gera-dbp.tsv.gz"),
    (B + "GCST007001-GCST008000/GCST007095/gera-sbp.tsv.gz", ROOT / "gera_sbp/gera-sbp.tsv.gz"),
    (B + "GCST90566001-GCST90567000/GCST90566691/harmonised/GCST90566691.h.tsv.gz", ROOT / "wmh_GCST90566691/GCST90566691.h.tsv.gz"),
    (B + "GCST90566001-GCST90567000/GCST90566691/harmonised/GCST90566691.h.tsv.gz-meta.yaml", ROOT / "wmh_GCST90566691/GCST90566691.h.tsv.gz-meta.yaml"),
    (B + "GCST90566001-GCST90567000/GCST90566691/harmonised/md5sum.txt", ROOT / "wmh_GCST90566691/md5sum.txt"),
    (B + "GCST90566001-GCST90567000/GCST90566691/GCST90566691.tsv.gz-meta.yaml", ROOT / "wmh_GCST90566691/raw-meta.yaml"),
]
for url, out in FILES:
    out.parent.mkdir(exist_ok=True, parents=True)
    if out.exists() and out.stat().st_size > 0:
        print("exists", out); continue
    tmp = out.with_suffix(out.suffix + ".part")
    req = urllib.request.Request(url, headers={"User-Agent": "academic-client"})
    h = hashlib.md5()
    with urllib.request.urlopen(req, timeout=120) as r, tmp.open("wb") as f:
        while True:
            b = r.read(1 << 20)
            if not b: break
            f.write(b); h.update(b)
    tmp.rename(out)
    print(time.strftime("%H:%M:%S"), out.name, out.stat().st_size, "md5", h.hexdigest(), flush=True)
