"""Stream UKB WGS ICD-10 F01 summary statistics and keep manuscript instrument rsIDs."""

import gzip
import urllib.request
from pathlib import Path

ROOT = Path(r"G:\projects\dementia")
HIST = ROOT / "analysis_history" / "20261027_if_upgrade_checks"
RSIDS = set((HIST / "instrument_rsids.txt").read_text().split())
URL = (
    "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/"
    "GCST90473001-GCST90474000/GCST90473240/harmonised/GCST90473240.h.tsv.gz"
)
OUT = HIST / "results" / "ukb_f01_instrument_lookup.tsv"
OUT.parent.mkdir(parents=True, exist_ok=True)

print(f"rsids {len(RSIDS)}", flush=True)
req = urllib.request.Request(URL, headers={"User-Agent": "dementia-mr-lookup"})
found = 0
with urllib.request.urlopen(req, timeout=120) as resp, gzip.GzipFile(fileobj=resp) as gz, OUT.open("w", encoding="utf-8") as out:
    header = gz.readline().decode("utf-8", "replace").rstrip("\n")
    cols = header.split("\t")
    rsid_i = cols.index("rsid") if "rsid" in cols else cols.index("rs_id")
    out.write(header + "\n")
    n = 0
    for raw in gz:
        n += 1
        if n % 2000000 == 0:
            print(f"scanned {n} found {found}", flush=True)
        line = raw.decode("utf-8", "replace")
        rsid = line.split("\t", rsid_i + 1)[rsid_i]
        if rsid in RSIDS:
            out.write(line if line.endswith("\n") else line + "\n")
            found += 1
            if found == len(RSIDS):
                break
print(f"DONE scanned_until_complete found {found}", flush=True)
