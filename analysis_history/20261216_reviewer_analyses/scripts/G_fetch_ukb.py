"""G. Byte-range lookup of UK Biobank ICD-10 F01 (GCST90473240, GRCh38) rows.

Reuses the pure-Python tabix client of 20261027_if_upgrade_checks. Only rows at
requested GRCh38 positions are kept; all alleles at a position are returned so
that matching on both alleles happens downstream. Usage:
    python -E -P G_fetch_ukb.py [extra_keys.tsv with chrom, position]
"""
import sys
sys.path.insert(0, r"G:/projects/dementia/analysis_history/20261216_reviewer_analyses/scripts")
sys.path.insert(0, r"G:/projects/dementia/analysis_history/20261027_if_upgrade_checks/scripts")
from concurrent.futures import ThreadPoolExecutor
from common import *
import fetch_ukb_tabix as tb

OUT = RES / "ukb_f01_rows.tsv"
MV = HIST / "20261215_bp_wmh_mvmr/results"


def targets():
    al = pd.read_table(MV / "aligned.tsv")
    hz = pd.read_table(HIST / "20261112_claude_if_checks/results/lookup_harmonized.tsv")
    hz = hz[hz.source == "R13"]
    keys = set(zip(al.chrom.astype(int), al.position.astype(int))) | set(zip(hz.chrom.astype(int), hz.position.astype(int)))
    for extra in sys.argv[1:]:
        e = pd.read_table(extra)
        keys |= set(zip(e.chrom.astype(int), e.position.astype(int)))
    return keys


def main():
    header, index = tb.header_and_index()
    cols = header.split("\t")
    keys = targets()
    done = set()
    if OUT.exists():
        old = pd.read_table(OUT, dtype={"query": str})
        done = set(old["query"])
    todo = [k for k in sorted(keys) if f"{k[0]}:{k[1]}" not in done]
    print("targets", len(keys), "to fetch", len(todo), flush=True)
    cache = {}

    def blob(chrom, pos):
        text = []
        for start, stop in tb.chunks_for(index, str(chrom), pos):
            fs, fe = start >> 16, (stop >> 16) + (65536 if stop & 0xFFFF else 0)
            if fe <= fs:
                fe = fs + 65536
            if fe - fs > 2_000_000:
                continue
            key = (fs, fe, start & 0xFFFF)
            if key not in cache:
                for attempt in range(5):
                    try:
                        cache[key] = tb.inflate_bgzip(tb.http_range(tb.URL, fs, fe), start & 0xFFFF).decode("utf-8", "replace")
                        break
                    except Exception as err:
                        if attempt == 4:
                            raise
                        __import__("time").sleep(5 * (attempt + 1))
            text.append(cache[key])
        return "".join(text)

    def pull(k):
        lines = [l for l in blob(*k).splitlines() if l and not l.startswith("#")]
        hits = [l for l in lines if l.split("\t")[1] == str(k[1]) and l.split("\t")[0] == str(k[0])]
        return k, hits

    new = OUT.exists()
    with OUT.open("a", encoding="utf-8") as h, ThreadPoolExecutor(6) as pool:
        if not new:
            h.write("query\t" + "\t".join(cols) + "\n")
        for i, (k, hits) in enumerate(pool.map(pull, todo), 1):
            for l in hits or ["\t".join([str(k[0]), str(k[1])] + ["NA"] * (len(cols) - 2))]:
                h.write(f"{k[0]}:{k[1]}\t{l}\n")
            if i % 100 == 0:
                print("fetched", i, flush=True)
                h.flush()
    print("done", flush=True)


if __name__ == "__main__":
    main()
