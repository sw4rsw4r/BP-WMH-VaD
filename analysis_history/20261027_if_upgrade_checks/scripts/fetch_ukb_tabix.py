"""Fetch UKB F01 instrument rows with a pure-Python tabix client.

pysam has no Windows wheel here. The harmonised summary file is bgzipped and
indexed, so each instrument is a small byte-range request rather than a 3.4 GB
download. GCST90473240 overlaps UK Biobank with the exposure studies.
"""

import json
import struct
import urllib.request
import zlib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
HIST = ROOT / "analysis_history" / "20261027_if_upgrade_checks"
OUT = HIST / "results" / "ukb_f01_tabix.tsv"
URL = (
    "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/"
    "GCST90473001-GCST90474000/GCST90473240/harmonised/GCST90473240.h.tsv.gz"
)
TBI = URL + ".tbi"
PAIRS = {
    "DBP": ROOT / "data" / "RData" / "VaD_DBP_gwas_iv.tsv",
    "SBP": ROOT / "data" / "RData" / "VaD_SBP_gwas_iv.tsv",
    "PP": ROOT / "data" / "RData" / "VaD_PP_gwas_iv.tsv",
    "WMH": ROOT / "data" / "RData" / "VaD_WMH_gwas_iv.tsv",
}
IVS = {
    "DBP": ROOT / "data" / "RData" / "DBP_gwas_ivs.tsv",
    "SBP": ROOT / "data" / "RData" / "SBP_gwas_ivs.tsv",
    "PP": ROOT / "data" / "RData" / "PP_gwas_ivs.tsv",
    "WMH": ROOT / "data" / "RData" / "WMH_gwas_ivs.tsv",
}


def reg2bins(beg, end):
    """0-based half-open bins, BAM/tabix scheme."""
    bins = [0]
    levels = ((26, 1), (23, 9), (20, 73), (17, 585), (14, 4681))
    for shift, base in levels:
        for k in range(beg >> shift, (end - 1) >> shift + 1 if end > beg else beg >> shift):
            bins.append(base + k)
    return bins


def parse_tbi(raw):
    if raw[:2] == b"\x1f\x8b":
        import gzip
        raw = gzip.decompress(raw)
    if raw[:4] != b"TBI\x01":
        raise RuntimeError(f"Unexpected index magic {raw[:4]!r}")
    n_ref, fmt, col_seq, col_beg, col_end, meta, skip, l_nm = struct.unpack_from("<8i", raw, 4)
    pos = 4 + 32
    names = raw[pos:pos + l_nm].split(b"\x00")
    names = [n.decode() for n in names if n]
    pos += l_nm
    refs = []
    for _ in range(n_ref):
        n_bin = struct.unpack_from("<i", raw, pos)[0]
        pos += 4
        bins = {}
        for _bin in range(n_bin):
            bin_id, n_chunk = struct.unpack_from("<Ii", raw, pos)
            pos += 8
            chunks = []
            for _chunk in range(n_chunk):
                start, end = struct.unpack_from("<QQ", raw, pos)
                pos += 16
                chunks.append((start, end))
            bins[bin_id] = chunks
        n_intv = struct.unpack_from("<i", raw, pos)[0]
        pos += 4
        linear = struct.unpack_from(f"<{n_intv}Q", raw, pos) if n_intv else ()
        pos += 8 * n_intv
        refs.append({"bins": bins, "linear": linear})
    return {
        "format": fmt,
        "col_seq": col_seq,
        "col_beg": col_beg,
        "col_end": col_end,
        "meta": meta,
        "skip": skip,
        "names": names,
        "refs": refs,
    }


def chunks_for(index, chrom, position):
    names = index["names"]
    if chrom not in names and ("chr" + chrom) in names:
        chrom = "chr" + chrom
    if chrom not in names:
        return []
    ref = index["refs"][names.index(chrom)]
    beg = position - 1
    end = position
    chosen = []
    min_off = 0
    linear = ref["linear"]
    if linear:
        slot = beg >> 14
        if slot < len(linear):
            min_off = linear[slot]
    for bin_id in reg2bins(beg, end):
        for start, stop in ref["bins"].get(bin_id, []):
            if stop > min_off:
                chosen.append((max(start, min_off), stop))
    if not chosen:
        fine = 4681 + (beg >> 14)
        chosen.extend(ref["bins"].get(fine, []))
    chosen.sort()
    merged = []
    for start, stop in chosen:
        if merged and start <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], stop))
        else:
            merged.append((start, stop))
    return merged


def http_range(url, start, end):
    req = urllib.request.Request(
        url,
        headers={"User-Agent": "dementia-mr-tabix", "Range": f"bytes={start}-{end - 1}"},
    )
    with urllib.request.urlopen(req, timeout=60) as resp:
        if resp.status not in (200, 206):
            raise RuntimeError(f"HTTP {resp.status}")
        if resp.status == 200:
            raise RuntimeError("Server ignored the byte range and would send the whole file.")
        return resp.read()


def inflate_bgzip(data, skip):
    out = []
    pos = 0
    skipped = 0
    while pos + 18 <= len(data):
        if data[pos:pos + 2] != b"\x1f\x8b":
            break
        decoder = zlib.decompressobj(31)
        try:
            chunk = decoder.decompress(data[pos:])
            chunk += decoder.flush()
        except zlib.error:
            break
        unused = decoder.unused_data
        used = len(data[pos:]) - len(unused)
        if used <= 0:
            break
        pos += used
        if skipped < skip:
            need = skip - skipped
            if len(chunk) <= need:
                skipped += len(chunk)
                continue
            chunk = chunk[need:]
            skipped = skip
        out.append(chunk)
    return b"".join(out)


def header_and_index():
    cache = HIST / "results" / "GCST90473240.h.tsv.gz.tbi"
    cache.parent.mkdir(exist_ok=True, parents=True)
    if not cache.exists() or cache.stat().st_size < 1000:
        urllib.request.urlretrieve(TBI, cache)
    index = parse_tbi(cache.read_bytes())
    # First bgzip block holds the column header.
    first = inflate_bgzip(http_range(URL, 0, 65536), 0)
    header = first.splitlines()[0].decode("utf-8", "replace").lstrip("#")
    return header, index


def load_targets():
    targets = {}
    for name, path in PAIRS.items():
        iv = IVS.get(name)
        if not path.exists() or iv is None or not iv.exists():
            print("missing", name, flush=True)
            continue
        drop = set()
        with iv.open() as handle:
            cols = {h: i for i, h in enumerate(handle.readline().rstrip("\n").split("\t"))}
            for line in handle:
                parts = line.rstrip("\n").split("\t")
                chrom = parts[cols["chrom_hg19"]].replace("chr", "")
                pos = int(float(parts[cols["pos_hg19"]]))
                if chrom == "19" and 44909039 <= pos <= 45912650:
                    drop.add(parts[cols["rsid"]])
        with path.open() as handle:
            cols = {h: i for i, h in enumerate(handle.readline().rstrip("\n").split("\t"))}
            for line in handle:
                parts = line.rstrip("\n").split("\t")
                rsid = parts[cols["rsid"]]
                if rsid in drop or rsid in targets:
                    continue
                targets[rsid] = {
                    "chrom": parts[cols["chrom"]].replace("chr", ""),
                    "pos": int(float(parts[cols["position"]])),
                }
    return targets


def fetch_one(index, chrom, pos):
    text = []
    for start, stop in chunks_for(index, chrom, pos):
        file_start = start >> 16
        file_end = stop >> 16
        if (stop & 0xFFFF) != 0:
            file_end += 65536
        if file_end <= file_start:
            file_end = file_start + 65536
        # Guard against a coarse bin that spans megabases of the file.
        if file_end - file_start > 2_000_000:
            print(f"skip huge range {chrom}:{pos} bytes {file_end - file_start}", flush=True)
            continue
        raw = http_range(URL, file_start, file_end)
        text.append(inflate_bgzip(raw, start & 0xFFFF).decode("utf-8", "replace"))
    return "".join(text)


def main():
    header, index = header_and_index()
    print("chromosomes", index["names"][:8], "n", len(index["names"]), flush=True)
    print("columns", header, flush=True)
    cols = header.split("\t")
    col = {name: i for i, name in enumerate(cols)}
    targets = load_targets()
    print("targets", len(targets), flush=True)
    probe = targets.get("rs3744020") or next(iter(targets.values()))
    print("probe", probe, "chunks", chunks_for(index, probe["chrom"], probe["pos"]), flush=True)
    sample = fetch_one(index, probe["chrom"], probe["pos"])
    print("PROBE TEXT", sample[:500].replace("\n", " | "), flush=True)
    if str(probe["pos"]) not in sample:
        raise RuntimeError("Probe SNP was not in the fetched block. Index offsets are wrong.")
    from concurrent.futures import ThreadPoolExecutor, as_completed

    def pull(item):
        rsid, snp = item
        blob = fetch_one(index, snp["chrom"], snp["pos"])
        for line in blob.splitlines():
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) <= col.get("base_pair_location", 1):
                continue
            pos = parts[col["base_pair_location"]] if "base_pair_location" in col else parts[1]
            if pos == str(snp["pos"]):
                return rsid, line
        return rsid, None

    found = 0
    OUT.parent.mkdir(parents=True, exist_ok=True)
    with OUT.open("w", encoding="utf-8") as handle, ThreadPoolExecutor(max_workers=8) as pool:
        handle.write("query_rsid\t" + header + "\n")
        futures = [pool.submit(pull, item) for item in targets.items()]
        for i, future in enumerate(as_completed(futures), start=1):
            try:
                rsid, line = future.result()
            except Exception as exc:
                print(f"fail {exc}", flush=True)
                continue
            if line:
                handle.write(rsid + "\t" + line + "\n")
                handle.flush()
                found += 1
            if i % 50 == 0:
                print(f"queried {i} found {found}", flush=True)
    print(f"DONE found {found} of {len(targets)}", flush=True)


if __name__ == "__main__":
    main()
