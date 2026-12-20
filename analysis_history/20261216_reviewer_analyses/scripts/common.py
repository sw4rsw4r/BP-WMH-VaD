"""Shared readers for the December 2026 reviewer analyses.

Positions: hg19 for Evangelou, GIGASTROKE and the 1000 Genomes EUR panel;
GRCh38 for FinnGen and the WMH GWAS. Variants are always matched on position
and both alleles; palindromic variants are additionally checked by frequency.
"""
from pathlib import Path
import gzip
import os
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
DATA = ROOT / "data"
LD_REF = Path(os.environ.get("BP_WMH_LD_REF", DATA / "ld_ref"))
HIST = ROOT / "analysis_history"
RUN = HIST / "20261216_reviewer_analyses"
RES = RUN / "results"
RES.mkdir(exist_ok=True, parents=True)
FG13 = HIST / "20260830_b9d1_cis_finngen_svd/raw"
GIGA = HIST / "20260830_b9d1_cis_gigastroke_vad_coloc/raw"
FINNGEN = {
    ("R12", "VaD"): DATA / "GWAS/finngen_R12_F5_VASCDEM.gz",
    ("R12", "Dementia"): DATA / "GWAS/finngen_R12_F5_DEMENTIA.gz",
    ("R13", "VaD"): FG13 / "finngen_R13_F5_VASCDEM.gz",
    ("R13", "Dementia"): FG13 / "finngen_R13_F5_DEMENTIA.gz",
    ("R13", "AD"): FG13 / "finngen_R13_G6_ALZHEIMER.gz",
    ("R13", "Stroke"): FG13 / "finngen_R13_I9_STR.gz",
}
STROKE = {"AS": GIGA / "GCST90104539_buildGRCh37.tsv.gz",
          "AIS": GIGA / "GCST90104540_buildGRCh37.tsv.gz",
          "SVS": GIGA / "GCST90104543_buildGRCh37.tsv.gz"}
COMP = str.maketrans("ACGT", "TGCA")
PAL = {"AT", "TA", "CG", "GC"}
APOE = (19, 44909039, 45912650)  # hg19, as in the manuscript


def orient(ea, oa, a1, a2, beta):
    """Return beta for effect allele ea given a record with effect allele a1."""
    if (a1, a2) == (ea, oa):
        return beta
    if (a1, a2) == (oa, ea):
        return -beta
    return np.nan


def read_finngen(path, keys):
    """keys: set of (chrom, pos38). Returns rows at those positions (all alleles)."""
    want = {f"{c}\t{p}\t".encode() for c, p in keys}
    out = []
    with gzip.open(path, "rb") as f:
        f.readline()
        for line in f:
            i = line.find(b"\t", line.find(b"\t") + 1)
            if line[:i + 1] in want:
                x = line.decode().rstrip("\n").split("\t")
                out.append((int(x[0].replace("X", "23")), int(x[1]), x[2], x[3], float(x[8]), float(x[9]), float(x[10])))
    return pd.DataFrame(out, columns=["chrom", "position", "ref", "alt", "beta", "se", "af_alt"])


def read_gigastroke(path, keys=None, pmax=None):
    """GRCh37. keys: set of (chr, pos19). pmax: also keep rows with p < pmax."""
    want = {f"{c}\t{p}\t".encode() for c, p in keys} if keys else set()
    out = []
    with gzip.open(path, "rb") as f:
        f.readline()
        for line in f:
            i = line.find(b"\t", line.find(b"\t") + 1)
            hit = line[:i + 1] in want
            if not hit and pmax is not None:
                x = line.split(b"\t")
                try:
                    hit = float(x[5]) < pmax
                except ValueError:
                    hit = False
            if hit:
                x = line.decode().rstrip("\n").split("\t")
                try:
                    out.append((int(x[0]), int(x[1]), x[9].upper(), x[10].upper(), float(x[2]), float(x[3]), float(x[4]), float(x[5])))
                except ValueError:
                    pass
    return pd.DataFrame(out, columns=["chr", "pos", "ea", "oa", "eaf", "beta", "se", "p"])


def read_evangelou(trait, keys):
    """hg19 chr:pos markers. Effects per 10 mmHg."""
    want = {f"{c}:{p}:".encode() for c, p in keys}
    out = []
    with gzip.open(DATA / f"GWAS/Evangelou_30224653_{trait}.txt.gz", "rb") as f:
        f.readline()
        for line in f:
            m = line.split(b" ", 1)[0]
            if m[:m.rfind(b":") + 1] in want:
                x = line.decode().split()
                c, p, _ = x[0].split(":")
                out.append((int(c), int(p), x[1].upper(), x[2].upper(), float(x[3]), float(x[4]) / 10, float(x[5]) / 10, float(x[6])))
    return pd.DataFrame(out, columns=["chr", "pos", "ea", "oa", "eaf", "beta", "se", "p"])


def read_wmh(keys=None, rsids=None, path=DATA / "GWAS/GCST90472808.h.tsv.gz"):
    """GRCh38 harmonised GWAS-SSF. keys: set of (chrom, pos38); rsids: set of rsIDs."""
    want = {f"{c}\t{p}\t".encode() for c, p in (keys or [])}
    rs = {r.encode() for r in (rsids or [])}
    out = []
    with gzip.open(path, "rb") as f:
        hdr = f.readline().decode().rstrip("\n").split("\t")
        ix = {k: i for i, k in enumerate(hdr)}
        for line in f:
            i = line.find(b"\t", line.find(b"\t") + 1)
            hit = line[:i + 1] in want
            if not hit and rs:
                x = line.split(b"\t")
                hit = x[ix["rsid"]] in rs or ("rs_id" in ix and x[ix["rs_id"]] in rs)
            if hit:
                x = line.decode().rstrip("\n").split("\t")
                try:
                    out.append((x[0], int(x[1]), x[2].upper(), x[3].upper(), float(x[4]), float(x[5]),
                                float(x[6]) if x[6] not in ("NA", "") else np.nan, float(x[7]),
                                x[ix["rsid"]], x[ix["rs_id"]] if "rs_id" in ix else ""))
                except ValueError:
                    pass
    d = pd.DataFrame(out, columns=["chrom", "position", "ea", "oa", "beta", "se", "eaf", "p", "rsid", "rs_id"])
    d["chrom"] = pd.to_numeric(d.chrom.replace({"X": "23"}), errors="coerce")
    return d


def bim_lookup(keys):
    """hg19 (chr,pos) -> rows of the 1000 Genomes EUR panel."""
    want = {(str(c), str(p)) for c, p in keys}
    rows = []
    with (LD_REF / "EUR.bim").open() as f:
        for i, line in enumerate(f):
            c, name, _, p, a1, a2 = line.split()
            if (c, p) in want:
                rows.append((int(c), int(p), name, a1, a2, i))
    return pd.DataFrame(rows, columns=["chr", "pos", "rsid", "a1", "a2", "idx"])


def genotypes(idx):
    ref = LD_REF / "EUR"
    n = sum(1 for line in ref.with_suffix(".fam").read_bytes().splitlines() if line.strip())
    size = (n + 3) // 4
    g = {}
    with ref.with_suffix(".bed").open("rb") as bed:
        assert bed.read(3) == b"\x6c\x1b\x01"
        for i in sorted(set(idx)):
            bed.seek(3 + i * size)
            b = np.frombuffer(bed.read(size), dtype=np.uint8)
            g[i] = np.array([0, np.nan, 1, 2])[((b[:, None] >> np.array([0, 2, 4, 6])) & 3).ravel()[:n]]
    return g


def r2(x, y):
    ok = np.isfinite(x + y)
    if ok.sum() < 50 or np.std(x[ok]) == 0 or np.std(y[ok]) == 0:
        return 1.0  # treat as linked when LD cannot be assessed
    return np.corrcoef(x[ok], y[ok])[0, 1] ** 2


def clump(d, geno, prior=None, r2max=0.001, window=10_000_000):
    """Greedy clumping. d needs chr, pos, idx, and is pre-sorted by priority.
    prior: rows already kept (chr, pos, idx) that new variants must not tag."""
    kept = [] if prior is None else list(prior[["chr", "pos", "idx"]].itertuples(index=False))
    keep = []
    for r in d.itertuples():
        ok = True
        for c, p, i in kept:
            if c == r.chr and abs(p - r.pos) <= window and r2(geno[i], geno[r.idx]) >= r2max:
                ok = False
                break
        keep.append(ok)
        if ok:
            kept.append((r.chr, r.pos, r.idx))
    return d[np.array(keep, dtype=bool)]
