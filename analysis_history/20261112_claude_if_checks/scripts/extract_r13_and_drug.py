"""Rebuild FinnGen and WMH associations from local GRCh38 summary statistics.

Pair files are the fixed instrument list. Match on chromosome, position and both
alleles, never on rsID alone. All input alleles here are forward-strand. A
reverse-complement fallback would be ambiguous for A/T and C/G and can select
a different alternate allele at a multiallelic position.
"""
from concurrent.futures import ProcessPoolExecutor
import gzip
from pathlib import Path
import platform
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parents[1]
ROOT = HERE.parents[1]
OUT = HERE / "results"
GWAS = ROOT / "data" / "GWAS"
RDATA = ROOT / "data" / "RData"
HIST = ROOT / "analysis_history"
PROT = ROOT / "analysis" / "antihypertensive_proteome" / "results"
INST = HIST / "20260830_twostep_bp_wmh_vad_apoe_excl" / "results" / "instruments_used.tsv"
INPUT = {
    "R13": HIST / "20260830_b9d1_cis_finngen_svd" / "raw" / "finngen_R13_F5_VASCDEM.gz",
    "R12": GWAS / "finngen_R12_F5_VASCDEM.gz",
    "WMH": GWAS / "GCST90472808.h.tsv.gz",
}
GENES = ["ACE", "AGTR1", "ADRB1", "CACNA1C", "SLC12A3"]
BP = ("DBP", "SBP", "PP")
EXPECT = {"VaD": {"DBP": 446, "SBP": 441, "PP": 397, "WMH": 16},
          "WMH": {"DBP": 454, "SBP": 449, "PP": 403}}
KEY = ["chrom", "position", "effect", "other"]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def align(beta, alt, ref, effect, other):
    """Direct positions and ordered alleles are known, including palindromes."""
    alt, ref, effect, other = (a.upper() for a in (alt, ref, effect, other))
    if alt == ref or effect == other:
        return None, "fail"
    if (alt, ref) == (effect, other):
        return beta, "same"
    if (alt, ref) == (other, effect):
        return -beta, "flip"
    return None, "fail"


def instruments(outcome):
    frozen = pd.read_table(INST)
    frozen = frozen[(frozen.iv_set == "apoe_excluded") & (frozen.outcome == outcome)]
    frames = []
    for trait, n in EXPECT[outcome].items():
        pair = pd.read_table(RDATA / f"{outcome}_{trait}_gwas_iv.tsv")
        iv = pd.read_table(RDATA / f"{trait}_gwas_ivs.tsv")
        # Some historical IDs differ at the same position. The IV table supplies
        # the hg19 position for the original APOE exclusion, even in those cases.
        d = pair.merge(iv[KEY + ["chrom_hg19", "pos_hg19", "beta", "se", "eaf"]],
                       on=KEY, validate="1:1", suffixes=("", "_iv"))
        require(len(d) == len(pair), f"{outcome}/{trait}: missing exposure match")
        for a, b in [("bx", "beta_iv"), ("bxse", "se_iv"), ("exposure_eaf", "eaf")]:
            np.testing.assert_allclose(d[a], d[b], rtol=1e-10)
        apoe = (d.chrom_hg19 == 19) & d.pos_hg19.between(44_909_039, 45_912_650)
        d = d.loc[~apoe].sort_values("rsid").copy()
        require(len(d) == n and d.rsid.is_unique, f"{outcome}/{trait}: unexpected IV set")
        if trait != "PP":
            ref = frozen[frozen.exposure == trait].sort_values("rsid")
            require(list(ref.rsid) == list(d.rsid), f"{outcome}/{trait}: IV drift")
            for c in ("bx", "bxse", "beta", "se"):
                np.testing.assert_allclose(ref[c], d[c], rtol=1e-10)
        d["role"] = "twostep" if outcome == "VaD" else "first_step"
        d["exposure"] = trait
        d["gene"] = ""
        d["F_exp"] = (d.bx/d.bxse)**2
        frames.append(d)
    return pd.concat(frames, ignore_index=True)


def drug_instruments():
    cis = pd.read_table(PROT / "sbp_cis_instruments.tsv")
    cis = cis[cis.gene.isin(GENES)]
    d = cis.merge(pd.read_table(PROT / "instrument_grch38.tsv"), on="rsid", validate="m:1")
    require(len(d) == len(cis) and (d.chrom == d.chrom38).all(), "Missing GRCh38 drug coordinates")
    return pd.DataFrame(dict(role="drug", gene=d.gene, exposure="SBP_cis",
        chrom=d.chrom38, position=d.pos38, rsid=d.rsid, effect=d.ea, other=d.oa,
        bx=d.beta_sbp, bxse=d.se_sbp, exposure_eaf=d.eaf, F_exp=d.fstat,
        beta=np.nan, se=np.nan))


def scan(source, base):
    """Collect all rows at each target position, including distinct ALT alleles."""
    wanted = {f"{int(r.chrom)}\t{int(r.position)}".encode() for r in base.itertuples()}
    fields = (["chromosome", "base_pair_location", "effect_allele", "other_allele",
               "beta", "standard_error", "effect_allele_frequency", "rsid"]
              if source == "WMH" else
              ["chrom", "pos", "alt", "ref", "beta", "sebeta", "af_alt", "rsids"])
    raw = {}
    with gzip.open(INPUT[source], "rb") as f:
        header = f.readline().strip().lstrip(b"#").decode().split("\t")
        require(header[:2] == fields[:2], f"{source}: verify build and header")
        indices = [header.index(s) for s in fields[2:]]
        for line in f:
            key = line[:line.find(b"\t", line.find(b"\t") + 1)]
            if key in wanted:
                row = line.rstrip(b"\r\n").decode().split("\t")
                position = (int(row[0]), int(row[1]))
                raw.setdefault(position, []).append(tuple(row[i] for i in indices))
    return harmonize(source, base, raw)


def harmonize(source, base, raw):
    rows = []
    for r in base.itertuples(index=False):
        hits = raw.get((r.chrom, r.position), [])
        matched = []
        for ea, oa, beta, se, af, raw_id in hits:
            val, how = align(float(beta), ea, oa, r.effect, r.other)
            if how != "fail":
                eaf = float(af) if how == "same" else 1-float(af)
                matched.append((val, float(se), how, ea, oa, float(beta), float(af), eaf, raw_id))
        require(len(matched) == 1, f"{source}/{r.exposure}/{r.rsid}: {len(matched)} matches, expected 1")
        by, byse, how, ea, oa, beta, af, eaf, raw_id = matched[0]
        require(np.isfinite([r.bx, r.bxse, by, byse, eaf, r.exposure_eaf]).all() and
                byse > 0 and r.bxse > 0 and 0 < eaf < 1 and 0 < r.exposure_eaf < 1,
                f"Invalid data for {r.rsid}")
        pal = r.effect+r.other in ("CG","GC","AT","TA")
        gap = abs(eaf-r.exposure_eaf)
        if pal:
            require(gap < abs(1-eaf-r.exposure_eaf), f"{source}/{r.rsid}: ambiguous or inconsistent EAF")
        if source != "R13" and r.role != "drug":
            # R12 and first-step raw extraction must reproduce each stored pair.
            np.testing.assert_allclose([by, byse], [r.beta, r.se], rtol=1e-10)
        rows.append(dict(role=r.role, gene=r.gene, exposure=r.exposure, rsid=r.rsid,
             effect=r.effect, other=r.other, bx=r.bx, bxse=r.bxse, F_exp=r.F_exp,
             r12_beta_locked=r.beta if r.role=="twostep" else np.nan,
             r12_se_locked=r.se if r.role=="twostep" else np.nan,
             source=source, by=by, byse=byse, align=how, chrom=r.chrom, position=r.position,
             raw_id=raw_id, raw_effect=ea, raw_other=oa, raw_beta=beta, raw_eaf=af,
             exposure_eaf=r.exposure_eaf, aligned_eaf=eaf, eaf_gap=gap, palindromic=pal,
             near_half=bool(pal and (abs(eaf-.5)<=.08 or abs(r.exposure_eaf-.5)<=.08)),
             site_rows=len(hits)))
    print(source, "matched", len(rows), "outcome/IV pairs", flush=True)
    return pd.DataFrame(rows)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    drug = drug_instruments()
    vad = pd.concat([instruments("VaD"), drug], ignore_index=True)
    first = pd.concat([instruments("WMH"), drug], ignore_index=True)
    with ProcessPoolExecutor(max_workers=3) as pool:
        runs = [pool.submit(scan, src, first if src=="WMH" else vad) for src in INPUT]
        r13, r12, wmh = [j.result() for j in runs]
    # Verify the 2 releases used the exact same raw allele pair per exposure.
    for col in ("role", "gene", "exposure", "rsid", "effect", "other", "chrom", "position",
                "raw_effect", "raw_other"):
        require(r13[col].equals(r12[col]), f"R12/R13 mismatch in {col}")
    out = pd.concat([r13,r12,wmh], ignore_index=True)
    audit = out.groupby(["source", "role", "exposure"]).agg(n=("rsid","size"),
        n_palindromic=("palindromic","sum"), n_near_half=("near_half","sum"),
        max_eaf_gap=("eaf_gap","max"), n_multiallelic=("site_rows", lambda z: (z>1).sum()))
    audit.reset_index().to_csv(OUT / "harmonization_summary.tsv", sep="\t", index=False)
    print(audit.to_string())
    out.to_csv(OUT / "lookup_harmonized.tsv", sep="\t", index=False)
    print("Python", platform.python_version(), "pandas", pd.__version__, "numpy", np.__version__)


if __name__ == "__main__":
    main()
