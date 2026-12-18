# -*- coding: utf-8 -*-
"""Look up locked instruments in FinnGen R13 VaD, and drug-target SNPs in WMH and VaD."""
import gzip
from pathlib import Path

import pandas as pd

ROOT = Path(r"G:\projects\dementia")
OUT = ROOT / "analysis_history" / "20261112_claude_if_checks" / "results"
OUT.mkdir(parents=True, exist_ok=True)

INST = ROOT / "analysis_history" / "20260830_twostep_bp_wmh_vad_apoe_excl" / "results" / "instruments_used.tsv"
IV = {
    "DBP": ROOT / "data" / "RData" / "VaD_DBP_gwas_iv.tsv",
    "SBP": ROOT / "data" / "RData" / "VaD_SBP_gwas_iv.tsv",
    "WMH": ROOT / "data" / "RData" / "VaD_WMH_gwas_iv.tsv",
}
R13 = ROOT / "analysis_history" / "20260830_b9d1_cis_finngen_svd" / "raw" / "finngen_R13_F5_VASCDEM.gz"
R12 = ROOT / "data" / "GWAS" / "finngen_R12_F5_VASCDEM.gz"
WMH = ROOT / "data" / "GWAS" / "GCST90472808.h.tsv.gz"
DRUG = ROOT / "analysis" / "antihypertensive_proteome" / "results" / "sbp_cis_instruments.tsv"
GENES = ["ACE", "AGTR1", "ADRB1", "CACNA1C", "SLC12A3"]

COMP = str.maketrans("ACGT", "TGCA")


def align(beta, alt, ref, effect, other):
    alt, ref, effect, other = (x.upper() for x in (alt, ref, effect, other))
    pairs = {
        (effect, other): (beta, "same"),
        (other, effect): (-beta, "flip"),
        (effect.translate(COMP), other.translate(COMP)): (beta, "comp_same"),
        (other.translate(COMP), effect.translate(COMP)): (-beta, "comp_flip"),
    }
    return pairs.get((alt, ref), (None, "fail"))


inst = pd.read_csv(INST, sep="\t")
inst = inst[(inst.iv_set == "apoe_excluded") & (inst.outcome == "VaD") & (inst.exposure.isin(["DBP", "SBP", "WMH"]))]
rows = []
for exposure, path in IV.items():
    iv = pd.read_csv(path, sep="\t")
    sub = inst[inst.exposure == exposure][["rsid", "bx", "bxse", "beta", "se", "F_exp"]].merge(
        iv[["rsid", "effect", "other"]], on="rsid", how="inner"
    )
    sub["exposure"] = exposure
    sub["role"] = "twostep"
    sub["gene"] = ""
    rows.append(sub)
    print(exposure, "locked", (inst.exposure == exposure).sum(), "with alleles", len(sub))

drug = pd.read_csv(DRUG, sep="\t")
drug = drug[drug.gene.isin(GENES)].copy()
drug_rows = pd.DataFrame({
    "rsid": drug.rsid,
    "bx": drug.beta_sbp,
    "bxse": drug.se_sbp,
    "beta": pd.NA,
    "se": pd.NA,
    "F_exp": drug.fstat,
    "effect": drug.ea,
    "other": drug.oa,
    "exposure": "SBP_cis",
    "role": "drug",
    "gene": drug.gene,
})
base = pd.concat(rows + [drug_rows], ignore_index=True)
wanted = {}
for rec in base.itertuples(index=False):
    wanted.setdefault(rec.rsid, []).append(rec)
print("unique rsids", len(wanted))


def scan_finngen(path, label):
    hit = {}
    n = 0
    with gzip.open(path, "rt") as handle:
        header = handle.readline().rstrip("\n").lstrip("#").split("\t")
        col = {name: i for i, name in enumerate(header)}
        for line in handle:
            n += 1
            parts = line.rstrip("\n").split("\t")
            ids = parts[col["rsids"]].split(",")
            keep = [rs for rs in ids if rs in wanted]
            if not keep:
                continue
            for rs in keep:
                hit[rs] = {
                    "ref": parts[col["ref"]],
                    "alt": parts[col["alt"]],
                    "beta_alt": float(parts[col["beta"]]),
                    "sebeta": float(parts[col["sebeta"]]),
                    "pval": float(parts[col["pval"]]),
                    "af_alt": float(parts[col["af_alt"]]),
                }
            if len(hit) == len(wanted):
                break
    print(label, "scanned", n, "found", len(hit))
    return hit


def scan_wmh(path):
    hit = {}
    drug_ids = {rs for rs, recs in wanted.items() if any(r.role == "drug" for r in recs)}
    n = 0
    with gzip.open(path, "rt") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        col = {name: i for i, name in enumerate(header)}
        rsid_col = "hm_rsid" if "hm_rsid" in col else "rsid"
        print("WMH rsid col", rsid_col, "ncols", len(header))
        for line in handle:
            n += 1
            parts = line.rstrip("\n").split("\t")
            rs = parts[col[rsid_col]]
            if rs not in drug_ids:
                continue
            ea_col = "hm_effect_allele" if "hm_effect_allele" in col else "effect_allele"
            oa_col = "hm_other_allele" if "hm_other_allele" in col else "other_allele"
            beta_col = "hm_beta" if "hm_beta" in col else "beta"
            se_col = "hm_standard_error" if "hm_standard_error" in col else "standard_error"
            hit[rs] = {
                "alt": parts[col[ea_col]],
                "ref": parts[col[oa_col]],
                "beta_alt": float(parts[col[beta_col]]),
                "sebeta": float(parts[col[se_col]]),
            }
            if len(hit) == len(drug_ids):
                break
    print("WMH scanned", n, "found", len(hit), "of", len(drug_ids))
    return hit


r13 = scan_finngen(R13, "R13")
r12 = scan_finngen(R12, "R12")
wmh = scan_wmh(WMH)

out_rows = []
for rs, recs in wanted.items():
    for rec in recs:
        for source, table in (("R13", r13), ("R12", r12), ("WMH", wmh)):
            if source == "WMH" and rec.role != "drug":
                continue
            if source == "R12" and rec.role != "drug":
                continue
            found = table.get(rs)
            if found is None:
                by, how = None, "missing"
                se = None
            else:
                by, how = align(found["beta_alt"], found["alt"], found["ref"], rec.effect, rec.other)
                se = found["sebeta"]
            out_rows.append({
                "role": rec.role,
                "gene": rec.gene,
                "exposure": rec.exposure,
                "rsid": rs,
                "effect": rec.effect,
                "other": rec.other,
                "bx": rec.bx,
                "bxse": rec.bxse,
                "F_exp": rec.F_exp,
                "r12_beta_locked": rec.beta,
                "r12_se_locked": rec.se,
                "source": source,
                "by": by,
                "byse": se,
                "align": how,
            })

out = pd.DataFrame(out_rows)
out.to_csv(OUT / "lookup_harmonized.tsv", sep="\t", index=False)
print(out.groupby(["role", "source", "align"]).size())
print("wrote", OUT / "lookup_harmonized.tsv")
