"""UK Biobank ICD-10 F01 sensitivity for the fixed APOE-excluded instruments.

GCST90473240 overlaps UK Biobank with the blood-pressure and WMH studies, so
this is not an independent replication and it does not replace MVP. Instruments
are not reselected from the UKB results.
"""

import math
from pathlib import Path

import numpy as np

ROOT = Path(r"G:\projects\dementia")
HIST = ROOT / "analysis_history" / "20261027_if_upgrade_checks"
OUT = HIST / "results"
URL = (
    "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/"
    "GCST90473001-GCST90474000/GCST90473240/harmonised/GCST90473240.h.tsv.gz"
)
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
COMP = str.maketrans("ACGT", "TGCA")


def orient(beta, ea, oa, want_ea, want_oa):
    ea, oa = ea.upper(), oa.upper()
    want_ea, want_oa = want_ea.upper(), want_oa.upper()
    if ea == want_ea and oa == want_oa:
        return beta
    if ea == want_oa and oa == want_ea:
        return -beta
    if any(len(x) != 1 or x not in "ACGT" for x in (ea, oa, want_ea, want_oa)):
        return None
    if {ea, oa} <= {"A", "T"} or {ea, oa} <= {"C", "G"}:
        return None
    cea, coa = ea.translate(COMP), oa.translate(COMP)
    if cea == want_ea and coa == want_oa:
        return beta
    if cea == want_oa and coa == want_ea:
        return -beta
    return None


def apoe_ids(path):
    out = set()
    with path.open() as handle:
        header = handle.readline().rstrip("\n").split("\t")
        col = {name: i for i, name in enumerate(header)}
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            chrom = parts[col["chrom_hg19"]].replace("chr", "")
            pos = int(float(parts[col["pos_hg19"]]))
            if chrom == "19" and 44909039 <= pos <= 45912650:
                out.add(parts[col["rsid"]])
    return out


def read_pair(path, drop):
    rows = []
    with path.open() as handle:
        header = handle.readline().rstrip("\n").split("\t")
        col = {name: i for i, name in enumerate(header)}
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            rsid = parts[col["rsid"]]
            if rsid in drop:
                continue
            rows.append({
                "rsid": rsid,
                "chrom": parts[col["chrom"]].replace("chr", ""),
                "pos": int(float(parts[col["position"]])),
                "ea": parts[col["effect"]],
                "oa": parts[col["other"]],
                "bx": float(parts[col["bx"]]),
                "bxse": float(parts[col["bxse"]]),
                "fg_by": float(parts[col["beta"]]),
                "fg_byse": float(parts[col["se"]]),
            })
    return rows


def ivw(bx, bxse, by, byse, scale=1.0):
    bx = np.asarray(bx, dtype=float)
    bxse = np.asarray(bxse, dtype=float)
    by = np.asarray(by, dtype=float)
    byse = np.asarray(byse, dtype=float)
    ok = np.isfinite(bx) & np.isfinite(bxse) & np.isfinite(by) & np.isfinite(byse)
    ok &= (bxse > 0) & (byse > 0)
    bx, by, byse = bx[ok], by[ok], byse[ok]
    if int(ok.sum()) < 3:
        return {"n": int(ok.sum()), "log_or": float("nan"), "se": float("nan"),
                "lo": float("nan"), "hi": float("nan"), "p": float("nan"), "q": float("nan")}
    w = 1.0 / byse ** 2
    # Divide the exposure beta by the reporting unit (10 mm Hg, or 1 SD).
    theta = float(np.sum((bx / scale) * by * w) / np.sum((bx / scale) ** 2 * w))
    se_fixed = scale / math.sqrt(float(np.sum(bx ** 2 * w)))
    resid = by - (theta / scale) * bx
    q = float(np.sum(resid ** 2 * w))
    df = int(ok.sum()) - 1
    phi = max(1.0, q / df) if df > 0 else 1.0
    se = math.sqrt(phi) * se_fixed
    z = theta / se
    p = math.erfc(abs(z) / math.sqrt(2.0))
    return {
        "n": int(ok.sum()), "log_or": theta, "se": se,
        "lo": theta - 1.96 * se, "hi": theta + 1.96 * se, "p": p, "q": q,
    }


def product(a, sea, b, seb, total, setot):
    ind = a * b
    se = math.sqrt(a ** 2 * seb ** 2 + b ** 2 * sea ** 2)
    prop = ind / total if total != 0 else float("nan")
    se_prop = math.sqrt(se ** 2 / total ** 2 + ind ** 2 * setot ** 2 / total ** 4)
    z = ind / se
    return {
        "indirect_log": ind, "indirect_se": se,
        "indirect_lo": ind - 1.96 * se, "indirect_hi": ind + 1.96 * se,
        "indirect_p": math.erfc(abs(z) / math.sqrt(2.0)),
        "indirect_OR": math.exp(ind),
        "prop": prop, "prop_lo": prop - 1.96 * se_prop, "prop_hi": prop + 1.96 * se_prop,
    }


def meta(a, sea, b, seb):
    w1, w2 = 1.0 / sea ** 2, 1.0 / seb ** 2
    est = (a * w1 + b * w2) / (w1 + w2)
    se = math.sqrt(1.0 / (w1 + w2))
    q = (a - est) ** 2 * w1 + (b - est) ** 2 * w2
    p_q = math.exp(-0.5 * q)  # df = 1, chi-square survival for a reportable tail
    # Exact df=1 survival: erfc(sqrt(q/2))
    p_q = math.erfc(math.sqrt(q / 2.0))
    z = est / se
    return {
        "log_or": est, "se": se, "lo": est - 1.96 * se, "hi": est + 1.96 * se,
        "p": math.erfc(abs(z) / math.sqrt(2.0)), "Q": q, "Q_p": p_q,
        "OR": math.exp(est), "OR_lo": math.exp(est - 1.96 * se), "OR_hi": math.exp(est + 1.96 * se),
    }


def fetch_ukb(snps):
    path = OUT / "ukb_f01_tabix.tsv"
    found = {}
    missed_allele = 0
    with path.open(encoding="utf-8") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        col = {name: i for i, name in enumerate(header)}
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            rsid = parts[col["query_rsid"]] if "query_rsid" in col else parts[0]
            snp = snps.get(rsid)
            if snp is None:
                continue
            beta = orient(
                float(parts[col["beta"]]),
                parts[col["effect_allele"]],
                parts[col["other_allele"]],
                snp["ea"], snp["oa"],
            )
            if beta is None:
                missed_allele += 1
                continue
            se = float(parts[col["standard_error"]])
            if not math.isfinite(beta) or not math.isfinite(se) or se <= 0:
                continue
            found[rsid] = (beta, se, float(parts[col["p_value"]]))
    print(f"UKB oriented {len(found)} of {len(snps)}; allele mismatches {missed_allele}", flush=True)
    return found


def main():
    snps = {}
    pairs = {}
    for name, path in PAIRS.items():
        if not path.exists():
            print("missing", path, flush=True)
            continue
        rows = read_pair(path, apoe_ids(IVS[name]))
        pairs[name] = rows
        for row in rows:
            snps.setdefault(row["rsid"], row)
    print(f"unique instruments {len(snps)}", flush=True)
    ukb = fetch_ukb(snps)
    estimate_rows = []
    meta_rows = []
    for name, rows in pairs.items():
        fg = ivw(
            [r["bx"] for r in rows], [r["bxse"] for r in rows],
            [r["fg_by"] for r in rows], [r["fg_byse"] for r in rows],
            scale=1.0 if name == "WMH" else 10.0,
        )
        kept = [r for r in rows if r["rsid"] in ukb]
        uk = ivw(
            [r["bx"] for r in kept], [r["bxse"] for r in kept],
            [ukb[r["rsid"]][0] for r in kept], [ukb[r["rsid"]][1] for r in kept],
            scale=1.0 if name == "WMH" else 10.0,
        )
        pooled = meta(fg["log_or"], fg["se"], uk["log_or"], uk["se"])
        fg_or = math.exp(fg["log_or"]) if math.isfinite(fg["log_or"]) else float("nan")
        uk_or = math.exp(uk["log_or"]) if math.isfinite(uk["log_or"]) else float("nan")
        estimate_rows.append({"exposure": name, "outcome": "FinnGen_F5_VASCDEM", **fg, "OR": fg_or})
        estimate_rows.append({"exposure": name, "outcome": "UKB_F01_overlap", **uk, "OR": uk_or})
        meta_rows.append({"exposure": name, "contrast": "FinnGen_plus_UKB_overlap_sensitivity", **pooled})
        print(name, "FinnGen", fg, "UKB", uk, "meta", pooled, flush=True)
    # BP -> WMH is unchanged by the VaD cohort. Recompute it from the same pair files.
    step1 = {}
    for name in ("DBP", "SBP", "PP"):
        wmh_pair = ROOT / "data" / "RData" / f"WMH_{name}_gwas_iv.tsv"
        if not wmh_pair.exists() or name not in IVS:
            continue
        rows = read_pair(wmh_pair, apoe_ids(IVS[name]))
        fit = ivw(
            [r["bx"] for r in rows], [r["bxse"] for r in rows],
            [r["fg_by"] for r in rows], [r["fg_byse"] for r in rows],
            scale=10.0,
        )
        step1[name] = (fit["log_or"], fit["se"])
        print("step1", name, fit, flush=True)
    by_out = {(r["exposure"], r["outcome"]): r for r in estimate_rows}
    prod_rows = []
    for name in ("DBP", "SBP", "PP"):
        if name not in step1 or ("WMH", "FinnGen_F5_VASCDEM") not in by_out:
            continue
        a, sea = step1[name]
        for outcome in ("FinnGen_F5_VASCDEM", "UKB_F01_overlap"):
            b = by_out[("WMH", outcome)]
            tot = by_out[(name, outcome)]
            prod = product(a, sea, b["log_or"], b["se"], tot["log_or"], tot["se"])
            prod["exposure"] = name
            prod["outcome"] = outcome
            prod_rows.append(prod)
            print("product", name, outcome, prod, flush=True)
        fg = next(r for r in prod_rows if r["exposure"] == name and r["outcome"] == "FinnGen_F5_VASCDEM")
        uk = next(r for r in prod_rows if r["exposure"] == name and r["outcome"] == "UKB_F01_overlap")
        pooled = meta(fg["indirect_log"], fg["indirect_se"], uk["indirect_log"], uk["indirect_se"])
        meta_rows.append({"exposure": name, "contrast": "indirect_FinnGen_plus_UKB", **pooled})
        print("product meta", name, pooled, flush=True)

    def write(path, rows):
        keys = []
        for row in rows:
            for key in row:
                if key not in keys:
                    keys.append(key)
        with path.open("w", encoding="utf-8") as handle:
            handle.write("\t".join(keys) + "\n")
            for row in rows:
                handle.write("\t".join(str(row.get(key, "")) for key in keys) + "\n")

    write(OUT / "ukb_f01_mr_estimates.tsv", estimate_rows)
    write(OUT / "ukb_f01_mr_meta.tsv", meta_rows)
    write(OUT / "ukb_f01_twostep.tsv", prod_rows)
    print("DONE", flush=True)


if __name__ == "__main__":
    main()
