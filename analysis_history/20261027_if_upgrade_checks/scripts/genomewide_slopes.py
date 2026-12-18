"""Allele-aligned genome-wide checks for the prespecified paths.

CAUSE, LHC-MR, and MRlap are not installed. This is the substitute, using the
full summary statistics already on disk:

- null SNPs (both P > 0.5) estimate the overlap-induced z correlation
- subthreshold exposure SNPs (1e-4 < P < 0.05) estimate the polygenic slope
- the manuscript instruments are then corrected with the Burgess approximation
  by_corrected = by - lambda * (se_y / se_x) * bx

Instruments stay the existing APOE-excluded sets. No new instrument is selected.
"""

import gzip
import math
import random
from pathlib import Path

import numpy as np

ROOT = Path(r"G:\projects\dementia")
OUT = ROOT / "analysis_history" / "20261027_if_upgrade_checks" / "results"
OUT.mkdir(parents=True, exist_ok=True)
WMH = ROOT / "data" / "GWAS" / "GCST90472808.h.tsv.gz"
FINNGEN = ROOT / "data" / "GWAS" / "finngen_R12_F5_VASCDEM.gz"
BP_FILES = {
    "DBP": ROOT / "data" / "GWAS" / "Evangelou_30224653_DBP.txt.gz",
    "SBP": ROOT / "data" / "GWAS" / "Evangelou_30224653_SBP.txt.gz",
    "PP": ROOT / "data" / "GWAS" / "Evangelou_30224653_PP.txt.gz",
}
N_SAMPLE = 250000
random.seed(20261027)
COMP = str.maketrans("ACGT", "TGCA")


def ivw(bx, bxse, by, byse):
    bx = np.asarray(bx, dtype=float)
    bxse = np.asarray(bxse, dtype=float)
    by = np.asarray(by, dtype=float)
    byse = np.asarray(byse, dtype=float)
    ok = np.isfinite(bx) & np.isfinite(bxse) & np.isfinite(by) & np.isfinite(byse)
    ok &= (bxse > 0) & (byse > 0)
    bx, bxse, by, byse = bx[ok], bxse[ok], by[ok], byse[ok]
    if len(bx) < 3:
        return (float("nan"),) * 6 + (len(bx),)
    w = 1.0 / byse ** 2
    theta = float(np.sum(bx * by * w) / np.sum(bx ** 2 * w))
    se_fixed = 1.0 / math.sqrt(float(np.sum(bx ** 2 * w)))
    resid = by - theta * bx
    q = float(np.sum(resid ** 2 * w))
    df = len(bx) - 1
    phi = max(1.0, q / df) if df > 0 else 1.0
    se = math.sqrt(phi) * se_fixed
    z = theta / se if se > 0 else float("nan")
    p = math.erfc(abs(z) / math.sqrt(2.0)) if math.isfinite(z) else float("nan")
    return theta, se, theta - 1.96 * se, theta + 1.96 * se, p, q, len(bx)


def orient(beta, ea, oa, want_ea, want_oa):
    ea, oa = ea.upper(), oa.upper()
    want_ea, want_oa = want_ea.upper(), want_oa.upper()
    if len(ea) != 1 or len(oa) != 1 or len(want_ea) != 1 or len(want_oa) != 1:
        return None
    if any(base not in "ACGT" for base in (ea, oa, want_ea, want_oa)):
        return None
    if ea == want_ea and oa == want_oa:
        return beta
    if ea == want_oa and oa == want_ea:
        return -beta
    # Palindromic strand flips are ambiguous without frequency.
    if {ea, oa} <= {"A", "T"} or {ea, oa} <= {"C", "G"}:
        return None
    cea, coa = ea.translate(COMP), oa.translate(COMP)
    if cea == want_ea and coa == want_oa:
        return beta
    if cea == want_oa and coa == want_ea:
        return -beta
    return None


def sample_wmh():
    from pyliftover import LiftOver

    lo = LiftOver("hg38", "hg19")
    reservoir = []
    seen = 0
    with gzip.open(WMH, "rt") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        idx = {name: i for i, name in enumerate(header)}
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            try:
                eaf = float(parts[idx["effect_allele_frequency"]])
                beta = float(parts[idx["beta"]])
                se = float(parts[idx["standard_error"]])
                pval = float(parts[idx["p_value"]])
                pos = int(parts[idx["base_pair_location"]])
            except (ValueError, IndexError):
                continue
            ea = parts[idx["effect_allele"]]
            oa = parts[idx["other_allele"]]
            chrom = parts[idx["chromosome"]].replace("chr", "")
            if not (0.05 <= eaf <= 0.95) or se <= 0 or not math.isfinite(beta):
                continue
            if orient(beta, ea, oa, ea, oa) is None:
                continue
            seen += 1
            row = (chrom, pos, ea.upper(), oa.upper(), beta, se, pval)
            if len(reservoir) < N_SAMPLE:
                reservoir.append(row)
            else:
                j = random.randrange(seen)
                if j < N_SAMPLE:
                    reservoir[j] = row
    records = []
    by19 = {}
    by38 = {}
    for chrom, pos, ea, oa, beta, se, pval in reservoir:
        conv = lo.convert_coordinate("chr" + chrom, pos)
        if not conv:
            continue
        new_chrom, new_pos, strand, _ = conv[0]
        if strand != "+":
            continue
        rec = {
            "chrom": chrom,
            "pos38": pos,
            "ea": ea,
            "oa": oa,
            "wmh_beta": beta,
            "wmh_se": se,
            "wmh_p": pval,
        }
        records.append(rec)
        by38[f"{chrom}:{pos}"] = rec
        by19[f"{new_chrom.replace('chr', '')}:{new_pos}:SNP"] = rec
    print(f"WMH sampled {len(reservoir)} usable {len(records)}", flush=True)
    return records, by19, by38


def scan_bp(name, path, by19):
    hit = 0
    with gzip.open(path, "rt") as handle:
        handle.readline()
        for line in handle:
            key = line.split(" ", 1)[0]
            rec = by19.get(key)
            if rec is None or rec.get(name + "_beta") is not None:
                continue
            parts = line.split()
            beta = orient(float(parts[4]), parts[1], parts[2], rec["ea"], rec["oa"])
            if beta is None:
                continue
            rec[name + "_beta"] = beta
            rec[name + "_se"] = float(parts[5])
            rec[name + "_p"] = float(parts[6])
            hit += 1
    print(f"{name} oriented {hit}", flush=True)


def scan_finngen(by38):
    hit = 0
    n = 0
    with gzip.open(FINNGEN, "rt") as handle:
        for line in handle:
            if n == 0 or line.startswith("#"):
                n += 1
                continue
            n += 1
            if n % 3000000 == 0:
                print(f"FinnGen scanned {n} oriented {hit}", flush=True)
            parts = line.split("\t", 10)
            rec = by38.get(parts[0] + ":" + parts[1])
            if rec is None or rec.get("fg_beta") is not None:
                continue
            try:
                beta = float(parts[8])
                se = float(parts[9])
                pval = float(parts[6])
            except ValueError:
                continue
            beta = orient(beta, parts[3], parts[2], rec["ea"], rec["oa"])
            if beta is None or not math.isfinite(se) or se <= 0:
                continue
            rec["fg_beta"] = beta
            rec["fg_se"] = se
            rec["fg_p"] = pval
            hit += 1
    print(f"FinnGen oriented {hit}", flush=True)


def load_instruments(exposure, outcome):
    if exposure == "WMH":
        iv_path = ROOT / "data" / "RData" / "WMH_gwas_ivs.tsv"
        pair_path = ROOT / "data" / "RData" / "VaD_WMH_gwas_iv.tsv"
    else:
        iv_path = ROOT / "data" / "RData" / f"{exposure}_gwas_ivs.tsv"
        pair_path = ROOT / "data" / "RData" / f"{outcome}_{exposure}_gwas_iv.tsv"
    if not iv_path.exists() or not pair_path.exists():
        return None
    apoe = {}
    with iv_path.open() as handle:
        header = handle.readline().rstrip("\n").split("\t")
        col = {name: i for i, name in enumerate(header)}
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            chrom = parts[col["chrom_hg19"]].replace("chr", "")
            pos = int(float(parts[col["pos_hg19"]]))
            apoe[parts[col["rsid"]]] = chrom == "19" and 44909039 <= pos <= 45912650
    rows = []
    with pair_path.open() as handle:
        header = handle.readline().rstrip("\n").split("\t")
        col = {name: i for i, name in enumerate(header)}
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            rsid = parts[col["rsid"]]
            if apoe.get(rsid, False):
                continue
            rows.append((
                float(parts[col["bx"]]), float(parts[col["bxse"]]),
                float(parts[col["beta"]]), float(parts[col["se"]]),
            ))
    if not rows:
        return None
    arr = np.array(rows, dtype=float)
    return arr[:, 0], arr[:, 1], arr[:, 2], arr[:, 3]


def collect(records, x_name, y_name):
    null_x, null_y = [], []
    sub = []
    for rec in records:
        if x_name + "_beta" not in rec or y_name + "_beta" not in rec:
            continue
        bx, sex, px = rec[x_name + "_beta"], rec[x_name + "_se"], rec[x_name + "_p"]
        by, sey, py = rec[y_name + "_beta"], rec[y_name + "_se"], rec[y_name + "_p"]
        if sex <= 0 or sey <= 0:
            continue
        if px > 0.5 and py > 0.5:
            null_x.append(bx / sex)
            null_y.append(by / sey)
        elif 1e-4 < px < 0.05:
            sub.append((bx, sex, by, sey))
    lam = float("nan")
    if len(null_x) > 100:
        lam = float(np.corrcoef(np.array(null_x), np.array(null_y))[0, 1])
    if sub:
        sub_arr = np.array(sub, dtype=float)
        sub_fit = ivw(sub_arr[:, 0], sub_arr[:, 1], sub_arr[:, 2], sub_arr[:, 3])
    else:
        sub_fit = (float("nan"),) * 6 + (0,)
    return lam, len(null_x), sub_fit


def scaled(fit, scale):
    beta, se, lo, hi, p, q, n = fit
    return beta * scale, se * scale, lo * scale, hi * scale, p, n


def one_path(records, exposure, outcome, scale, binary):
    x_name = "wmh" if exposure == "WMH" else exposure
    y_name = "wmh" if outcome == "WMH" else "fg"
    lam, n_null, sub_fit = collect(records, x_name, y_name)
    instruments = load_instruments(exposure, outcome)
    if instruments is None:
        return None
    bx, bxse, by, byse = instruments
    raw = ivw(bx, bxse, by, byse)
    if math.isfinite(lam):
        by_c = by - lam * (byse / bxse) * bx
        corrected = ivw(bx, bxse, by_c, byse)
    else:
        corrected = (float("nan"),) * 6 + (len(bx),)
    raw_s = scaled(raw, scale)
    cor_s = scaled(corrected, scale)
    sub_s = scaled(sub_fit, scale)
    row = {
        "path": f"{exposure}_to_{outcome}",
        "n_null": n_null,
        "lambda_z": lam,
        "n_subthreshold": sub_s[5],
        "sub_beta": sub_s[0],
        "sub_se": sub_s[1],
        "sub_lo": sub_s[2],
        "sub_hi": sub_s[3],
        "sub_p": sub_s[4],
        "iv_n": raw_s[5],
        "iv_beta": raw_s[0],
        "iv_se": raw_s[1],
        "iv_lo": raw_s[2],
        "iv_hi": raw_s[3],
        "iv_p": raw_s[4],
        "corrected_beta": cor_s[0],
        "corrected_se": cor_s[1],
        "corrected_lo": cor_s[2],
        "corrected_hi": cor_s[3],
        "corrected_p": cor_s[4],
        "scale": "per 10 mm Hg" if scale == 10 else "per SD",
        "effect": "log OR" if binary else "beta",
    }
    if binary and math.isfinite(row["iv_beta"]):
        row["iv_OR"] = math.exp(row["iv_beta"])
        row["iv_OR_lo"] = math.exp(row["iv_lo"])
        row["iv_OR_hi"] = math.exp(row["iv_hi"])
        row["corrected_OR"] = math.exp(row["corrected_beta"]) if math.isfinite(row["corrected_beta"]) else float("nan")
        row["corrected_OR_lo"] = math.exp(row["corrected_lo"]) if math.isfinite(row["corrected_lo"]) else float("nan")
        row["corrected_OR_hi"] = math.exp(row["corrected_hi"]) if math.isfinite(row["corrected_hi"]) else float("nan")
        row["sub_OR"] = math.exp(row["sub_beta"]) if math.isfinite(row["sub_beta"]) else float("nan")
    return row


def main():
    records, by19, by38 = sample_wmh()
    for name, path in BP_FILES.items():
        scan_bp(name, path, by19)
    scan_finngen(by38)
    specs = [
        ("DBP", "WMH", 10, False),
        ("SBP", "WMH", 10, False),
        ("PP", "WMH", 10, False),
        ("DBP", "VaD", 10, True),
        ("SBP", "VaD", 10, True),
        ("PP", "VaD", 10, True),
        ("WMH", "VaD", 1, True),
    ]
    rows = []
    for exposure, outcome, scale, binary in specs:
        row = one_path(records, exposure, outcome, scale, binary)
        if row is not None:
            rows.append(row)
            print(row, flush=True)
    dest = OUT / "genomewide_slopes.tsv"
    keys = list(rows[0].keys())
    with dest.open("w", encoding="utf-8") as handle:
        handle.write("\t".join(keys) + "\n")
        for row in rows:
            handle.write("\t".join(str(row.get(key, "")) for key in keys) + "\n")
    print(f"WROTE {dest}", flush=True)


if __name__ == "__main__":
    main()
