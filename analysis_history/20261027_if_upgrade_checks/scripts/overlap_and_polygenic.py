"""Sample-overlap and genome-wide slope checks for DBP/SBP to WMH.

Full CAUSE/LHC-MR is not installed. This uses the same full summary statistics:
null SNPs estimate the overlap-induced z correlation, and subthreshold SNPs
estimate the polygenic slope. Instrument IVW is then corrected by the null correlation.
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
BP = {
    "DBP": ROOT / "data" / "GWAS" / "Evangelou_30224653_DBP.txt.gz",
    "SBP": ROOT / "data" / "GWAS" / "Evangelou_30224653_SBP.txt.gz",
}
N_SAMPLE = 250000
random.seed(20261027)


def ivw(bx, bxse, by, byse):
    w = 1.0 / byse ** 2
    theta = np.sum(bx * by * w) / np.sum(bx ** 2 * w)
    se_fixed = 1.0 / math.sqrt(np.sum(bx ** 2 * w))
    resid = by - theta * bx
    q = float(np.sum(resid ** 2 * w))
    df = len(bx) - 1
    phi = max(1.0, q / df) if df > 0 else 1.0
    se = math.sqrt(phi) * se_fixed
    z = theta / se
    p = math.erfc(abs(z) / math.sqrt(2.0))
    return theta, se, theta - 1.96 * se, theta + 1.96 * se, p, q, len(bx)


def load_instruments(bp):
    iv_path = ROOT / "data" / "RData" / f"{bp}_gwas_ivs.tsv"
    pair_path = ROOT / "data" / "RData" / f"WMH_{bp}_gwas_iv.tsv"
    apoe = {}
    with iv_path.open() as f:
        header = f.readline().rstrip().split("\t")
        i = {name: k for k, name in enumerate(header)}
        for line in f:
            p = line.rstrip("\n").split("\t")
            chrom = p[i["chrom_hg19"]].replace("chr", "")
            pos = int(float(p[i["pos_hg19"]]))
            apoe[p[i["rsid"]]] = chrom == "19" and 44909039 <= pos <= 45912650
    rows = []
    with pair_path.open() as f:
        header = f.readline().rstrip().split("\t")
        i = {name: k for k, name in enumerate(header)}
        for line in f:
            p = line.rstrip("\n").split("\t")
            rsid = p[i["rsid"]]
            if apoe.get(rsid, False):
                continue
            rows.append((
                float(p[i["bx"]]), float(p[i["bxse"]]),
                float(p[i["beta"]]), float(p[i["se"]]),
            ))
    arr = np.array(rows, dtype=float)
    return arr[:, 0], arr[:, 1], arr[:, 2], arr[:, 3]


def sample_wmh():
    from pyliftover import LiftOver
    lo = LiftOver("hg38", "hg19")
    reservoir = []
    seen = 0
    with gzip.open(WMH, "rt") as f:
        header = f.readline().rstrip("\n").split("\t")
        idx = {name: i for i, name in enumerate(header)}
        for line in f:
            p = line.rstrip("\n").split("\t")
            try:
                eaf = float(p[idx["effect_allele_frequency"]])
                beta = float(p[idx["beta"]])
                se = float(p[idx["standard_error"]])
                pval = float(p[idx["p_value"]])
                pos = int(p[idx["base_pair_location"]])
                chrom = p[idx["chromosome"]]
            except ValueError:
                continue
            if not (0.05 <= eaf <= 0.95) or se <= 0 or not math.isfinite(beta):
                continue
            seen += 1
            row = (chrom, pos, beta, se, pval)
            if len(reservoir) < N_SAMPLE:
                reservoir.append(row)
            else:
                j = random.randrange(seen)
                if j < N_SAMPLE:
                    reservoir[j] = row
    lifted = {}
    for chrom, pos, beta, se, pval in reservoir:
        conv = lo.convert_coordinate("chr" + chrom, pos)
        if not conv:
            continue
        new_chrom, new_pos, strand, _ = conv[0]
        if strand != "+":
            continue
        key = f"{new_chrom.replace('chr', '')}:{new_pos}:SNP"
        lifted[key] = (beta, se, pval)
    print(f"WMH sampled {len(reservoir)} lifted {len(lifted)}", flush=True)
    return lifted


def scan_bp(path, wanted):
    hit = {}
    with gzip.open(path, "rt") as f:
        f.readline()
        for line in f:
            key = line.split(" ", 1)[0]
            if key not in wanted:
                continue
            parts = line.split()
            # MarkerName Allele1 Allele2 Freq1 Effect StdErr P
            hit[key] = (float(parts[4]), float(parts[5]), float(parts[6]))
            if len(hit) == len(wanted):
                break
    print(path.name, "matched", len(hit), flush=True)
    return hit


def classify(bp_name, wmh, bp_hit):
    null_x, null_y = [], []
    sub_x, sub_y = [], []
    for key, (by, sey, py) in wmh.items():
        if key not in bp_hit:
            continue
        bx, sex, px = bp_hit[key]
        if sex <= 0 or sey <= 0:
            continue
        zx, zy = bx / sex, by / sey
        if px > 0.5 and py > 0.5:
            null_x.append(zx)
            null_y.append(zy)
        elif 1e-4 < px < 0.05:
            sub_x.append(bx)
            sub_y.append(by)
    null_x = np.array(null_x)
    null_y = np.array(null_y)
    lam = float(np.corrcoef(null_x, null_y)[0, 1]) if len(null_x) > 100 else float("nan")
    sub_slope = float("nan")
    if len(sub_x) > 100:
        sub_x = np.array(sub_x)
        sub_y = np.array(sub_y)
        sub_slope = float(np.sum(sub_x * sub_y) / np.sum(sub_x ** 2))
    bx, bxse, by, byse = load_instruments(bp_name)
    raw = ivw(bx, bxse, by, byse)
    by_c = by - lam * (byse / bxse) * bx
    corrected = ivw(bx, bxse, by_c, byse)
    # Manuscript scale is per 10 mm Hg.
    return {
        "bp": bp_name,
        "n_null": len(null_x),
        "lambda_z": lam,
        "n_subthreshold": len(sub_x) if np.ndim(sub_x) else 0,
        "subthreshold_slope_per_mmHg": sub_slope,
        "subthreshold_slope_per_10mmHg": sub_slope * 10 if math.isfinite(sub_slope) else float("nan"),
        "ivw_beta_10": raw[0] * 10,
        "ivw_se_10": raw[1] * 10,
        "ivw_lo_10": raw[2] * 10,
        "ivw_hi_10": raw[3] * 10,
        "ivw_p": raw[4],
        "ivw_n": raw[6],
        "corrected_beta_10": corrected[0] * 10,
        "corrected_se_10": corrected[1] * 10,
        "corrected_lo_10": corrected[2] * 10,
        "corrected_hi_10": corrected[3] * 10,
        "corrected_p": corrected[4],
    }


def main():
    wmh = sample_wmh()
    rows = []
    for name, path in BP.items():
        hit = scan_bp(path, set(wmh))
        rows.append(classify(name, wmh, hit))
    keys = list(rows[0].keys())
    dest = OUT / "overlap_polygenic_slopes.tsv"
    with dest.open("w") as f:
        f.write("\t".join(keys) + "\n")
        for row in rows:
            f.write("\t".join(str(row[k]) for k in keys) + "\n")
    for row in rows:
        print(row, flush=True)


if __name__ == "__main__":
    main()
