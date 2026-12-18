"""Sample-overlap bias for BP -> WMH with the fixed APOE-excluded instruments.

The earlier check subtracted lambda * (se_y / se_x) * bx_hat from every outcome
beta. That removes lambda * se_y / se_x from the slope itself, so it is an
over-correction. Here the bias of the IVW numerator is computed directly:

    E[bx_hat * e_y | selected] = rho * se_y * se_x * (mu * E[eps | S] + E[eps^2 | S])

with mu the winner's-curse-adjusted true z (conditional MLE given |z| > c).
Without selection this reduces to rho * se_y * se_x, the standard 1/F bias.
"""

import math
from pathlib import Path

import numpy as np
from scipy.optimize import minimize_scalar
from scipy.stats import norm

ROOT = Path(r"G:\projects\dementia")
HIST = ROOT / "analysis_history" / "20261027_if_upgrade_checks"
OUT = HIST / "results"
C = float(norm.isf(5e-8 / 2))
# Null-SNP correlations (both P > 0.5) from genomewide_slopes.tsv.
LAMBDA_TRUNC = {"DBP": 0.0202164498892389, "SBP": 0.006215979095448407, "PP": 0.005983274523064531}
# Step 2 WMH -> VaD (FinnGen, APOE excluded) and the locked totals, log OR.
B_WMH_VAD = (0.5544990862375183, 0.15989952359082502)
TOTAL = {"DBP": 0.31013040775466205, "SBP": 0.1104866959974786, "PP": 0.005379637820809084}


def apoe_ids(path):
    drop = set()
    with path.open() as handle:
        col = {h: i for i, h in enumerate(handle.readline().rstrip("\n").split("\t"))}
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            chrom = parts[col["chrom_hg19"]].replace("chr", "")
            pos = int(float(parts[col["pos_hg19"]]))
            if chrom == "19" and 44909039 <= pos <= 45912650:
                drop.add(parts[col["rsid"]])
    return drop


def load(bp):
    drop = apoe_ids(ROOT / "data" / "RData" / f"{bp}_gwas_ivs.tsv")
    rows = []
    n_out = []
    with (ROOT / "data" / "RData" / f"WMH_{bp}_gwas_iv.tsv").open() as handle:
        col = {h: i for i, h in enumerate(handle.readline().rstrip("\n").split("\t"))}
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            if parts[col["rsid"]] in drop:
                continue
            rows.append([float(parts[col[k]]) for k in ("bx", "bxse", "beta", "se")])
            n_out.append(float(parts[col["nsample"]]))
    arr = np.array(rows)
    return arr[:, 0], arr[:, 1], arr[:, 2], arr[:, 3], float(np.mean(n_out))


def exposure_n(bp):
    with (ROOT / "data" / "RData" / f"{bp}_gwas_ivs.tsv").open() as handle:
        col = {h: i for i, h in enumerate(handle.readline().rstrip("\n").split("\t"))}
        vals = [float(line.rstrip("\n").split("\t")[col["nsample"]]) for line in handle]
    return float(np.mean(vals))


def cond_mle(z):
    def nll(mu):
        sel = norm.cdf(mu - C) + norm.cdf(-mu - C)
        return -(norm.logpdf(z - mu) - math.log(max(sel, 1e-300)))

    res = minimize_scalar(nll, bounds=(0.0, z + 2.0), method="bounded")
    return float(res.x)


def ivw(bx, bxse, by, byse):
    w = 1.0 / byse ** 2
    theta = float(np.sum(w * bx * by) / np.sum(w * bx ** 2))
    se_fixed = 1.0 / math.sqrt(float(np.sum(w * bx ** 2)))
    q = float(np.sum(w * (by - theta * bx) ** 2))
    phi = max(1.0, q / (len(bx) - 1))
    return theta, math.sqrt(phi) * se_fixed


def truncation_factor():
    c = float(norm.isf(0.25))
    m2 = 1.0 - 2.0 * c * norm.pdf(c) / (2.0 * norm.cdf(c) - 1.0)
    rng = np.random.default_rng(20261027)
    rho = 0.10
    z1 = rng.standard_normal(4_000_000)
    z2 = rho * z1 + math.sqrt(1 - rho ** 2) * rng.standard_normal(4_000_000)
    keep = (np.abs(z1) < c) & (np.abs(z2) < c)
    sim = float(np.corrcoef(z1[keep], z2[keep])[0, 1]) / rho
    return m2, sim


def main():
    m2_analytic, m2_sim = truncation_factor()
    print(f"null-SNP truncation factor analytic {m2_analytic:.4f} simulated {m2_sim:.4f}", flush=True)
    rows = []
    for bp in ("DBP", "SBP", "PP"):
        bx, bxse, by, byse, n_wmh = load(bp)
        n_bp = exposure_n(bp)
        z = np.abs(bx / bxse)
        mu = np.array([cond_mle(v) for v in z])
        a = C - mu
        tail = norm.sf(a)
        m1 = norm.pdf(a) / tail
        m2 = 1.0 + a * norm.pdf(a) / tail
        w = 1.0 / byse ** 2
        denom = float(np.sum(w * bx ** 2))
        unit_sel = float(np.sum(w * byse * bxse * (mu * m1 + m2))) / denom
        unit_nosel = float(np.sum(w * byse * bxse)) / denom
        theta, se = ivw(bx, bxse, by, byse)
        design = math.sqrt(n_wmh / n_bp)
        rhos = {
            "design_rp0.1": design * 0.1,
            "design_rp0.2": design * 0.2,
            "nullsnp_untruncated": LAMBDA_TRUNC[bp] / m2_sim,
            "extreme_0.30": 0.30,
        }
        for label, rho in rhos.items():
            bias = rho * unit_sel
            corr = theta - bias
            row = {
                "bp": bp,
                "rho_source": label,
                "rho": rho,
                "n_iv": len(bx),
                "mean_F": float(np.mean(z ** 2)),
                "mean_winners_curse_z": float(np.mean(z - mu)),
                "raw_beta_10": theta * 10,
                "se_10": se * 10,
                "bias_10_no_selection": rho * unit_nosel * 10,
                "bias_10_with_selection": bias * 10,
                "corrected_beta_10": corr * 10,
                "corrected_lo_10": (corr - 1.96 * se) * 10,
                "corrected_hi_10": (corr + 1.96 * se) * 10,
                "corrected_p": float(2 * norm.sf(abs(corr / se))),
                "pct_change": -100 * bias / theta,
            }
            if bp in TOTAL:
                b, seb = B_WMH_VAD
                a10, sea10 = corr * 10, se * 10
                ind = a10 * b
                se_ind = math.sqrt(a10 ** 2 * seb ** 2 + b ** 2 * sea10 ** 2)
                row.update({
                    "indirect_OR": math.exp(ind),
                    "indirect_OR_lo": math.exp(ind - 1.96 * se_ind),
                    "indirect_OR_hi": math.exp(ind + 1.96 * se_ind),
                    "indirect_p": float(2 * norm.sf(abs(ind / se_ind))),
                    "prop_mediated": ind / TOTAL[bp] if TOTAL[bp] else float("nan"),
                })
            rows.append(row)
            print({k: (round(v, 5) if isinstance(v, float) else v) for k, v in row.items()}, flush=True)
    keys = []
    for row in rows:
        for key in row:
            if key not in keys:
                keys.append(key)
    dest = OUT / "overlap_bias_bound.tsv"
    with dest.open("w", encoding="utf-8") as handle:
        handle.write("\t".join(keys) + "\n")
        for row in rows:
            handle.write("\t".join(str(row.get(k, "")) for k in keys) + "\n")
    print("WROTE", dest, flush=True)


if __name__ == "__main__":
    main()
