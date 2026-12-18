# -*- coding: utf-8 -*-
"""Worst-case sampling correlation between the two steps of the product.

var(a*b) = b^2 var(a) + a^2 var(b) + 2 a b cov(a,b), |cov| <= se_a * se_b.
Positive a and b make rho = +1 the widest interval. This bounds sampling
dependence. It does not bound pleiotropy or the overlap correction.
"""
from math import exp, sqrt
from pathlib import Path

import csv

OUT = Path(r"G:\projects\dementia\analysis_history\20261105_indirect_dependence_bound\results")
OUT.mkdir(parents=True, exist_ok=True)

# Locked APOE-excluded IVW, per 10 mm Hg and per WMH SD.
B = 0.5544990862375181
SE_B = 0.15989952359082502

STEPS = {
    "DBP": (0.1755891962191872, 0.03094679461317501),
    "SBP": (0.09126866134081264, 0.016807364502734554),
}

# Overlap-corrected a from overlap_bias_bound.tsv. b stays the FinnGen estimate.
OVERLAP = {
    "DBP": {
        "design_0.022": 0.16980522810435933,
        "design_0.045": 0.16402125998953138,
        "nullsnp": 0.13975501647275296,
    },
    "SBP": {
        "design_0.023": 0.0877925687800864,
        "design_0.045": 0.08431647621936009,
        "nullsnp": 0.08471694421767892,
    },
}


def product(a, se_a, b, se_b, rho):
    cov = rho * se_a * se_b
    var = (b * se_a) ** 2 + (a * se_b) ** 2 + 2 * a * b * cov
    se = sqrt(var)
    lo = a * b - 1.96 * se
    hi = a * b + 1.96 * se
    return {
        "indirect_logOR": a * b,
        "se": se,
        "OR": exp(a * b),
        "OR_lo": exp(lo),
        "OR_hi": exp(hi),
        "excludes_1": lo > 0,
    }


rows = []
for trait, (a, se_a) in STEPS.items():
    for rho in (0.0, 0.5, 1.0):
        est = product(a, se_a, B, SE_B, rho)
        rows.append({"trait": trait, "a_source": "primary", "a": a, "rho": rho, **est})
    for name, a_corr in OVERLAP[trait].items():
        # Keep the primary SE. The overlap correction shifts the point, not a new SE.
        est = product(a_corr, se_a, B, SE_B, 1.0)
        rows.append({"trait": trait, "a_source": name, "a": a_corr, "rho": 1.0, **est})

dest = OUT / "dependence_bound.tsv"
with dest.open("w", newline="", encoding="utf-8") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
    writer.writeheader()
    writer.writerows(rows)

for row in rows:
    print(
        f"{row['trait']:4} {row['a_source']:16} rho={row['rho']:.1f} "
        f"OR {row['OR']:.3f} ({row['OR_lo']:.3f}-{row['OR_hi']:.3f}) "
        f"excludes_1={row['excludes_1']}"
    )
