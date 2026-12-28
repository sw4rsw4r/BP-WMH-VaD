"""eTable 4B and the leave-one-out check in eTable 4C, from public summary inputs.

Usage: python analysis_history/20261215_bp_wmh_mvmr/table_s4.py
The first step stays fixed. Exclusion applies only to WMH instruments.
"""
import csv
from math import exp, hypot, sqrt
from pathlib import Path
from statistics import NormalDist

HERE = Path(__file__).resolve().parent
OUT = HERE / "results"
LOOKUP = HERE.parent / "20261112_claude_if_checks/results/lookup_harmonized.tsv"
Z = NormalDist().inv_cdf(0.975)


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(name, records):
    with (OUT / name).open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=records[0].keys(), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def ivw(data, scale=1):
    """Multiplicative random-effects IVW, with residual scale at least one."""
    xys = [(float(r["bx"]) / scale, float(r["by"]), float(r["byse"])) for r in data]
    if len(xys) < 2 or any(s <= 0 for _, _, s in xys):
        raise ValueError("Insufficient data or nonpositive standard error")
    denom = sum((x / s) ** 2 for x, _, s in xys)
    beta = sum(x * y / s**2 for x, y, s in xys) / denom
    q = sum(((y - beta * x) / s) ** 2 for x, y, s in xys)
    return beta, sqrt(max(1.0, q / (len(xys) - 1)) / denom)


def estimate(case, release, path, n, b, se):
    return dict(case=case, endpoint=release, path=path, n=n, estimate=exp(b),
                lo=exp(b-Z*se), hi=exp(b+Z*se), coef=b, se=se)


def main():
    source = read(LOOKUP)
    excluded = {r["rsid"] for r in read(OUT / "bp_loci.tsv") if r["bp_assoc_5e8"] == "True"}
    if len(excluded) != 6:
        raise ValueError("Expected six BP-associated WMH instruments")
    first = {}
    for trait, n in [("DBP", 454), ("SBP", 449), ("PP", 403)]:
        rows = [r for r in source if (r["role"], r["source"], r["exposure"]) == ("first_step", "WMH", trait)]
        if len(rows) != n or len({r["rsid"] for r in rows}) != n:
            raise ValueError(f"Unexpected first step for {trait}")
        first[trait] = ivw(rows, scale=10)
    estimates, leave_one_out = [], []
    for release in ("R12", "R13"):
        wmh = [r for r in source if (r["role"], r["source"], r["exposure"]) == ("twostep", release, "WMH")]
        ids = {r["rsid"] for r in wmh}
        if len(wmh) != 16 or len(ids) != 16 or not excluded < ids or "rs1964703" not in ids - excluded:
            raise ValueError(f"Unexpected WMH instruments for {release}")
        for case, omit in [("bp_screen10", excluded), ("bp_known9", excluded | {"rs1964703"})]:
            keep = [r for r in wmh if r["rsid"] not in omit]
            b, sb = ivw(keep)
            estimates.append(estimate(case, release, "WMH->VaD", len(keep), b, sb))
            for trait, (a, sa) in first.items():
                # Delta method with zero covariance, as in eTable 3.
                estimates.append(estimate(case, release, trait + " product", len(keep),
                                          a * b, hypot(a * sb, b * sa)))
            if release == "R13" and case == "bp_screen10":
                for r in keep:
                    sub = [v for v in keep if v["rsid"] != r["rsid"]]
                    row = estimate(case, release, "WMH->VaD", len(sub), *ivw(sub))
                    leave_one_out.append(dict(omitted=r["rsid"], **row))
    write("s4b_mediator_checks.tsv", estimates)
    write("s4c_leave_one_out.tsv", leave_one_out)
    odds = [r["estimate"] for r in leave_one_out]
    count = sum(r["lo"] <= 1 <= r["hi"] for r in leave_one_out)
    print(f"eTable 4B: {len(estimates)} estimates. eTable 4C: {min(odds):.3f} to {max(odds):.3f}, "
          f"{count} of {len(odds)} intervals include 1.")


if __name__ == "__main__":
    main()
