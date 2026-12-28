"""Cross-check the December revision using only the saved summary tables."""
from pathlib import Path
import csv
import math

HISTORY = Path(__file__).resolve().parents[1] / "analysis_history"
CORE = HISTORY / "20261215_bp_wmh_mvmr/results"
REVIEW = HISTORY / "20261216_reviewer_analyses/results"
PAN = HISTORY / "20261217_panukb_map_pp/results"


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def one(rows, **filters):
    result, = [r for r in rows if all(r[k] == v for k, v in filters.items())]
    return result


def equal(a, b):
    if not math.isclose(float(a), float(b), abs_tol=1e-7, rel_tol=1e-7):
        raise ValueError(f"{a} differs from {b}")


def verify():
    s4 = read(CORE / "s4b_mediator_checks.tsv")
    loo = read(CORE / "s4c_leave_one_out.tsv")
    if len(s4) != 16 or len({r["omitted"] for r in loo}) != 10 or len(loo) != 10:
        raise ValueError("Unexpected number of eTable 4 estimates")
    equal(sum(float(r["lo"]) <= 1 <= float(r["hi"]) for r in loo), 5)
    for r in read(CORE / "s4c_robust.tsv"):
        if not float(r["lo"]) <= float(r["OR"]) <= float(r["hi"]):
            raise ValueError("Invalid eTable 4C interval")
    fits = read(REVIEW / "C_robust_mvmr.tsv")
    instruments = read(CORE / "matrices.tsv")
    for r in fits:
        n = sum((x["model"], x["grid"]) == (r["model"], r["grid"]) for x in instruments)
        equal(n, r["n"])
    tab = read(REVIEW / "G_cohort_estimates.tsv")
    if len(tab) != 10 or len({(r["analysis"], r["exposure"]) for r in tab}) != 10:
        raise ValueError("Expected ten distinct eTable 12 outcomes or contrasts")
    for cohort, path in (("R13", "AB_results.tsv"), ("UKB", "G_ukb_results.tsv")):
        fits = read(REVIEW / path)
        for r in tab:
            x = one(fits, release=cohort, outcome="VaD", analysis=r["analysis"], exposure=r["exposure"])
            equal(r[cohort+"_n"], x["n"])
            equal(r[cohort+"_OR"], x["OR"])
            for side in ["lo", "hi"]:
                equal(r[cohort+"_"+side], x["OR_"+side] or x[side])
    summary = read(REVIEW / "E_primary_table.tsv")
    for r in summary:
        if "fixed-effect meta" in r["estimate"] or "R13 + UKB" in r["data"]:
            raise ValueError("Unexpected combined estimate in the December table")
    for cohort in ("R13", "UKB"):
        main = one(read(PAN / "main.tsv"), cohort=cohort)
        s14 = one(read(PAN / "stage_split.tsv"), cohort=cohort, stage1="main", stage2="main")
        reported = one(summary, tier="Exploratory", data=cohort, analysis="MAP at fixed PP")
        for suffix, key in (("", "value"), ("_lo", "lo"), ("_hi", "hi")):
            equal(main["indirect_MAP"+suffix], reported[key])
            equal(main["indirect_MAP"+suffix], s14["indirect_MAP"+suffix])
        common = one(read(PAN / "sensitivity.tsv"), cohort=cohort, label="common_all")
        equal(common["n_a"], 422)
        equal(common["n_b"], 437)
        equal(round(float(common["MAP_vs_PP_p"]), 3), 0.074 if cohort == "R13" else 0.061)
        print(f"{cohort}: DBP indirect OR {float(one(tab, analysis='B_indirect_single', exposure='DBP')[cohort+'_OR']):.3f}, "
              f"MAP indirect OR {float(main['indirect_MAP']):.3f}")
    print("Cross-checks passed for eTables 4, 11 and 12 and the Pan-UK Biobank results in Table 2 and eTables 14 and 15.")


if __name__ == "__main__":
    verify()
