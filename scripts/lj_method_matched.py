#!/usr/bin/env python3
"""LJ method-matched check: Pakistan vs non-Pakistan within NEJM2018 LJ phenotypes.
CRyPTIC Release 3 v3.4.1 tables in data/. Run: python3 scripts/lj_method_matched.py
Analysis by Mahee (AI collaborator), 2026-12-27; Azeem to verify.
"""
import csv, math, os
from collections import Counter, defaultdict
import pyarrow.parquet as pq

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # repository root
DRUGS = ["RIF", "INH", "EMB", "PZA"]

def load(t, cols=None):
    return pq.read_table(os.path.join(BASE, "data", f"{t}.parquet"), columns=cols).to_pylist()

def wilson(k, n, z=1.959964):
    if n == 0:
        return (None, None, None)
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (p, max(0.0, c - h), min(1.0, c + h))

def newcombe(k1, n1, k2, n2):
    """Difference p1-p2 with Newcombe hybrid-score 95% CI."""
    if n1 == 0 or n2 == 0:
        return (None, None, None)
    p1, l1, u1 = wilson(k1, n1)
    p2, l2, u2 = wilson(k2, n2)
    d = p1 - p2
    lo = d - math.sqrt((p1 - l1) ** 2 + (u2 - p2) ** 2)
    hi = d + math.sqrt((u1 - p1) ** 2 + (p2 - l2) ** 2)
    return (d, lo, hi)

def fisher_p(a, b, c, d):
    """Two-sided Fisher exact p for [[a,b],[c,d]] via hypergeometric sums."""
    n = a + b + c + d
    r1, c1 = a + b, a + c
    def logp(x):
        return (math.lgamma(r1 + 1) - math.lgamma(x + 1) - math.lgamma(r1 - x + 1)
                + math.lgamma(n - r1 + 1) - math.lgamma(c1 - x + 1)
                - math.lgamma(n - r1 - c1 + x + 1)
                - (math.lgamma(n + 1) - math.lgamma(c1 + 1) - math.lgamma(n - c1 + 1)))
    lo = max(0, r1 + c1 - n); hi = min(r1, c1)
    p_obs = logp(a)
    return min(1.0, sum(math.exp(logp(x)) for x in range(lo, hi + 1)
                        if logp(x) <= p_obs + 1e-9))

def metrics(pairs):
    tp = sum(1 for ph, pr in pairs if ph == "R" and pr == "R")
    fn = sum(1 for ph, pr in pairs if ph == "R" and pr == "S")
    tn = sum(1 for ph, pr in pairs if ph == "S" and pr == "S")
    fp = sum(1 for ph, pr in pairs if ph == "S" and pr == "R")
    out = dict(n=len(pairs), TP=tp, FN=fn, TN=tn, FP=fp)
    for name, k, n in [("prevalence", tp + fn, len(pairs)),
                       ("sensitivity", tp, tp + fn),
                       ("specificity", tn, tn + fp),
                       ("ppv", tp, tp + fp),
                       ("false_s", fp, tp + fp)]:
        p, lo, hi = wilson(k, n)
        out[name] = p; out[name + "_lo"] = lo; out[name + "_hi"] = hi
        out[name + "_k"] = k; out[name + "_den"] = n
    return out

def main():
    country = {r["UNIQUEID"]: r["COUNTRY_CODE"] for r in load("DST_SAMPLES")}
    pred = {(r["UNIQUEID"], r["DRUG"]): r["PREDICTION"]
            for r in load("PREDICTIONS") if r["DRUG"] in DRUGS}
    dst = load("DST_MEASUREMENTS")

    # Feasibility: NEJM2018 source composition
    nejm = [r for r in dst if r["SOURCE"] == "NEJM2018"]
    print("NEJM2018 rows", len(nejm), "isolates", len({r["UNIQUEID"] for r in nejm}))
    print("NEJM2018 methods", Counter(r["METHOD_2"] for r in nejm))
    lj = [r for r in nejm if r["METHOD_2"] == "LJ"]
    print("LJ rows", len(lj), "isolates by country",
          Counter(country.get(u) for u in {r["UNIQUEID"] for r in lj}))

    rows, diffs = [], []
    for drug in DRUGS:
        groups = {}
        for name, cond in [("Pakistan", lambda c: c == "PAK"),
                           ("Non-Pakistan", lambda c: c not in (None, "PAK"))]:
            sel = [r for r in lj if r["DRUG"] == drug and cond(country.get(r["UNIQUEID"]))]
            # dedup check: one row per isolate expected
            assert len(sel) == len({r["UNIQUEID"] for r in sel}), (drug, name, "dup isolates")
            pairs, excl = [], Counter()
            for r in sel:
                if r["PHENOTYPE"] not in ("S", "R"):
                    excl[f"phenotype_{r['PHENOTYPE']}"] += 1; continue
                pr = pred.get((r["UNIQUEID"], drug))
                if pr not in ("S", "R"):
                    excl[f"prediction_{pr}"] += 1; continue
                pairs.append((r["PHENOTYPE"], pr))
            m = metrics(pairs)
            groups[name] = m
            rows.append(dict(drug=drug, group=name, lj_rows=len(sel),
                             excluded=dict(excl), **m))
            print(drug, name, "LJ rows", len(sel), "excl", dict(excl), m)
        pak, non = groups["Pakistan"], groups["Non-Pakistan"]
        for metric, k1, n1, k2, n2 in [
                ("ppv", pak["TP"], pak["TP"] + pak["FP"], non["TP"], non["TP"] + non["FP"]),
                ("specificity", pak["TN"], pak["TN"] + pak["FP"], non["TN"], non["TN"] + non["FP"]),
                ("sensitivity", pak["TP"], pak["TP"] + pak["FN"], non["TP"], non["TP"] + non["FN"]),
                ("prevalence", pak["TP"] + pak["FN"], pak["n"], non["TP"] + non["FN"], non["n"])]:
            d, lo, hi = newcombe(k1, n1, k2, n2)
            p = fisher_p(k1, n1 - k1, k2, n2 - k2) if n1 and n2 else None
            diffs.append(dict(drug=drug, metric=metric, pak_k=k1, pak_den=n1,
                              nonpak_k=k2, nonpak_den=n2, diff=d, diff_lo=lo, diff_hi=hi,
                              fisher_p=p))
            print(drug, metric, "diff", d, lo, hi, "p", p)

    # --- Verification pass 1: internal consistency asserts ---
    for r in rows:
        assert r["TP"] + r["FN"] + r["TN"] + r["FP"] == r["n"]
        if r["ppv"] is not None:
            assert abs(r["ppv"] + r["false_s"] - 1) < 1e-12
            assert abs(r["ppv"] - r["TP"] / (r["TP"] + r["FP"])) < 1e-12
        if r["specificity"] is not None:
            assert abs(r["specificity"] - r["TN"] / (r["TN"] + r["FP"])) < 1e-12
    # Pakistan LJ phenotype counts must match clean report NEJM2018 rows (1639 total, 4 drugs)
    pak_lj_rows = sum(r["lj_rows"] for r in rows if r["group"] == "Pakistan")
    assert pak_lj_rows == 1639, pak_lj_rows
    print("VERIFICATION 1 asserts PASS; Pakistan LJ rows 4 drugs =", pak_lj_rows)

    # --- Verification pass 2: independent recomputation, separate code path ---
    # Rebuild from raw tables with dict-of-counts, no shared helper except wilson/newcombe.
    c2 = {}
    for r in load("DST_SAMPLES", ["UNIQUEID", "COUNTRY_CODE"]):
        c2[r["UNIQUEID"]] = r["COUNTRY_CODE"]
    p2 = {}
    for r in load("PREDICTIONS", ["UNIQUEID", "DRUG", "PREDICTION"]):
        if r["DRUG"] in DRUGS:
            p2[(r["UNIQUEID"], r["DRUG"])] = r["PREDICTION"]
    cells = defaultdict(Counter)
    for r in load("DST_MEASUREMENTS"):
        if r["SOURCE"] != "NEJM2018" or r["METHOD_2"] != "LJ" or r["DRUG"] not in DRUGS:
            continue
        if r["PHENOTYPE"] not in ("S", "R"):
            continue
        pr = p2.get((r["UNIQUEID"], r["DRUG"]))
        if pr not in ("S", "R"):
            continue
        grp = "Pakistan" if c2.get(r["UNIQUEID"]) == "PAK" else "Non-Pakistan"
        cells[(r["DRUG"], grp)][(r["PHENOTYPE"], pr)] += 1
    for r in rows:
        c = cells[(r["drug"], r["group"])]
        assert c[("R", "R")] == r["TP"] and c[("R", "S")] == r["FN"]
        assert c[("S", "S")] == r["TN"] and c[("S", "R")] == r["FP"]
    print("VERIFICATION 2 independent recomputation exact match PASS")

    with open(os.path.join(BASE, "results", "lj_method_matched_results.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    with open(os.path.join(BASE, "results", "lj_method_matched_differences.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(diffs[0].keys())); w.writeheader(); w.writerows(diffs)
    print("wrote lj_method_matched_results.csv, lj_method_matched_differences.csv")

if __name__ == "__main__":
    main()
