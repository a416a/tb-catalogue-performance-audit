#!/usr/bin/env python3
"""PPV/false-S headline + Bayes expected specificity + MDR-subset comparison.
CRyPTIC Release 3 v3.4.1 tables in data/. Reuses primary phenotype hierarchy
from clean_analysis.py. Run: python3 scripts/ppv_mdr_analysis.py
Analysis by Mahee (AI collaborator), 2026-12-27; Azeem to verify.
"""
import csv, json, math, os
from collections import Counter
from clean_analysis import load, dedup, wilson, DRUGS, BASE

def full_metrics(pairs):
    """pairs: list of (phenotype, prediction), both S/R."""
    tp = sum(1 for ph, pr in pairs if ph == "R" and pr == "R")
    fn = sum(1 for ph, pr in pairs if ph == "R" and pr == "S")
    tn = sum(1 for ph, pr in pairs if ph == "S" and pr == "S")
    fp = sum(1 for ph, pr in pairs if ph == "S" and pr == "R")
    out = dict(n=len(pairs), TP=tp, FN=fn, TN=tn, FP=fp)
    for name, k, den in [("sens", tp, tp + fn), ("spec", tn, tn + fp),
                         ("ppv", tp, tp + fp), ("falseS", fp, tp + fp),
                         ("npv", tn, tn + fn),
                         ("prev_phenoR", tp + fn, len(pairs)),
                         ("prev_predR", tp + fp, len(pairs))]:
        p, lo, hi = wilson(k, den)
        out[name] = p; out[name + "_lo"] = lo; out[name + "_hi"] = hi
        out[name + "_num"] = k; out[name + "_den"] = den
    return out

def main():
    country = {r["UNIQUEID"]: r["COUNTRY_CODE"] for r in load("DST_SAMPLES")}
    pred = {(r["UNIQUEID"], r["DRUG"]): r["PREDICTION"]
            for r in load("PREDICTIONS") if r["DRUG"] in DRUGS}
    dst = [r for r in load("DST_MEASUREMENTS") if r["DRUG"] in DRUGS]
    chosen, audit = dedup(dst)
    print("DEDUP AUDIT", json.dumps(dict(audit)))

    # primary phenotype per isolate-drug: chosen[(uid,drug)] row; prediction S/R only
    def pairs(drug, cond):
        out, excl = [], Counter()
        for (uid, d), r in chosen.items():
            if d != drug or not cond(uid):
                continue
            pr = pred.get((uid, d))
            if pr not in ("S", "R"):
                excl[f"prediction_{pr}"] += 1
                continue
            out.append((r["PHENOTYPE"], pr))
        return out, excl

    is_pak = lambda u: country.get(u) == "PAK"
    is_nonpak = lambda u: country.get(u) not in (None, "PAK")

    # MDR definition: primary phenotype RIF-R AND INH-R (both chosen phenotypes present)
    def is_mdr(u):
        r = chosen.get((u, "RIF")); i = chosen.get((u, "INH"))
        return bool(r and i and r["PHENOTYPE"] == "R" and i["PHENOTYPE"] == "R")
    def has_both(u):
        return (u, "RIF") in chosen and (u, "INH") in chosen

    # audit MDR subset sizes by origin
    for label, cond in [("Pakistan", is_pak), ("Non-Pakistan", is_nonpak)]:
        uids = {u for (u, d) in chosen if cond(u)}
        both = [u for u in uids if has_both(u)]
        mdr = [u for u in both if is_mdr(u)]
        print(f"MDR AUDIT {label}: isolates with any primary phenotype={len(uids)}, "
              f"with RIF+INH phenotypes={len(both)}, MDR (RIF-R & INH-R)={len(mdr)} "
              f"({100*len(mdr)/max(len(both),1):.1f}% of both)")

    strata = [
        ("Pakistan (all)", lambda u: is_pak(u)),
        ("Non-Pakistan (all)", lambda u: is_nonpak(u)),
        ("Pakistan MDR subset", lambda u: is_pak(u) and is_mdr(u)),
        ("Non-Pakistan MDR subset", lambda u: is_nonpak(u) and is_mdr(u)),
        ("Pakistan non-MDR (RIF+INH known)", lambda u: is_pak(u) and has_both(u) and not is_mdr(u)),
        ("Non-Pakistan non-MDR (RIF+INH known)", lambda u: is_nonpak(u) and has_both(u) and not is_mdr(u)),
    ]

    rows = []
    by_key = {}
    for drug in DRUGS:
        for name, cond in strata:
            sel, excl = pairs(drug, cond)
            m = full_metrics(sel)
            row = dict(drug=drug, stratum=name, **m,
                       excluded_predictions=json.dumps(dict(excl)))
            rows.append(row); by_key[(drug, name)] = m
            print(drug, name, {k: (round(v, 4) if isinstance(v, float) else v)
                                for k, v in m.items() if not k.endswith(("_lo", "_hi"))},
                  "excl", dict(excl))

    with open(os.path.join(BASE, "results", "ppv_mdr_results.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)

    # ---- Bayes calculations ----
    # PPV = sens*pi / (sens*pi + (1-spec)*(1-pi)), pi = phenotype-R prevalence
    # (in the analysed S/R-prediction subset).
    # (a) Required specificity at Pakistan prevalence if PPV equalled non-Pakistan PPV,
    #     holding sensitivity at (i) Pakistan observed, (ii) non-Pakistan observed.
    #     1-spec = sens*pi*(1-PPV) / (PPV*(1-pi))
    # (b) Expected PPV at Pakistan prevalence using non-Pakistan sens+spec.
    # (c) Expected specificity at non-Pakistan prevalence if PPV equalled Pakistan PPV
    #     (mirror check), holding sensitivity at non-Pakistan observed.
    brows = []
    for drug in DRUGS:
        pak = by_key[(drug, "Pakistan (all)")]
        non = by_key[(drug, "Non-Pakistan (all)")]
        pi_p, pi_n = pak["prev_phenoR"], non["prev_phenoR"]
        def req_spec(sens, pi, ppv):
            if ppv in (None, 0, 1) or pi in (0, 1):
                return None
            return 1 - sens * pi * (1 - ppv) / (ppv * (1 - pi))
        def exp_ppv(sens, spec, pi):
            den = sens * pi + (1 - spec) * (1 - pi)
            return sens * pi / den if den else None
        r = dict(
            drug=drug,
            pak_prev=pi_p, nonpak_prev=pi_n,
            pak_sens=pak["sens"], nonpak_sens=non["sens"],
            pak_spec_obs=pak["spec"], nonpak_spec_obs=non["spec"],
            pak_ppv_obs=pak["ppv"], nonpak_ppv_obs=non["ppv"],
            pak_falseS_obs=pak["falseS"], nonpak_falseS_obs=non["falseS"],
            req_spec_at_pak_prev_pak_sens=req_spec(pak["sens"], pi_p, non["ppv"]),
            req_spec_at_pak_prev_nonpak_sens=req_spec(non["sens"], pi_p, non["ppv"]),
            exp_ppv_at_pak_prev_nonpak_sensspec=exp_ppv(non["sens"], non["spec"], pi_p),
            req_spec_at_nonpak_prev_nonpak_sens=req_spec(non["sens"], pi_n, pak["ppv"]),
            exp_ppv_at_nonpak_prev_pak_sensspec=exp_ppv(pak["sens"], pak["spec"], pi_n),
        )
        r["obs_minus_req_spec_pak_sens"] = pak["spec"] - r["req_spec_at_pak_prev_pak_sens"]
        r["obs_minus_req_spec_nonpak_sens"] = pak["spec"] - r["req_spec_at_pak_prev_nonpak_sens"]
        brows.append(r)
        print("BAYES", drug, {k: (round(v, 4) if isinstance(v, float) else v)
                              for k, v in r.items() if k != "drug"})
    with open(os.path.join(BASE, "results", "ppv_bayes_expected_specificity.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(brows[0].keys()))
        w.writeheader(); w.writerows(brows)
    print("Wrote ppv_mdr_results.csv and ppv_bayes_expected_specificity.csv")

if __name__ == "__main__":
    main()
