#!/usr/bin/env python3
"""Clean WHO-catalogue performance audit: Pakistan vs non-Pakistan, Lineage 3 vs other.
CRyPTIC Release 3 v3.4.1 tables in data/. Run: python3 scripts/clean_analysis.py
Analysis by Mahee (AI collaborator), 2026-12-27; Azeem to verify.
"""
import csv, json, math, os, statistics
from collections import Counter, defaultdict
import pyarrow.parquet as pq

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # repository root
DRUGS = ["RIF", "INH", "EMB", "PZA"]
QUALITY_RANK = {"HIGH": 0, "MEDIUM": 1, "LOW": 2}

def load(t, cols=None):
    return pq.read_table(os.path.join(BASE, "data", f"{t}.parquet"), columns=cols).to_pylist()

def method_rank(r):
    """Lower = preferred. MIC-based microdilution > MGIT liquid > solid > unspecified."""
    if r["METHOD_2"] == "microdilution plate":
        return 0
    if r["METHOD_2"] == "MGIT":
        return 1
    if r["METHOD_1"] == "liquid media":
        return 2
    if r["METHOD_1"] == "solid media":
        return 3
    return 4

def dedup(rows):
    """One phenotype per (isolate, drug).
    Rules: S/R phenotypes only; best QUALITY first; then method_rank;
    if best tier still has conflicting S/R -> ambiguous, excluded (counted)."""
    groups = defaultdict(list)
    audit = Counter()
    for r in rows:
        if r["PHENOTYPE"] not in ("S", "R"):
            audit["excluded_non_SR_phenotype"] += 1
            continue
        groups[(r["UNIQUEID"], r["DRUG"])].append(r)
    chosen = {}
    for key, rs in groups.items():
        audit["isolate_drug_groups"] += 1
        if len(rs) > 1:
            audit["groups_with_duplicates"] += 1
            if len({r["PHENOTYPE"] for r in rs}) > 1:
                audit["groups_with_SR_conflict_any_tier"] += 1
        best = min((QUALITY_RANK[r["QUALITY"]], method_rank(r)) for r in rs)
        tier = [r for r in rs if (QUALITY_RANK[r["QUALITY"]], method_rank(r)) == best]
        if len({r["PHENOTYPE"] for r in tier}) > 1:
            audit["excluded_ambiguous_best_tier_conflict"] += 1
            continue
        chosen[key] = tier[0]
        audit["chosen"] += 1
        audit[f"chosen_quality_{tier[0]['QUALITY']}"] += 1
        audit[f"chosen_source_{tier[0]['SOURCE']}"] += 1
    return chosen, audit

def wilson(k, n, z=1.959964):
    if n == 0:
        return (None, None, None)
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (p, max(0.0, c - h), min(1.0, c + h))

def metrics(pairs):
    """pairs: list of (phenotype, prediction) with prediction in S/R (or U mapped by caller)."""
    tp = sum(1 for ph, pr in pairs if ph == "R" and pr == "R")
    fn = sum(1 for ph, pr in pairs if ph == "R" and pr == "S")
    tn = sum(1 for ph, pr in pairs if ph == "S" and pr == "S")
    fp = sum(1 for ph, pr in pairs if ph == "S" and pr == "R")
    sens = wilson(tp, tp + fn)
    spec = wilson(tn, tn + fp)
    return dict(n=len(pairs), TP=tp, FN=fn, TN=tn, FP=fp,
                sens=sens[0], sens_lo=sens[1], sens_hi=sens[2], sens_den=tp + fn,
                spec=spec[0], spec_lo=spec[1], spec_hi=spec[2], spec_den=tn + fp)

def main():
    country = {r["UNIQUEID"]: r["COUNTRY_CODE"] for r in load("DST_SAMPLES")}
    lineage = {r["UNIQUEID"]: r["LINEAGE"] for r in load("GENOMES", ["UNIQUEID", "LINEAGE"])}
    pred = {(r["UNIQUEID"], r["DRUG"]): r["PREDICTION"]
            for r in load("PREDICTIONS") if r["DRUG"] in DRUGS}
    dst = [r for r in load("DST_MEASUREMENTS") if r["DRUG"] in DRUGS]

    chosen, audit = dedup(dst)
    print("DEDUP AUDIT", json.dumps(dict(audit), indent=1))

    def pairs_for(drug, cond, chosen_map=chosen, u_as_r=False):
        out, excl = [], Counter()
        for (uid, d), r in chosen_map.items():
            if d != drug or not cond(uid):
                continue
            pr = pred.get((uid, d))
            if pr == "U" and u_as_r:
                pr = "R"
            if pr not in ("S", "R"):
                excl[f"prediction_{pr}"] += 1
                continue
            out.append((uid, r, pr))
        return out, excl

    is_pak = lambda u: country.get(u) == "PAK"
    is_nonpak = lambda u: country.get(u) not in (None, "PAK")
    is_l3 = lambda u: lineage.get(u) == "lineage3"
    is_other_lin = lambda u: lineage.get(u) in ("lineage1", "lineage2", "lineage4",
                                                "lineage5", "lineage6", "lineage7")
    strata = [("Pakistan", is_pak), ("Non-Pakistan (known country)", is_nonpak),
              ("Lineage3 (global)", is_l3), ("Other lineages (global)", is_other_lin),
              ("Lineage3 in Pakistan", lambda u: is_l3(u) and is_pak(u)),
              ("Lineage3 outside Pakistan", lambda u: is_l3(u) and is_nonpak(u))]

    rows = []
    for drug in DRUGS:
        for name, cond in strata:
            sel, excl = pairs_for(drug, cond)
            m = metrics([(r["PHENOTYPE"], pr) for _, r, pr in sel])
            rows.append(dict(analysis="primary", drug=drug, stratum=name, **m,
                             excluded_predictions=dict(excl)))
            print(drug, name, m, "excl", dict(excl))

    # Sensitivity analyses
    uk_rows = [r for r in dst if r["SOURCE"] == "CRyPTIC" and r["QUALITY"] != "LOW"]
    uk_chosen, uk_audit = dedup(uk_rows)
    print("UKMYC-only audit", dict(uk_audit))
    routine_rows = [r for r in dst if r["SOURCE"] != "CRyPTIC"]
    routine_chosen, routine_audit = dedup(routine_rows)
    print("Routine-only audit", dict(routine_audit))
    for label, cmap in [("UKMYC-only (CRyPTIC, excl LOW)", uk_chosen),
                        ("Routine-only (non-CRyPTIC sources)", routine_chosen)]:
        for drug in DRUGS:
            for name, cond in strata[:2]:
                sel, excl = pairs_for(drug, cond, cmap)
                m = metrics([(r["PHENOTYPE"], pr) for _, r, pr in sel])
                rows.append(dict(analysis=label, drug=drug, stratum=name, **m,
                                 excluded_predictions=dict(excl)))
                print(label, drug, name, m)
    # U predictions counted as R
    for drug in DRUGS:
        for name, cond in strata[:2]:
            sel, excl = pairs_for(drug, cond, u_as_r=True)
            m = metrics([(r["PHENOTYPE"], pr) for _, r, pr in sel])
            rows.append(dict(analysis="primary, U-as-R", drug=drug, stratum=name, **m,
                             excluded_predictions=dict(excl)))
            print("U-as-R", drug, name, m)
    # Pakistan by source (dedup within source)
    for src in sorted({r["SOURCE"] for r in dst if is_pak(r["UNIQUEID"])}):
        cmap, _ = dedup([r for r in dst if r["SOURCE"] == src])
        for drug in DRUGS:
            sel, excl = pairs_for(drug, is_pak, cmap)
            if not sel:
                continue
            m = metrics([(r["PHENOTYPE"], pr) for _, r, pr in sel])
            rows.append(dict(analysis=f"Pakistan source={src}", drug=drug,
                             stratum="Pakistan", **m, excluded_predictions=dict(excl)))
            print("PAK source", src, drug, m)

    with open(os.path.join(BASE, "results", "clean_analysis_results.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=[k for k in rows[0] if k != "excluded_predictions"]
                           + ["excluded_predictions"])
        w.writeheader()
        for r in rows:
            w.writerow({**r, "excluded_predictions": json.dumps(r["excluded_predictions"])})

    # Discordant review, Pakistan primary
    ukmic = {(r["UNIQUEID"], r["DRUG"]): r for r in load("UKMYC_PHENOTYPES")
             if r["DRUG"] in DRUGS}
    # empirical binary threshold: max LOG2MIC among UKMYC binary-S, min among binary-R
    for drug in DRUGS:
        s = [r["LOG2MIC"] for r in ukmic.values() if r["DRUG"] == drug
             and r["BINARY_PHENOTYPE"] == "S" and r["LOG2MIC"] is not None]
        rr = [r["LOG2MIC"] for r in ukmic.values() if r["DRUG"] == drug
              and r["BINARY_PHENOTYPE"] == "R" and r["LOG2MIC"] is not None]
        if s and rr:
            print(f"UKMYC {drug}: max log2MIC binary-S={max(s):.3f} (MIC {2**max(s):.4g}), "
                  f"min log2MIC binary-R={min(rr):.3f} (MIC {2**min(rr):.4g}), nS={len(s)} nR={len(rr)}")

    disc = {}
    for drug in DRUGS:
        sel, _ = pairs_for(drug, is_pak)
        cats = defaultdict(list)
        for uid, r, pr in sel:
            cat = ("TP" if r["PHENOTYPE"] == "R" and pr == "R" else
                   "FN" if r["PHENOTYPE"] == "R" else
                   "TN" if pr == "S" else "FP")
            cats[cat].append((uid, r))
        info = {}
        for cat, items in cats.items():
            info[cat] = dict(
                n=len(items),
                source=dict(Counter(r["SOURCE"] for _, r in items)),
                quality=dict(Counter(r["QUALITY"] for _, r in items)),
                method2=dict(Counter(str(r["METHOD_2"]) for _, r in items)),
                lineage=dict(Counter(str(lineage.get(u)) for u, _ in items)))
            mics = [(ukmic[(u, drug)]["LOG2MIC"], ukmic[(u, drug)]["MIC"])
                    for u, _ in items if (u, drug) in ukmic
                    and ukmic[(u, drug)]["LOG2MIC"] is not None]
            if mics:
                vals = sorted(v for v, _ in mics)
                info[cat]["ukmic_n"] = len(vals)
                info[cat]["ukmic_log2mic_median"] = statistics.median(vals)
                info[cat]["ukmic_mic_values"] = dict(Counter(m for _, m in mics).most_common())
        disc[drug] = info
        print("DISCORDANT PAK", drug, json.dumps(info, indent=1))

    # Mutations in Pakistan FP / FN (EFFECTS)
    eff = defaultdict(list)
    for r in load("EFFECTS"):
        if r["DRUG"] in DRUGS and is_pak(r["UNIQUEID"]):
            eff[(r["UNIQUEID"], r["DRUG"])].append(r)
    mut_rows = []
    for drug in DRUGS:
        sel, _ = pairs_for(drug, is_pak)
        for cat_name, want_ph, want_pr in [("FP", "S", "R"), ("FN", "R", "S")]:
            uids = [u for u, r, pr in sel if r["PHENOTYPE"] == want_ph and pr == want_pr]
            counter = Counter()
            no_r_effect = 0
            for u in uids:
                r_effs = [e for e in eff.get((u, drug), []) if e["PREDICTION"] == "R"]
                if not r_effs:
                    no_r_effect += 1
                for e in r_effs:
                    counter[(e["GENE"], e["MUTATION"])] += 1
            print(f"MUTATIONS PAK {drug} {cat_name} n_isolates={len(uids)} "
                  f"no_R_effect={no_r_effect} top={counter.most_common(15)}")
            for (gene, mut), n in counter.most_common():
                mut_rows.append(dict(drug=drug, category=cat_name, n_isolates=len(uids),
                                     gene=gene, mutation=mut, count=n))
    with open(os.path.join(BASE, "results", "clean_analysis_discordant_mutations.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["drug", "category", "n_isolates", "gene", "mutation", "count"])
        w.writeheader()
        w.writerows(mut_rows)
    print("Wrote clean_analysis_results.csv and clean_analysis_discordant_mutations.csv")

if __name__ == "__main__":
    main()
