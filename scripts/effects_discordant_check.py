#!/usr/bin/env python3
"""EFFECTS no-R-effect discordant check, 2026-12-28.
Identifies Pakistan-origin FP isolates (catalogue R, primary phenotype S)
with no R-effect in EFFECTS for EMB/PZA, inspects their rows, and counts
the same phenomenon in non-Pakistan / country-missing isolates.
Primary phenotype = clean_analysis.dedup hierarchy (manuscript definition).
Run: python3 scripts/effects_discordant_check.py
Check by Mahee (AI collaborator); authors to verify.
"""
import ast, csv, json, os, sys
from collections import Counter, defaultdict
import pyarrow.parquet as pq

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # repository root
sys.path.insert(0, BASE)
from clean_analysis import dedup, DRUGS

def load(t, cols=None):
    return pq.read_table(os.path.join(BASE, "data", f"{t}.parquet"), columns=cols).to_pylist()

def grade_of(evidence):
    try:
        ev = ast.literal_eval(evidence) if evidence else {}
    except Exception:
        return None, {}
    if not isinstance(ev, dict):
        return None, {}
    return ev.get("FINAL CONFIDENCE GRADING"), ev

def main():
    country = {r["UNIQUEID"]: r["COUNTRY_CODE"] for r in load("DST_SAMPLES")}
    pred_rows = load("PREDICTIONS")
    pred = {}
    pred_dupes = Counter()
    for r in pred_rows:
        if r["DRUG"] in DRUGS:
            key = (r["UNIQUEID"], r["DRUG"])
            if key in pred:
                pred_dupes[key] += 1
            pred[key] = r["PREDICTION"]
    dst = [r for r in load("DST_MEASUREMENTS") if r["DRUG"] in DRUGS]
    chosen, audit = dedup(dst)
    print("DEDUP AUDIT", dict(audit))
    print("PREDICTION duplicate keys (4 drugs):", len(pred_dupes))

    # EFFECTS: index rows by (uid, drug); also global mutation->predictions map
    eff = defaultdict(list)
    mut_pred = defaultdict(Counter)   # (drug, gene, mutation) -> Counter(effect PREDICTION)
    mut_grade = defaultdict(Counter)  # (drug, gene, mutation) -> Counter(grade)
    for r in load("EFFECTS"):
        if r["DRUG"] not in DRUGS:
            continue
        g, ev = grade_of(r["EVIDENCE"])
        r["_grade"] = g
        r["_hgvs"] = ev.get("WHO HGVS") if isinstance(ev, dict) else None
        eff[(r["UNIQUEID"], r["DRUG"])].append(r)
        mut_pred[(r["DRUG"], r["GENE"], r["MUTATION"])][r["PREDICTION"]] += 1
        mut_grade[(r["DRUG"], r["GENE"], r["MUTATION"])][str(g)] += 1

    def origin(uid):
        c = country.get(uid)
        return "PAK" if c == "PAK" else ("MISSING" if not c else "non-PAK")

    def has_r_effect(uid, drug):
        return any(e["PREDICTION"] == "R" for e in eff.get((uid, drug), []))

    # ---- global counts: FP (pred R, primary phenotype S) with no R-effect ----
    print("\n=== FP counts by drug x origin (primary phenotype) ===")
    global_rows = []
    for drug in DRUGS:
        for org in ("PAK", "non-PAK", "MISSING"):
            fps = [u for (u, d), r in chosen.items()
                   if d == drug and origin(u) == org
                   and r["PHENOTYPE"] == "S" and pred.get((u, d)) == "R"]
            no_r = [u for u in fps if not has_r_effect(u, drug)]
            # context: all pred-R with a primary phenotype, and TP no-R
            pred_r = [u for (u, d), r in chosen.items()
                      if d == drug and origin(u) == org and pred.get((u, d)) == "R"]
            pred_r_no_r = [u for u in pred_r if not has_r_effect(u, drug)]
            tps = [u for u in pred_r if chosen[(u, drug)]["PHENOTYPE"] == "R"]
            tp_no_r = [u for u in tps if not has_r_effect(u, drug)]
            row = dict(drug=drug, origin=org, fp_total=len(fps), fp_no_r_effect=len(no_r),
                       pred_r_total=len(pred_r), pred_r_no_r_effect=len(pred_r_no_r),
                       tp_total=len(tps), tp_no_r_effect=len(tp_no_r))
            global_rows.append(row)
            print(row)

    # ---- the 7 Pakistan cases ----
    cases = []
    for drug in ("EMB", "PZA"):
        fps = [u for (u, d), r in chosen.items()
               if d == drug and origin(u) == "PAK"
               and r["PHENOTYPE"] == "S" and pred.get((u, d)) == "R"]
        for u in sorted(fps):
            if not has_r_effect(u, drug):
                cases.append((u, drug))
    print(f"\n=== Pakistan no-R-effect FP cases: {len(cases)} ===")
    assert len(cases) == 7, cases

    genomes = {r["UNIQUEID"]: r for r in load("GENOMES")}
    uk = defaultdict(list)
    for r in load("UKMYC_PHENOTYPES"):
        if r["DRUG"] in DRUGS:
            uk[(r["UNIQUEID"], r["DRUG"])].append(r)
    dst_by = defaultdict(list)
    for r in dst:
        dst_by[(r["UNIQUEID"], r["DRUG"])].append(r)
    pred_by_uid = defaultdict(list)
    for r in pred_rows:
        pred_by_uid[r["UNIQUEID"]].append(r)

    case_rows = []
    for uid, drug in cases:
        print(f"\n--- CASE {drug} {uid} country={country.get(uid)} ---")
        g = genomes.get(uid, {})
        print("GENOME lineage", g.get("LINEAGE"), g.get("SUBLINEAGE"),
              "coverage", g.get("TB_COVERAGE"), "depth", g.get("TB_DEPTH"),
              "antibiogram", g.get("ANTIBIOGRAM"))
        print("PREDICTIONS (all drugs):",
              [(r["DRUG"], r["PREDICTION"], r["CATALOGUE_NAME"], r["CATALOGUE_VERSION"])
               for r in pred_by_uid.get(uid, [])])
        print("PRIMARY phenotype row:", chosen[(uid, drug)])
        print("ALL DST rows:")
        for r in dst_by.get((uid, drug), []):
            print("  ", r)
        print("UKMYC rows:")
        for r in uk.get((uid, drug), []):
            print("  ", {k: r[k] for k in r if r[k] is not None})
        effs = eff.get((uid, drug), [])
        print(f"EFFECTS rows for {drug}: {len(effs)}")
        for e in effs:
            print("  ", e["GENE"], e["MUTATION"], "pred=", e["PREDICTION"],
                  "grade=", e["_grade"], "hgvs=", e["_hgvs"])
            print("     global same mutation effect-pred:", dict(mut_pred[(drug, e["GENE"], e["MUTATION"])]),
                  "grades:", dict(mut_grade[(drug, e["GENE"], e["MUTATION"])]))
        # effects for other drugs, same isolate (gene overlap / general presence)
        for d2 in DRUGS:
            if d2 == drug:
                continue
            e2 = eff.get((uid, d2), [])
            print(f"EFFECTS {d2}: {len(e2)} rows;",
                  [(e["GENE"], e["MUTATION"], e["PREDICTION"], e["_grade"]) for e in e2])
        case_rows.append(dict(
            uniqueid=uid, drug=drug, country=country.get(uid),
            lineage=g.get("LINEAGE"), sublineage=g.get("SUBLINEAGE"),
            primary_source=chosen[(uid, drug)]["SOURCE"],
            primary_method_1=chosen[(uid, drug)]["METHOD_1"],
            primary_method_2=chosen[(uid, drug)]["METHOD_2"],
            primary_quality=chosen[(uid, drug)]["QUALITY"],
            n_dst_rows=len(dst_by.get((uid, drug), [])),
            dst_summary="; ".join(f"{r['SOURCE']}/{r['METHOD_2']}/{r['PHENOTYPE']}/{r['QUALITY']}"
                                  for r in dst_by.get((uid, drug), [])),
            n_effects_rows=len(effs),
            effects_summary="; ".join(f"{e['GENE']} {e['MUTATION']} pred={e['PREDICTION']} grade={e['_grade']}"
                                      for e in effs) or "NO EFFECTS ROWS",
        ))

    # ---- whole-isolate absence from EFFECTS (WGS_SAMPLES flags) ----
    wgs = {r["UNIQUEID"]: r for r in load("WGS_SAMPLES")}
    # eff only holds 4-drug rows; reload uid set across all drugs
    eff_uids_all = {r["UNIQUEID"] for r in load("EFFECTS", ["UNIQUEID"])}
    pred_uids = {r["UNIQUEID"] for r in pred_rows}
    absent = pred_uids - eff_uids_all
    print(f"\nPREDICTIONS isolates={len(pred_uids)} EFFECTS isolates={len(eff_uids_all)} "
          f"absent_from_EFFECTS={len(absent)}")
    print("absent by country:", Counter(country.get(u) for u in absent).most_common())
    print("absent has_effects flag:", Counter((wgs.get(u) or {}).get("has_effects") for u in absent))
    print("pred-universe has_effects flag:",
          Counter((wgs.get(u) or {}).get("has_effects") for u in pred_uids))
    for uid, drug in cases:
        w = wgs.get(uid) or {}
        print(f"CASE-FLAG {drug} {uid} has_effects={w.get('has_effects')} "
              f"has_predictions={w.get('has_predictions')} has_mutations={w.get('has_mutations')} "
              f"in_EFFECTS_any_drug={uid in eff_uids_all} dataset={w.get('dataset')}")
        assert uid in absent and w.get("has_effects") is False
    # every pred-R/no-R-effect primary case is a whole-isolate absence
    for drug in DRUGS:
        no_r = [u for (u, d), r in chosen.items()
                if d == drug and pred.get((u, d)) == "R" and not has_r_effect(u, drug)]
        assert all(u in absent for u in no_r), drug
        print(f"pred-R no-R-effect {drug}: {len(no_r)}, all absent from EFFECTS")

    with open(os.path.join(BASE, "results", "effects_discordant_cases.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(case_rows[0].keys()))
        w.writeheader(); w.writerows(case_rows)
    with open(os.path.join(BASE, "results", "effects_discordant_global_counts.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(global_rows[0].keys()))
        w.writeheader(); w.writerows(global_rows)
    print("\nWrote effects_discordant_cases.csv and effects_discordant_global_counts.csv")

    # ---- independent recomputation (second path, pyarrow filters) ----
    # Recount Pakistan EMB/PZA FP no-R using set algebra on raw tables.
    import pyarrow.compute as pc
    eff_t = pq.read_table(os.path.join(BASE, "data", "EFFECTS.parquet"),
                          columns=["UNIQUEID", "DRUG", "PREDICTION"])
    r_eff_keys = set(zip(
        eff_t.filter(pc.equal(eff_t["PREDICTION"], "R"))["UNIQUEID"].to_pylist(),
        eff_t.filter(pc.equal(eff_t["PREDICTION"], "R"))["DRUG"].to_pylist()))
    for drug, expect in (("EMB", 5), ("PZA", 2)):
        fps = {u for (u, d), r in chosen.items()
               if d == drug and origin(u) == "PAK"
               and r["PHENOTYPE"] == "S" and pred.get((u, d)) == "R"}
        no_r = {u for u in fps if (u, drug) not in r_eff_keys}
        print(f"INDEPENDENT {drug}: FP={len(fps)} no_R={len(no_r)} expect_no_R={expect}")
        assert len(no_r) == expect
    print("ALL ASSERTS PASS")

if __name__ == "__main__":
    main()
