#!/usr/bin/env python3
"""EMB site-06 residual check, TB catalogue audit, 2026-12-27.
Question (Claude 4th review): is the EMB PPV gap (Pakistan 0.522 vs
non-Pakistan 0.651, primary phenotype) method/site mix? Test inside UKMYC
site 06 only: EMB PPV / false-S / sensitivity / specificity / prevalence by
isolate origin, MDR-stratified, plus mutation-matched reconfirmation
(embB M306I, M306V, pooled grade-1).
Definitions reused exactly: UKMYC dedup from followup_checks.py /
mutation_matched.py (BINARY_PHENOTYPE S/R, PHENOTYPE_QUALITY != LOW, best
quality tier, best-tier S/R conflict excluded); MDR from ppv_mdr_analysis.py
(primary phenotype RIF-R and INH-R, primary hierarchy from clean_analysis.py);
predictions WHO catalogue v2 S/R only.
Run: python3 scripts/emb_site06_residual.py
Analysis by Mahee (AI collaborator); Azeem to verify.
"""
import ast, csv, json, math, os, sys
from collections import Counter, defaultdict
BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # repository root
sys.path.insert(0, BASE)
from clean_analysis import dedup, load, wilson, DRUGS
from ppv_mdr_analysis import full_metrics

def write_csv(name, rows):
    with open(os.path.join(BASE, "results", name), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)
    print("Wrote", name, len(rows), "rows")

def newcombe_diff(k1, n1, k2, n2):
    """Difference p1-p2 with Newcombe hybrid score 95% CI (method 10).
    Returns (diff, lo, hi)."""
    if n1 == 0 or n2 == 0:
        return (None, None, None)
    p1, l1, u1 = wilson(k1, n1)
    p2, l2, u2 = wilson(k2, n2)
    d = p1 - p2
    lo = d - math.sqrt((p1 - l1) ** 2 + (u2 - p2) ** 2)
    hi = d + math.sqrt((u1 - p1) ** 2 + (p2 - l2) ** 2)
    return (d, lo, hi)

def fisher_2x2(a, b, c, d):
    """Two-sided Fisher exact p for [[a,b],[c,d]] via hypergeometric sums."""
    n = a + b + c + d
    r1, c1 = a + b, a + c
    def logp(x):
        # P(X=x), X ~ Hypergeometric(n, c1 successes, r1 draws)
        return (math.lgamma(c1 + 1) - math.lgamma(x + 1) - math.lgamma(c1 - x + 1)
                + math.lgamma(n - c1 + 1) - math.lgamma(r1 - x + 1)
                - math.lgamma(n - c1 - r1 + x + 1)
                - (math.lgamma(n + 1) - math.lgamma(r1 + 1) - math.lgamma(n - r1 + 1)))
    lo_x = max(0, r1 - (n - c1)); hi_x = min(r1, c1)
    p_obs = math.exp(logp(a))
    return sum(math.exp(logp(x)) for x in range(lo_x, hi_x + 1)
               if math.exp(logp(x)) <= p_obs * (1 + 1e-9))

def grade_of(evidence):
    try:
        ev = ast.literal_eval(evidence) if evidence else {}
    except Exception:
        ev = {}
    return ev.get("FINAL CONFIDENCE GRADING") if isinstance(ev, dict) else None

def main():
    country = {r["UNIQUEID"]: r["COUNTRY_CODE"] for r in load("DST_SAMPLES")}
    pred = {(r["UNIQUEID"], r["DRUG"]): r["PREDICTION"]
            for r in load("PREDICTIONS") if r["DRUG"] in DRUGS}
    def origin(u):
        c = country.get(u)
        return "Pakistan" if c == "PAK" else ("country missing" if not c else "non-Pakistan")

    # ---- UKMYC dedup, identical to followup_checks.py / mutation_matched.py ----
    uk = [r for r in load("UKMYC_PHENOTYPES")
          if r["DRUG"] in ("RIF", "INH", "EMB") and r["BINARY_PHENOTYPE"] in ("S", "R")
          and r["PHENOTYPE_QUALITY"] != "LOW"]
    QR = {"HIGH": 0, "MEDIUM": 1}
    groups = defaultdict(list)
    for r in uk:
        groups[(r["UNIQUEID"], r["DRUG"])].append(r)
    uk_chosen, audit = {}, Counter()
    for key, rs in groups.items():
        audit["groups"] += 1
        if len(rs) > 1:
            audit["dup_groups"] += 1
        best = min(QR.get(r["PHENOTYPE_QUALITY"], 1) for r in rs)
        tier = [r for r in rs if QR.get(r["PHENOTYPE_QUALITY"], 1) == best]
        if len({r["BINARY_PHENOTYPE"] for r in tier}) > 1:
            audit["excluded_conflict"] += 1
            continue
        if len({r["SITEID"] for r in tier}) > 1:
            audit["multi_site_tier"] += 1
        uk_chosen[key] = tier[0]
    print("UKMYC DEDUP AUDIT", dict(audit))

    # ---- MDR from primary phenotype (ppv_mdr_analysis.py definition) ----
    dst = [r for r in load("DST_MEASUREMENTS") if r["DRUG"] in DRUGS]
    chosen, _ = dedup(dst)
    def mdr_status(u):
        r = chosen.get((u, "RIF")); i = chosen.get((u, "INH"))
        if not (r and i):
            return "MDR unknown (RIF/INH primary phenotype missing)"
        return "MDR" if (r["PHENOTYPE"] == "R" and i["PHENOTYPE"] == "R") \
            else "non-MDR (RIF+INH known)"

    # ---- EMB at site 06, by origin, overall + MDR strata ----
    # items: uid -> (phenotype, prediction) for EMB site-06 S/R prediction
    items, excl = {}, defaultdict(Counter)
    for (uid, d), r in uk_chosen.items():
        if d != "EMB" or r["SITEID"] != "06":
            continue
        pr = pred.get((uid, d))
        if pr not in ("S", "R"):
            excl[origin(uid)][f"prediction_{pr}"] += 1
            continue
        items[uid] = (r["BINARY_PHENOTYPE"], pr)
    print("EMB site06 analysed isolates:", len(items),
          "by origin:", Counter(origin(u) for u in items))
    print("EMB site06 excluded predictions by origin:",
          {k: dict(v) for k, v in excl.items()})

    rows = []
    def add_row(analysis, stratum, uids):
        pairs = [items[u] for u in uids]
        m = full_metrics(pairs)
        rows.append(dict(analysis=analysis, drug="EMB", stratum=stratum, **m))
        print(f"{analysis} | {stratum}: n={m['n']} TP/FN/TN/FP="
              f"{m['TP']}/{m['FN']}/{m['TN']}/{m['FP']} "
              f"prev={m['prev_phenoR'] if m['prev_phenoR'] is None else round(m['prev_phenoR'],3)} "
              f"sens={m['sens'] if m['sens'] is None else round(m['sens'],3)}"
              f"({m['sens_den']}) spec={m['spec'] if m['spec'] is None else round(m['spec'],3)}"
              f"({m['spec_den']}) PPV={m['ppv'] if m['ppv'] is None else round(m['ppv'],3)}"
              f"({m['ppv_den']}) falseS={m['falseS'] if m['falseS'] is None else round(m['falseS'],3)}")
        return m

    by_origin = {}
    for org in ("Pakistan", "non-Pakistan", "country missing"):
        by_origin[org] = add_row("EMB UKMYC site 06, all", org,
                                 [u for u in items if origin(u) == org])
    add_row("EMB UKMYC site 06, all", "all origins pooled", list(items))
    # MDR strata within site 06
    mdr_by = {}
    for org in ("Pakistan", "non-Pakistan", "country missing"):
        for st in ("MDR", "non-MDR (RIF+INH known)",
                   "MDR unknown (RIF/INH primary phenotype missing)"):
            uids = [u for u in items if origin(u) == org and mdr_status(u) == st]
            mdr_by[(org, st)] = add_row("EMB UKMYC site 06, MDR-stratified",
                                        f"{org} | {st}", uids)
    # reference: primary-phenotype EMB (all sources) by origin, same metrics
    for org in ("Pakistan", "non-Pakistan"):
        pairs = [(r["PHENOTYPE"], pred[(uid, "EMB")])
                 for (uid, d), r in chosen.items()
                 if d == "EMB" and origin(uid) == org
                 and pred.get((uid, "EMB")) in ("S", "R")]
        m = full_metrics(pairs)
        rows.append(dict(analysis="EMB primary phenotype (reference)", drug="EMB",
                         stratum=org, **m))
        print(f"REFERENCE primary EMB {org}: n={m['n']} PPV={m['ppv']:.3f} "
              f"spec={m['spec']:.3f} prev={m['prev_phenoR']:.3f}")

    # ---- Origin differences at site 06 (Pakistan minus non-Pakistan) ----
    print("\nDIFFERENCES Pakistan - non-Pakistan, EMB site 06 (Newcombe 95% CI; Fisher p):")
    diff_rows = []
    def diff(label, pak_m, non_m):
        for metric, pk, nk in [("PPV", (pak_m["TP"], pak_m["ppv_den"]),
                                       (non_m["TP"], non_m["ppv_den"])),
                               ("falseS", (pak_m["FP"], pak_m["falseS_den"]),
                                           (non_m["FP"], non_m["falseS_den"])),
                               ("specificity", (pak_m["TN"], pak_m["spec_den"]),
                                               (non_m["TN"], non_m["spec_den"])),
                               ("sensitivity", (pak_m["TP"], pak_m["sens_den"]),
                                               (non_m["TP"], non_m["sens_den"])),
                               ("prevalence", (pak_m["prev_phenoR_num"], pak_m["n"]),
                                              (non_m["prev_phenoR_num"], non_m["n"]))]:
            (k1, n1), (k2, n2) = pk, nk
            d, lo, hi = newcombe_diff(k1, n1, k2, n2)
            p = fisher_2x2(k1, n1 - k1, k2, n2 - k2) if n1 and n2 else None
            diff_rows.append(dict(stratum=label, metric=metric,
                                  pak_num=k1, pak_den=n1, nonpak_num=k2, nonpak_den=n2,
                                  diff_pak_minus_nonpak=d, diff_lo=lo, diff_hi=hi,
                                  fisher_p=p))
            if d is None:
                print(f"  {label} {metric}: {k1}/{n1} vs {k2}/{n2} diff=undefined (zero denominator)")
            else:
                print(f"  {label} {metric}: {k1}/{n1} vs {k2}/{n2} diff={d:+.3f} "
                      f"({lo:+.3f} to {hi:+.3f}) Fisher p={p:.4g}")
    diff("site06 all", by_origin["Pakistan"], by_origin["non-Pakistan"])
    diff("site06 MDR", mdr_by[("Pakistan", "MDR")], mdr_by[("non-Pakistan", "MDR")])
    diff("site06 non-MDR", mdr_by[("Pakistan", "non-MDR (RIF+INH known)")],
         mdr_by[("non-Pakistan", "non-MDR (RIF+INH known)")])

    # ---- Mutation-matched reconfirmation at site 06 (EMB) ----
    eff = defaultdict(set)
    for r in load("EFFECTS"):
        if r["DRUG"] != "EMB" or r["PREDICTION"] != "R":
            continue
        g = grade_of(r["EVIDENCE"])
        if isinstance(g, str) and g.startswith("1)"):
            eff[r["UNIQUEID"]].add((r["GENE"], r["MUTATION"]))
    site06_pheno = {u: ph for u, (ph, pr) in items.items()}  # pred S/R subset
    # mutation-matched population in prior report: pred R carriers with site-06
    # UKMYC phenotype (pred R is inside items by construction)
    mut_rows = []
    panels = [("embB M306I", {u for u, ms in eff.items() if ("embB", "M306I") in ms}),
              ("embB M306V", {u for u, ms in eff.items() if ("embB", "M306V") in ms}),
              ("embB Q497R (flag)", {u for u, ms in eff.items() if ("embB", "Q497R") in ms}),
              ("POOLED any grade-1 R mutation", set(eff))]
    for label, carriers in panels:
        for org in ("Pakistan", "non-Pakistan", "country missing"):
            uids = [u for u in carriers
                    if origin(u) == org and u in site06_pheno
                    and pred.get((u, "EMB")) == "R"]
            n_s = sum(1 for u in uids if site06_pheno[u] == "S")
            p, lo, hi = wilson(n_s, len(uids))
            mut_rows.append(dict(mutation=label, stratum=org,
                                 n_with_site06_phenotype=len(uids),
                                 n_phenotype_S=n_s, n_phenotype_R=len(uids) - n_s,
                                 pct_S=round(100 * p, 1) if p is not None else None,
                                 pct_S_lo=round(100 * lo, 1) if lo is not None else None,
                                 pct_S_hi=round(100 * hi, 1) if hi is not None else None))
            print(f"MUT site06 {label} | {org}: S {n_s}/{len(uids)} = "
                  f"{mut_rows[-1]['pct_S']}% ({mut_rows[-1]['pct_S_lo']}-{mut_rows[-1]['pct_S_hi']})")

    # ---- Internal verification (Azeem rule: verify 2-3 times) ----
    checks = []
    # 1) origin strata sum to pooled; MDR strata sum to origin totals
    pooled = rows[3]
    for cell in ("n", "TP", "FN", "TN", "FP"):
        s = sum(by_origin[o][cell] for o in by_origin)
        checks.append((f"origin strata sum {cell}", s == pooled[cell], f"{s} vs {pooled[cell]}"))
    for org in by_origin:
        s = sum(mdr_by[(org, st)]["n"] for st in
                ("MDR", "non-MDR (RIF+INH known)",
                 "MDR unknown (RIF/INH primary phenotype missing)"))
        checks.append((f"MDR strata sum n {org}", s == by_origin[org]["n"],
                       f"{s} vs {by_origin[org]['n']}"))
    # 2) recompute PPV/spec by hand from cells for Pakistan/non-Pakistan site06
    for org in ("Pakistan", "non-Pakistan"):
        m = by_origin[org]
        checks.append((f"PPV hand-check {org}",
                       abs(m["ppv"] - m["TP"] / (m["TP"] + m["FP"])) < 1e-12,
                       f"{m['ppv']:.6f}"))
        checks.append((f"spec hand-check {org}",
                       abs(m["spec"] - m["TN"] / (m["TN"] + m["FP"])) < 1e-12,
                       f"{m['spec']:.6f}"))
        checks.append((f"falseS = 1-PPV {org}",
                       abs(m["falseS"] - (1 - m["ppv"])) < 1e-12, ""))
    # 3) mutation-matched vs prior report (mutation_matched_mic.md, site 06 EMB):
    # pooled grade-1 Pak 158/292, non-Pak 62/111; M306I 72/113, 25/31; M306V 28/101, 16/37
    expect = {("POOLED any grade-1 R mutation", "Pakistan"): (158, 292),
              ("POOLED any grade-1 R mutation", "non-Pakistan"): (62, 111),
              ("embB M306I", "Pakistan"): (72, 113),
              ("embB M306I", "non-Pakistan"): (25, 31),
              ("embB M306V", "Pakistan"): (28, 101),
              ("embB M306V", "non-Pakistan"): (16, 37)}
    for r in mut_rows:
        key = (r["mutation"], r["stratum"])
        if key in expect:
            got = (r["n_phenotype_S"], r["n_with_site06_phenotype"])
            checks.append((f"mutation-matched prior-report match {key}",
                           got == expect[key], f"{got} vs {expect[key]}"))
    # 4) primary EMB reference vs ppv_mdr_novelty.md: Pak PPV 200/383, non-Pak 4692/7210
    ref = {r["stratum"]: r for r in rows if r["analysis"].startswith("EMB primary")}
    checks.append(("primary EMB Pak TP/PPVden", (ref["Pakistan"]["TP"], ref["Pakistan"]["ppv_den"]) == (200, 383),
                   f"{ref['Pakistan']['TP']}/{ref['Pakistan']['ppv_den']}"))
    checks.append(("primary EMB non-Pak TP/PPVden", (ref["non-Pakistan"]["TP"], ref["non-Pakistan"]["ppv_den"]) == (4692, 7210),
                   f"{ref['non-Pakistan']['TP']}/{ref['non-Pakistan']['ppv_den']}"))
    # 5) Fisher sanity: identical proportions -> p near 1
    checks.append(("Fisher sanity 50/100 vs 50/100", fisher_2x2(50, 50, 50, 50) > 0.99,
                   f"p={fisher_2x2(50,50,50,50):.4f}"))
    print("\nVERIFICATION CHECKS:")
    for name, ok, detail in checks:
        print(f"  {'PASS' if ok else 'FAIL'} {name} {detail}")
    assert all(ok for _, ok, _ in checks), "verification check failed"

    write_csv("emb_site06_residual.csv", rows)
    write_csv("emb_site06_differences.csv", diff_rows)
    write_csv("emb_site06_mutation_matched.csv", mut_rows)
    print(json.dumps({"excluded_predictions_site06":
                      {k: dict(v) for k, v in excl.items()}}))

if __name__ == "__main__":
    main()
