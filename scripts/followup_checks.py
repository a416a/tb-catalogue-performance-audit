#!/usr/bin/env python3
"""Follow-up checks for TB Pakistan discordance analysis, 2026-12-27.
1) SITE vs COUNTRY (UKMYC per-site specificity), 2) catalogue-overlap proxies,
3) discordant-case routine-DST agreement + WHO grade breakdown + figure.
Run: python3 scripts/followup_checks.py
Analysis by Mahee (AI collaborator); Azeem to verify.
"""
import ast, csv, json, os, sys
from collections import Counter, defaultdict
import pyarrow.parquet as pq

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # repository root
sys.path.insert(0, BASE)
from clean_analysis import dedup, metrics, load, DRUGS  # reuse primary rules

def write_csv(name, rows):
    if not rows:
        print("EMPTY", name); return
    with open(os.path.join(BASE, "results", name), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)
    print("Wrote", name, len(rows), "rows")

def main():
    country = {r["UNIQUEID"]: r["COUNTRY_CODE"] for r in load("DST_SAMPLES")}
    pred = {(r["UNIQUEID"], r["DRUG"]): r["PREDICTION"]
            for r in load("PREDICTIONS") if r["DRUG"] in DRUGS}
    is_pak = lambda u: country.get(u) == "PAK"

    # ---------- CHECK 1: UKMYC per site ----------
    uk = [r for r in load("UKMYC_PHENOTYPES")
          if r["DRUG"] in ("RIF", "INH", "EMB") and r["BINARY_PHENOTYPE"] in ("S", "R")
          and r["PHENOTYPE_QUALITY"] != "LOW"]
    # dedup isolate-drug: best quality, conflict in best tier -> exclude
    QR = {"HIGH": 0, "MEDIUM": 1}
    groups = defaultdict(list)
    for r in uk:
        groups[(r["UNIQUEID"], r["DRUG"])].append(r)
    chosen_uk, audit = {}, Counter()
    for key, rs in groups.items():
        audit["groups"] += 1
        if len(rs) > 1: audit["dup_groups"] += 1
        best = min(QR.get(r["PHENOTYPE_QUALITY"], 1) for r in rs)
        tier = [r for r in rs if QR.get(r["PHENOTYPE_QUALITY"], 1) == best]
        if len({r["BINARY_PHENOTYPE"] for r in tier}) > 1:
            audit["excluded_conflict"] += 1; continue
        if len({r["SITEID"] for r in tier}) > 1:
            audit["multi_site_tier"] += 1
        chosen_uk[key] = tier[0]
    print("UKMYC DEDUP AUDIT", dict(audit))

    site_rows = []
    for drug in ("RIF", "INH", "EMB"):
        by_site = defaultdict(list)
        for (uid, d), r in chosen_uk.items():
            if d != drug: continue
            pr = pred.get((uid, d))
            if pr not in ("S", "R"): continue
            by_site[r["SITEID"]].append((uid, r["BINARY_PHENOTYPE"], pr))
        for site, items in sorted(by_site.items()):
            m = metrics([(ph, pr) for _, ph, pr in items])
            countries = Counter(country.get(u) or "MISSING" for u, _, _ in items)
            site_rows.append(dict(drug=drug, site=site, **m,
                top_countries=";".join(f"{c}:{n}" for c, n in countries.most_common(3)),
                n_countries=len(countries),
                small_flag="SMALL_spec_den<30" if m["spec_den"] < 30 else
                           ("caution_spec_den<100" if m["spec_den"] < 100 else "")))
    write_csv("followup_site_specificity.csv", site_rows)
    for r in site_rows:
        if r["site"] == "06" or (r["spec"] is not None and r["spec_den"] >= 100):
            print(f"SITE {r['drug']} site={r['site']} n={r['n']} sens={r['sens']:.3f}({r['sens_den']}) "
                  f"spec={r['spec']:.3f}({r['spec_den']}) CI=({r['spec_lo']:.3f}-{r['spec_hi']:.3f}) {r['top_countries']}")

    # site 06 split by country
    split_rows = []
    for drug in ("RIF", "INH", "EMB"):
        buckets = defaultdict(list)
        for (uid, d), r in chosen_uk.items():
            if d != drug or r["SITEID"] != "06": continue
            pr = pred.get((uid, d))
            if pr not in ("S", "R"): continue
            c = country.get(uid)
            buckets["PAK" if c == "PAK" else ("MISSING" if not c else "non-PAK")].append((r["BINARY_PHENOTYPE"], pr))
            if c and c != "PAK":
                buckets[f"country_{c}"].append((r["BINARY_PHENOTYPE"], pr))
        for name, pairs in sorted(buckets.items()):
            m = metrics(pairs)
            split_rows.append(dict(drug=drug, group=name, **m))
            print(f"SITE06 {drug} {name} n={m['n']} sens={m['sens']}({m['sens_den']}) spec={m['spec']}({m['spec_den']})")
    write_csv("followup_site06_country_split.csv", split_rows)

    # country composition of all UKMYC isolates per site (any drug)
    site_country = defaultdict(Counter)
    seen = set()
    for r in uk:
        if r["UNIQUEID"] in seen: continue
        seen.add(r["UNIQUEID"])
        site_country[r["SITEID"]][country.get(r["UNIQUEID"]) or "MISSING"] += 1
    for site in sorted(site_country):
        print("SITE-COUNTRY", site, site_country[site].most_common(4), "total", sum(site_country[site].values()))

    # ---------- CHECK 2: overlap proxies ----------
    wgs = {r["UNIQUEID"]: r for r in load("WGS_SAMPLES")}
    genomes = {r["UNIQUEID"] for r in load("GENOMES", ["UNIQUEID"])}
    pak721 = [u for u, c in country.items() if c == "PAK"]
    pak717 = [u for u in pak721 if u in genomes]
    print("PAK dst", len(pak721), "with genome", len(pak717))
    for label, uids in [("pak717", pak717), ("pak721", pak721)]:
        print(label, "dataset", Counter((wgs.get(u) or {}).get("dataset") for u in uids))
        print(label, "group", Counter((wgs.get(u) or {}).get("group") for u in uids))
        print(label, "wgs_country", Counter((wgs.get(u) or {}).get("country") for u in uids).most_common(5))
        print(label, "first_public_year", Counter(str((wgs.get(u) or {}).get("first_public"))[:4] for u in uids))
        print(label, "study_accession", Counter((wgs.get(u) or {}).get("study_accession") for u in uids).most_common(6))
        print(label, "in_wgs_table", sum(1 for u in uids if u in wgs))
    # all-Pakistan vs global dataset mix for context
    print("ALL wgs dataset", Counter(r["dataset"] for r in wgs.values()))
    # DST sources for pak717
    dst = [r for r in load("DST_MEASUREMENTS") if r["DRUG"] in DRUGS]
    print("PAK dst sources", Counter(r["SOURCE"] for r in dst if is_pak(r["UNIQUEID"])))
    print("ALL dst sources", Counter(r["SOURCE"] for r in dst).most_common())
    # schema flag hunt: any column hinting catalogue/training membership
    for t in ["DST_SAMPLES", "DST_MEASUREMENTS", "UKMYC_PHENOTYPES", "PREDICTIONS", "EFFECTS", "GENOMES", "WGS_SAMPLES"]:
        cols = pq.ParquetFile(os.path.join(BASE, "data", f"{t}.parquet")).schema_arrow.names
        print("SCHEMA", t, cols)

    # ---------- CHECK 3: discordant agreement + grades ----------
    chosen, _ = dedup(dst)
    routine = defaultdict(list)  # (uid,drug) -> routine phenotypes
    for r in dst:
        if r["SOURCE"] == "CRyPTIC" or r["METHOD_2"] == "microdilution plate":
            continue
        if r["PHENOTYPE"] in ("S", "R"):
            routine[(r["UNIQUEID"], r["DRUG"])].append(r)

    eff = defaultdict(list)
    grade_by_pred = Counter()
    for r in load("EFFECTS"):
        if r["DRUG"] not in DRUGS: continue
        try:
            ev = ast.literal_eval(r["EVIDENCE"]) if r["EVIDENCE"] else {}
        except Exception:
            ev = {}
        grade = ev.get("FINAL CONFIDENCE GRADING") if isinstance(ev, dict) else None
        r["_grade"] = grade
        grade_by_pred[(r["PREDICTION"], grade)] += 1
        if is_pak(r["UNIQUEID"]):
            eff[(r["UNIQUEID"], r["DRUG"])].append(r)
    print("EFFECTS prediction x grade (4 drugs, all countries):")
    for k, v in sorted(grade_by_pred.items(), key=lambda x: -x[1]):
        print("  ", k, v)

    agree_rows, mut_rows = [], []
    for drug in DRUGS:
        fps = [u for (u, d), r in chosen.items()
               if d == drug and is_pak(u) and r["PHENOTYPE"] == "S" and pred.get((u, d)) == "R"]
        cats = Counter(); method_detail = Counter()
        for u in fps:
            # independent routine comparator: exclude the primary phenotype's own source
            rs = [r for r in routine.get((u, drug), [])
                  if r["SOURCE"] != chosen[(u, drug)]["SOURCE"]]
            phs = {r["PHENOTYPE"] for r in rs}
            if not rs: cats["no_routine_result"] += 1
            elif phs == {"R"}: cats["routine_agrees_catalogue_R"] += 1
            elif phs == {"S"}: cats["routine_agrees_phenotype_S"] += 1
            else: cats["routine_conflict_R_and_S"] += 1
            for r in rs:
                method_detail[(r["SOURCE"], str(r["METHOD_2"]), r["PHENOTYPE"])] += 1
        prim_src = Counter(chosen[(u, drug)]["SOURCE"] for u in fps)
        agree_rows.append(dict(drug=drug, n_fp=len(fps),
            routine_agrees_catalogue_R=cats["routine_agrees_catalogue_R"],
            routine_agrees_phenotype_S=cats["routine_agrees_phenotype_S"],
            routine_conflict=cats["routine_conflict_R_and_S"],
            no_routine_result=cats["no_routine_result"],
            primary_phenotype_source=";".join(f"{s}:{n}" for s, n in prim_src.most_common())))
        print(f"DISCORDANT {drug} FP={len(fps)} {dict(cats)} primary_src={dict(prim_src)}")
        print(f"  routine detail {method_detail.most_common()}")
        # mutations + grade
        counter = Counter(); grade_counter = Counter(); no_r = 0
        for u in fps:
            r_effs = [e for e in eff.get((u, drug), []) if e["PREDICTION"] == "R"]
            if not r_effs: no_r += 1
            grades_seen = set()
            for e in r_effs:
                counter[(e["GENE"], e["MUTATION"], e["_grade"])] += 1
                grades_seen.add(e["_grade"])
            for g in grades_seen:
                grade_counter[g] += 1
        print(f"  FP isolates by R-effect grade present: {dict(grade_counter)} no_R_effect={no_r}")
        for (gene, mut, grade), n in counter.most_common():
            mut_rows.append(dict(drug=drug, n_fp_isolates=len(fps), gene=gene,
                                 mutation=mut, who_grade=grade, count=n))
    write_csv("followup_discordant_agreement.csv", agree_rows)
    write_csv("followup_discordant_mutations_grade.csv", mut_rows)

    # U predictions in Pakistan: what grades drive them?
    for drug in DRUGS:
        us = [u for (u, d), r in chosen.items()
              if d == drug and is_pak(u) and pred.get((u, d)) == "U"]
        gc = Counter()
        for u in us:
            for e in eff.get((u, drug), []):
                gc[(e["PREDICTION"], e["_grade"])] += 1
        print(f"U-PRED PAK {drug} n={len(us)} effects={gc.most_common(6)}")

    # ---------- Figure ----------
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2),
                             gridspec_kw={"width_ratios": [1.15, 1]})
    # Panel A: site 06 split by country vs all other UKMYC sites pooled
    ax = axes[0]
    forest = []
    for drug in ("RIF", "INH", "EMB"):
        buckets = defaultdict(list)
        for (uid, d), r in chosen_uk.items():
            if d != drug: continue
            pr = pred.get((uid, d))
            if pr not in ("S", "R"): continue
            if r["SITEID"] != "06":
                buckets["Other UKMYC sites pooled"].append((r["BINARY_PHENOTYPE"], pr))
            else:
                c = country.get(uid)
                buckets["Site 06, Pakistan" if c == "PAK" else
                        ("Site 06, country missing" if not c else "Site 06, non-Pakistan")
                        ].append((r["BINARY_PHENOTYPE"], pr))
        for name in ["Site 06, Pakistan", "Site 06, non-Pakistan",
                     "Site 06, country missing", "Other UKMYC sites pooled"]:
            m = metrics(buckets[name])
            forest.append((f"{drug} — {name} (den {m['spec_den']})", m))
            print("FOREST", drug, name, m)
    y = list(range(len(forest)))[::-1]
    ax.errorbar([m["spec"] for _, m in forest], y,
                xerr=[[m["spec"] - m["spec_lo"] for _, m in forest],
                      [m["spec_hi"] - m["spec"] for _, m in forest]],
                fmt="o", ms=5, capsize=2, color="#2471a3")
    ax.set_yticks(y); ax.set_yticklabels([lab for lab, _ in forest], fontsize=7.5)
    ax.set_xlabel("UKMYC specificity (95% Wilson CI)")
    ax.set_title("A. Same lab (site 06), different isolate origin", fontsize=9)
    ax.grid(axis="x", alpha=0.3); ax.set_xlim(0.35, 1.02)
    # Panel B: discordant agreement stacked bars
    ax = axes[1]
    labels = [r["drug"] for r in agree_rows]
    bottom = [0] * len(agree_rows)
    for key, lab, col in [
            ("routine_agrees_catalogue_R", "Routine DST = R (agrees catalogue)", "#c0392b"),
            ("routine_agrees_phenotype_S", "Routine DST = S (agrees phenotype)", "#2471a3"),
            ("routine_conflict", "Routine DST conflict R+S", "#f39c12"),
            ("no_routine_result", "No routine result", "#bdc3c7")]:
        vals = [r[key] for r in agree_rows]
        ax.bar(labels, vals, bottom=bottom, label=lab, color=col)
        for i, (v, b) in enumerate(zip(vals, bottom)):
            if v > 0:
                ax.text(i, b + v / 2, str(v), ha="center", va="center", fontsize=8, color="white")
        bottom = [b + v for b, v in zip(bottom, vals)]
    for i, r in enumerate(agree_rows):
        ax.text(i, r["n_fp"] + 3, f"n={r['n_fp']}", ha="center", fontsize=8)
    ax.set_ylabel("Discordant isolates (catalogue R, primary phenotype S)")
    ax.set_title("B. Pakistan discordant cases: routine DST agreement", fontsize=9)
    ax.legend(fontsize=7, loc="upper left"); ax.set_ylim(0, 205)
    fig.tight_layout()
    fig.savefig(os.path.join(BASE, "figures", "followup_figure_site_discordant.png"), dpi=200)
    print("Wrote followup_figure_site_discordant.png")

if __name__ == "__main__":
    main()
