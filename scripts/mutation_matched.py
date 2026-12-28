#!/usr/bin/env python3
"""Mutation-matched comparison + MIC distribution, TB Pakistan discordance, 2026-12-27.
Question (Claude 2nd review, agreed by Mahee): fixing the mutation, does the
Pakistan-origin excess of phenotype-S among catalogue-R isolates remain?
Run: python3 scripts/mutation_matched.py
Analysis by Mahee (AI collaborator); Azeem to verify.
"""
import ast, csv, os, statistics, sys
from collections import Counter, defaultdict
BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # repository root
sys.path.insert(0, BASE)
from clean_analysis import dedup, load, wilson, DRUGS

TOP_N = 6  # top grade-1 mutations by Pakistan carrier count (not by discordance)

def write_csv(name, rows):
    if not rows:
        print("EMPTY", name); return
    with open(os.path.join(BASE, "results", name), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)
    print("Wrote", name, len(rows), "rows")

def grade_of(evidence):
    try:
        ev = ast.literal_eval(evidence) if evidence else {}
    except Exception:
        ev = {}
    return ev.get("FINAL CONFIDENCE GRADING") if isinstance(ev, dict) else None

def summ(uids, pheno):
    """uids with phenotype in pheno dict; return S count / total + Wilson CI."""
    vals = [pheno[u] for u in uids if u in pheno]
    n_s = sum(1 for v in vals if v == "S")
    p, lo, hi = wilson(n_s, len(vals))
    return dict(n_with_phenotype=len(vals), n_phenotype_S=n_s,
                n_phenotype_R=len(vals) - n_s,
                pct_S=round(100 * p, 1) if p is not None else None,
                pct_S_lo=round(100 * lo, 1) if lo is not None else None,
                pct_S_hi=round(100 * hi, 1) if hi is not None else None,
                small_flag="SMALL_den<30" if len(vals) < 30 else
                           ("caution_den<100" if len(vals) < 100 else ""))

def main():
    country = {r["UNIQUEID"]: r["COUNTRY_CODE"] for r in load("DST_SAMPLES")}
    pred = {(r["UNIQUEID"], r["DRUG"]): r["PREDICTION"]
            for r in load("PREDICTIONS") if r["DRUG"] in DRUGS}
    is_pak = lambda u: country.get(u) == "PAK"
    is_nonpak = lambda u: country.get(u) not in (None, "PAK")

    # primary phenotype (same hierarchy as clean analysis)
    dst = [r for r in load("DST_MEASUREMENTS") if r["DRUG"] in DRUGS]
    chosen, _ = dedup(dst)
    primary_pheno = {(u, d): r["PHENOTYPE"] for (u, d), r in chosen.items()}

    # UKMYC phenotype (excl LOW, best quality, conflict excluded) + site, as followup
    uk = [r for r in load("UKMYC_PHENOTYPES")
          if r["DRUG"] in ("RIF", "INH", "EMB") and r["BINARY_PHENOTYPE"] in ("S", "R")
          and r["PHENOTYPE_QUALITY"] != "LOW"]
    QR = {"HIGH": 0, "MEDIUM": 1}
    groups = defaultdict(list)
    for r in uk:
        groups[(r["UNIQUEID"], r["DRUG"])].append(r)
    uk_chosen = {}
    for key, rs in groups.items():
        best = min(QR.get(r["PHENOTYPE_QUALITY"], 1) for r in rs)
        tier = [r for r in rs if QR.get(r["PHENOTYPE_QUALITY"], 1) == best]
        if len({r["BINARY_PHENOTYPE"] for r in tier}) > 1:
            continue
        uk_chosen[key] = tier[0]

    # grade-1 R effects: (uid,drug) -> set of (gene,mutation)
    eff = defaultdict(set)
    for r in load("EFFECTS"):
        if r["DRUG"] not in DRUGS or r["PREDICTION"] != "R":
            continue
        g = grade_of(r["EVIDENCE"])
        if isinstance(g, str) and g.startswith("1)"):
            eff[(r["UNIQUEID"], r["DRUG"])].add((r["GENE"], r["MUTATION"]))

    rows = []
    for drug in DRUGS:
        # carriers with catalogue prediction R
        carriers = defaultdict(set)   # mutation -> uids (pred R)
        any_g1 = set()
        for (uid, d), muts in eff.items():
            if d != drug or pred.get((uid, d)) != "R":
                continue
            any_g1.add(uid)
            for m in muts:
                carriers[m].add(uid)
        pak_counts = Counter({m: sum(1 for u in uids if is_pak(u))
                              for m, uids in carriers.items()})
        top = [m for m, _ in pak_counts.most_common(TOP_N)]
        print(drug, "top mutations by Pakistan pred-R carriers:",
              [(f"{g} {m}", pak_counts[(g, m)], len(carriers[(g, m)])) for g, m in top])
        top_uids = set().union(*[carriers[m] for m in top]) if top else set()
        panels = [(f"{g} {m}", carriers[(g, m)]) for g, m in top]
        panels.append((f"POOLED any of top-{TOP_N}", top_uids))
        panels.append(("POOLED any grade-1 R mutation", any_g1))
        for label, uids in panels:
            for analysis, pheno_map, site_filter in [
                    ("primary phenotype", primary_pheno, None),
                    ("UKMYC site 06 only",
                     {(u, d): r["BINARY_PHENOTYPE"] for (u, d), r in uk_chosen.items()
                      if r["SITEID"] == "06"}, "06")]:
                if drug == "PZA" and site_filter:
                    continue  # no UKMYC PZA
                pheno = {u: pheno_map[(u, drug)] for u in uids if (u, drug) in pheno_map}
                for stratum, cond in [("Pakistan", is_pak),
                                      ("non-Pakistan (known country)", is_nonpak),
                                      ("country missing",
                                       lambda u: country.get(u) is None)]:
                    s = summ([u for u in uids if cond(u)], pheno)
                    rows.append(dict(drug=drug, mutation=label, analysis=analysis,
                                     stratum=stratum,
                                     n_carriers_pred_R=sum(1 for u in uids if cond(u)),
                                     **s))
                    print(f"{drug} {label} | {analysis} | {stratum}: "
                          f"S {s['n_phenotype_S']}/{s['n_with_phenotype']} = {s['pct_S']}% "
                          f"({s['pct_S_lo']}-{s['pct_S_hi']}) {s['small_flag']}")
    write_csv("mutation_matched_results.csv", rows)

    # ---------- Composition: why specificity and mutation-matched %S differ ----------
    # Specificity conditions on phenotype-S; mutation-matched conditions on
    # catalogue-R. With very different resistance prevalence by origin, the two
    # can disagree without any per-mutation difference (Bayes / sampling mix).
    comp_rows = []
    for drug in DRUGS:
        for origin, cond in [("Pakistan", is_pak), ("non-Pakistan", is_nonpak)]:
            items = [(u, primary_pheno[(u, drug)], pred.get((u, drug)))
                     for (u, d) in primary_pheno
                     if d == drug and cond(u) and pred.get((u, d)) in ("S", "R")]
            n = len(items)
            ph_r = sum(1 for _, ph, _ in items if ph == "R")
            pr_r = sum(1 for _, _, pr in items if pr == "R")
            fp = sum(1 for _, ph, pr in items if ph == "S" and pr == "R")
            ph_s = n - ph_r
            comp_rows.append(dict(
                drug=drug, origin=origin, n=n,
                pct_phenotype_R=round(100 * ph_r / n, 1),
                pct_catalogue_R=round(100 * pr_r / n, 1),
                FP=fp, phenotype_S_den=ph_s,
                pct_catalogue_R_among_phenotype_S=round(100 * fp / ph_s, 1),
                pct_phenotype_S_among_catalogue_R=round(100 * fp / pr_r, 1)))
            print("COMPOSITION", comp_rows[-1])
    write_csv("mutation_matched_composition.csv", comp_rows)

    # ---------- MIC distributions (UKMYC, pred R) ----------
    # empirical threshold: max LOG2MIC with binary S / min with binary R, per drug
    thr = {}
    for drug in ("RIF", "INH", "EMB"):
        s_vals = [r["LOG2MIC"] for r in uk_chosen.values()
                  if r["DRUG"] == drug and r["BINARY_PHENOTYPE"] == "S"
                  and r["LOG2MIC"] is not None]
        r_vals = [r["LOG2MIC"] for r in uk_chosen.values()
                  if r["DRUG"] == drug and r["BINARY_PHENOTYPE"] == "R"
                  and r["LOG2MIC"] is not None]
        thr[drug] = (max(s_vals), min(r_vals))
        print(f"THRESHOLD {drug}: max log2MIC S={max(s_vals)} (MIC {2**max(s_vals):g}), "
              f"min log2MIC R={min(r_vals)} (MIC {2**min(r_vals):g})")

    mic_rows, mic_summary = [], []
    for drug in ("RIF", "INH", "EMB"):
        for scope, site_ok in [("all UKMYC sites", lambda r: True),
                               ("site 06 only", lambda r: r["SITEID"] == "06")]:
            for origin, cond in [("Pakistan", is_pak), ("non-Pakistan", is_nonpak),
                                 ("country missing", lambda u: country.get(u) is None)]:
                for subset, ph_want in [("all catalogue-R", None),
                                        ("discordant (phenotype S)", "S"),
                                        ("concordant R (phenotype R)", "R")]:
                    vals = [r["LOG2MIC"] for (u, d), r in uk_chosen.items()
                            if d == drug and site_ok(r) and cond(u)
                            and pred.get((u, d)) == "R"
                            and (ph_want is None or r["BINARY_PHENOTYPE"] == ph_want)
                            and r["LOG2MIC"] is not None]
                    if not vals:
                        continue
                    at_thr = sum(1 for v in vals if v == thr[drug][0])
                    mic_summary.append(dict(
                        drug=drug, scope=scope, origin=origin, subset=subset, n=len(vals),
                        median_MIC=round(2 ** statistics.median(vals), 4),
                        pct_at_highest_S_dilution=round(100 * at_thr / len(vals), 1),
                        highest_S_MIC=2 ** thr[drug][0]))
                    for v, n in sorted(Counter(vals).items()):
                        mic_rows.append(dict(drug=drug, scope=scope, origin=origin,
                                             subset=subset, log2MIC=v, MIC=2 ** v, n=n,
                                             pct_of_subset=round(100 * n / len(vals), 1)))
                    print(f"MIC {drug} {scope} {origin} {subset}: n={len(vals)} "
                          f"medianMIC={2**statistics.median(vals):g} "
                          f"at_thr={100*at_thr/len(vals):.1f}%")
    write_csv("mic_distribution.csv", mic_rows)
    write_csv("mic_summary.csv", mic_summary)

    # ---------- Figure: MIC distributions by origin (all UKMYC sites) ----------
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(2, 3, figsize=(12, 6.4), sharex=False)
    for j, drug in enumerate(("RIF", "INH", "EMB")):
        for i, (subset, title) in enumerate([
                ("all catalogue-R", "All catalogue-R isolates"),
                ("discordant (phenotype S)", "Discordant only (phenotype S)")]):
            ax = axes[i][j]
            series = {}
            for origin, cond, col in [("Pakistan", is_pak, "#c0392b"),
                                      ("non-Pakistan", is_nonpak, "#2471a3")]:
                vals = [r["LOG2MIC"] for (u, d), r in uk_chosen.items()
                        if d == drug and cond(u) and pred.get((u, d)) == "R"
                        and (subset == "all catalogue-R"
                             or r["BINARY_PHENOTYPE"] == "S")
                        and r["LOG2MIC"] is not None]
                series[origin] = (vals, col)
            all_vals = sorted({v for vals, _ in series.values() for v in vals})
            width = 0.38
            for k, (origin, (vals, col)) in enumerate(series.items()):
                cnt = Counter(vals)
                xs = [v + (k - 0.5) * width for v in all_vals]
                ys = [100 * cnt.get(v, 0) / len(vals) if vals else 0 for v in all_vals]
                ax.bar(xs, ys, width=width, color=col, label=f"{origin} (n={len(vals)})")
            # threshold between highest S and lowest R dilution
            x_thr = (thr[drug][0] + thr[drug][1]) / 2
            ax.axvline(x_thr, color="black", ls="--", lw=1)
            ax.text(x_thr - 0.08, ax.get_ylim()[1] * 0.97,
                    f"S ≤ {2**thr[drug][0]:.3g} mg/L", fontsize=7, rotation=90,
                    va="top", ha="right")
            ax.set_xticks(all_vals)
            ax.set_xticklabels([f"{2**v:.3g}" for v in all_vals], fontsize=7, rotation=45)
            ax.set_title(f"{drug} — {title}", fontsize=9)
            ax.grid(axis="y", alpha=0.3)
            if j == 0:
                ax.set_ylabel("% of group")
            if i == 1:
                ax.set_xlabel("UKMYC MIC (mg/L, log2 dilutions)")
            ax.legend(fontsize=7.5)
    fig.suptitle("UKMYC MIC distribution among catalogue-R isolates, by isolate origin "
                 "(all UKMYC sites, LOW quality excluded)", fontsize=10)
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(os.path.join(BASE, "figures", "mic_distribution_figure.png"), dpi=200)
    print("Wrote mic_distribution_figure.png")

if __name__ == "__main__":
    main()
