#!/usr/bin/env python3
"""Independent v3 numeric checks from raw CRyPTIC parquet tables.

Recomputes, with a separate implementation of the documented deduplication
rules: routine-only specificity/PPV, U-as-R specificity, Pakistan EMB
by-source specificity/PPV/prevalence, and site-06 EMB specificity.
Analysis by Mahee (AI collaborator), 2026-12-28; authors to verify.
Run: python3 scripts/manuscript_v3_checks.py
"""
import math, os
from collections import defaultdict
import pyarrow.parquet as pq

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # repository root
DRUGS = ["RIF", "INH", "EMB", "PZA"]
Q = {"HIGH": 0, "MEDIUM": 1, "LOW": 2}

def load(name):
    return pq.read_table(os.path.join(BASE, "data", name + ".parquet")).to_pylist()

def mrank(r):
    if r["METHOD_2"] == "microdilution plate": return 0
    if r["METHOD_2"] == "MGIT": return 1
    if r["METHOD_1"] == "liquid media": return 2
    if r["METHOD_1"] == "solid media": return 3
    return 4

def dedup(rows):
    groups = defaultdict(list)
    for r in rows:
        if r["PHENOTYPE"] in ("S", "R"):
            groups[(r["UNIQUEID"], r["DRUG"])].append(r)
    out = {}
    for key, rs in groups.items():
        best = min((Q[r["QUALITY"]], mrank(r)) for r in rs)
        tier = [r for r in rs if (Q[r["QUALITY"]], mrank(r)) == best]
        if len({r["PHENOTYPE"] for r in tier}) == 1:
            out[key] = tier[0]
    return out

def wilson(k, n):
    if n == 0: return (float('nan'), float('nan'), float('nan'))
    z = 1.959964; p = k/n; d = 1+z*z/n
    c = (p+z*z/(2*n))/d
    h = z*math.sqrt(p*(1-p)/n+z*z/(4*n*n))/d
    return p, max(0, c-h), min(1, c+h)

def newcombe(k1, n1, k2, n2):
    p1, l1, u1 = wilson(k1, n1); p2, l2, u2 = wilson(k2, n2)
    d = p1-p2
    lo = d - math.sqrt((p1-l1)**2 + (u2-p2)**2)
    hi = d + math.sqrt((u1-p1)**2 + (p2-l2)**2)
    return d, lo, hi

country = {r["UNIQUEID"]: r["COUNTRY_CODE"] for r in load("DST_SAMPLES")}
pred = {(r["UNIQUEID"], r["DRUG"]): r["PREDICTION"] for r in load("PREDICTIONS")}
dst = [r for r in load("DST_MEASUREMENTS") if r["DRUG"] in DRUGS]

def cells(chosen, drug, origin, u_as_r=False):
    tp=fn=tn=fp=0
    for (uid, d), r in chosen.items():
        if d != drug: continue
        c = country.get(uid)
        if origin == "Pakistan" and c != "PAK": continue
        if origin == "Non-Pakistan" and c in (None, "PAK"): continue
        pr = pred.get((uid, d))
        if u_as_r and pr == "U": pr = "R"
        if pr not in ("S", "R"): continue
        ph = r["PHENOTYPE"]
        if ph == "R" and pr == "R": tp += 1
        elif ph == "R": fn += 1
        elif pr == "S": tn += 1
        else: fp += 1
    return tp, fn, tn, fp

def show(label, chosen, u_as_r=False):
    print("\n" + label)
    got = {}
    for drug in DRUGS:
        for origin in ("Pakistan", "Non-Pakistan"):
            tp, fn, tn, fp = cells(chosen, drug, origin, u_as_r)
            got[(drug, origin)] = (tp, fn, tn, fp)
            spec = wilson(tn, tn+fp); ppv = wilson(tp, tp+fp)
            prev = (tp+fn)/(tp+fn+tn+fp) if tp+fn+tn+fp else float('nan')
            print(f"{drug} {origin}: n={tp+fn+tn+fp} TP/FN/TN/FP={tp}/{fn}/{tn}/{fp} "
                  f"prev={prev:.6f} spec={spec[0]:.6f} ({spec[1]:.3f}-{spec[2]:.3f}) {tn}/{tn+fp} "
                  f"PPV={ppv[0]:.6f} ({ppv[1]:.3f}-{ppv[2]:.3f}) {tp}/{tp+fp}")
        a, b = got[(drug, "Pakistan")], got[(drug, "Non-Pakistan")]
        if a[0]+a[3] and b[0]+b[3]:
            d = newcombe(a[0], a[0]+a[3], b[0], b[0]+b[3])
            print(f"{drug} PPV diff Pak-nonPak={d[0]:+.6f} ({d[1]:+.3f} to {d[2]:+.3f})")
        if a[2]+a[3] and b[2]+b[3]:
            d = newcombe(a[2], a[2]+a[3], b[2], b[2]+b[3])
            print(f"{drug} spec diff Pak-nonPak={d[0]:+.6f} ({d[1]:+.3f} to {d[2]:+.3f})")
    return got

primary = dedup(dst)
routine = dedup([r for r in dst if r["SOURCE"] != "CRyPTIC"])
uk_excl_low = dedup([r for r in dst if r["SOURCE"] == "CRyPTIC" and r["QUALITY"] != "LOW"])
show("PRIMARY", primary)
show("ROUTINE-ONLY", routine)
show("PRIMARY U-AS-R", primary, u_as_r=True)
show("UKMYC-ONLY EXCL LOW", uk_excl_low)

print("\nPAKISTAN EMB BY SOURCE (dedup within source; all quality tiers retained)")
for src in ("CRyPTIC", "NEJM2018", "WHO2019"):
    chosen = dedup([r for r in dst if r["SOURCE"] == src])
    tp, fn, tn, fp = cells(chosen, "EMB", "Pakistan")
    spec = wilson(tn, tn+fp); ppv = wilson(tp, tp+fp)
    print(f"{src}: n={tp+fn+tn+fp} TP/FN/TN/FP={tp}/{fn}/{tn}/{fp} "
          f"prev={(tp+fn)/(tp+fn+tn+fp):.6f} spec={spec[0]:.6f} ({spec[1]:.3f}-{spec[2]:.3f}) {tn}/{tn+fp} "
          f"PPV={ppv[0]:.6f} ({ppv[1]:.3f}-{ppv[2]:.3f}) {tp}/{tp+fp}")

# Site 06 from UKMYC_PHENOTYPES: binary phenotype, one row per isolate-drug in source table.
uk = load("UKMYC_PHENOTYPES")
print("\nSITE 06 EMB (UKMYC_PHENOTYPES binary phenotype)")
for origin in ("Pakistan", "Non-Pakistan"):
    tp=fn=tn=fp=0; seen=set()
    for r in uk:
        if r["DRUG"] != "EMB" or str(r.get("SITEID")) != "06": continue
        uid = r["UNIQUEID"]; c = country.get(uid)
        if origin == "Pakistan" and c != "PAK": continue
        if origin == "Non-Pakistan" and c in (None, "PAK"): continue
        if uid in seen: continue
        seen.add(uid)
        pr = pred.get((uid, "EMB")); ph = r["BINARY_PHENOTYPE"]
        if pr not in ("S", "R") or ph not in ("S", "R"): continue
        if ph == "R" and pr == "R": tp += 1
        elif ph == "R": fn += 1
        elif pr == "S": tn += 1
        else: fp += 1
    spec = wilson(tn, tn+fp); ppv = wilson(tp, tp+fp)
    print(f"{origin}: n={tp+fn+tn+fp} TP/FN/TN/FP={tp}/{fn}/{tn}/{fp} "
          f"spec={spec[0]:.6f} ({spec[1]:.3f}-{spec[2]:.3f}) {tn}/{tn+fp} "
          f"PPV={ppv[0]:.6f} ({ppv[1]:.3f}-{ppv[2]:.3f}) {tp}/{tp+fp}")
