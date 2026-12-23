#!/usr/bin/env python3
"""
100% live-API reproduction script for Breakthrough 1:
  PI3K / AKT / mTORC1 Pathway Inhibition -> Vasomotor Hot Flush Suppression
  across 13 blinded Phase 2/3 placebo-controlled RCTs on ClinicalTrials.gov.

Queries ClinicalTrials.gov API v2 directly (no local cache required), extracts
arm-level 'Hot flush' counts from `resultsSection.adverseEventsModule.otherEvents`,
and computes exact stratified Cochran-Mantel-Haenszel OR, 95% CI, Z, p-value,
I^2 heterogeneity, and Leave-One-Out sensitivity.

Usage:
  uv run --with requests --with scipy python3 reproduce.py
  # or: pip install requests scipy && python3 reproduce.py
"""
import math
import sys
import requests
from scipy.stats import norm

# All 13 blinded Phase 2/3 placebo-controlled oncology/endocrine RCTs
# Format: (nct, trial_name, drug, node, setting, active_group_substrings, placebo_group_substrings)
PI3K_AKT_MTOR_TRIALS = [
    ("NCT00876395", "BOLERO-1",      "Everolimus",   "mTORC1", "Breast (Trastuzumab+Paclitaxel)", ["everolimus"], ["placebo"]),
    ("NCT00863655", "BOLERO-2",      "Everolimus",   "mTORC1", "Breast (Exemestane)",             ["everolimus"], ["placebo"]),
    ("NCT01007942", "BOLERO-3",      "Everolimus",   "mTORC1", "Breast (Trastuzumab+Vinorelbine)",["everolimus"], ["placebo"]),
    ("NCT01610284", "BELLE-2",       "Buparlisib",   "PI3K",   "Breast (Fulvestrant)",            ["bkm120"],     ["placebo"]),
    ("NCT01633060", "BELLE-3",       "Buparlisib",   "PI3K",   "Breast (Fulvestrant)",            ["bkm120"],     ["placebo"]),
    ("NCT01923168", "NEO-ORB/Ph2",   "Alpel+Bupar",  "PI3K",   "Breast (Letrozole)",              ["alpelisib", "buparlisib"], ["placebo"]),
    ("NCT02437318", "SOLAR-1",       "Alpelisib",    "PI3K",   "Breast (Fulvestrant)",            ["alpelisib + fulvestrant"], ["placebo + fulvestrant"]),
    ("NCT02340221", "SANDPIPER",     "Taselisib",    "PI3K",   "Breast (Fulvestrant)",            ["taselisib"],  ["placebo"]),
    ("NCT02273973", "LORELEI",       "Taselisib",    "PI3K",   "Breast (Letrozole)",              ["taselisib"],  ["placebo"]),
    ("NCT04305496", "CAPItello-291", "Capivasertib", "AKT",    "Breast (Fulvestrant, Global)",    ["capi (global cohort)"], ["placebo (global cohort)"]),
    ("NCT04493853", "CAPItello-281", "Capivasertib", "AKT",    "Prostate (Abiraterone)",          ["capivasertib"], ["placebo"]),
    ("NCT03072238", "IPATential150", "Ipatasertib",  "AKT",    "Prostate (Abiraterone)",          ["ipat + abi"], ["pbo + abi"]),
    ("NCT01485861", "Ph2 Ipat",      "Ipatasertib",  "AKT",    "Prostate (Abiraterone, Ph2)",     ["phase ii: ipatasertib"], ["phase ii: placebo"]),
]


def fetch_hot_flush(nct: str, active_pats: list[str], placebo_pats: list[str]):
    url = f"https://clinicaltrials.gov/api/v2/studies/{nct}"
    r = requests.get(url, params={"fields": "AdverseEventsModule"}, timeout=20)
    r.raise_for_status()
    ae = r.json().get("resultsSection", {}).get("adverseEventsModule", {})
    groups = ae.get("eventGroups", [])

    act_ids, pbo_ids = set(), set()
    for g in groups:
        gid = g.get("id")
        title = (g.get("title") or "").strip().lower()
        if "post-treatment" in title or "all patients" in title:
            continue
        if any(p in title for p in placebo_pats) and not any(a in title for a in active_pats if a != "placebo"):
            pbo_ids.add(gid)
        elif any(a in title for a in active_pats):
            act_ids.add(gid)

    # Some trials (e.g. BOLERO-2) list 'Hot flush' twice across two assessment rows; take the higher/primary all-causality row
    best = None
    for ev in ae.get("otherEvents", []):
        if (ev.get("term") or "").strip().lower() != "hot flush":
            continue
        a = n1 = c = n0 = 0
        for st in ev.get("stats", []):
            gid = st.get("groupId")
            if gid in act_ids:
                a += st.get("numAffected") or 0
                n1 += st.get("numAtRisk") or 0
            elif gid in pbo_ids:
                c += st.get("numAffected") or 0
                n0 += st.get("numAtRisk") or 0
        if n1 > 0 and n0 > 0:
            if best is None or (a + c) > (best[0] + best[2]):
                best = (a, n1, c, n0)
    if best is None:
        raise RuntimeError(f"Could not extract Hot flush counts for {nct}")
    return best


def cmh(tables):
    num = den = diff = var = 0.0
    ta = tn1 = tc = tn0 = np_ = nh_ = 0
    for a, n1, c, n0 in tables:
        b, d = n1 - a, n0 - c
        N = n1 + n0
        ta += a; tn1 += n1; tc += c; tn0 += n0
        num += a * d / N
        den += b * c / N
        E = n1 * (a + c) / N
        V = (n1 * n0 * (a + c) * (b + d)) / (N * N * (N - 1))
        diff += (a - E)
        var += V
        if a / n1 < c / n0: np_ += 1
        elif a / n1 > c / n0: nh_ += 1
    or_val = num / den
    z = math.copysign(max(0.0, abs(diff) - 0.5) / math.sqrt(var), diff)
    p = 2.0 * norm.sf(abs(z))
    log_or = math.log(or_val)
    se = abs(log_or / z)
    lo, hi = math.exp(log_or - 1.96 * se), math.exp(log_or + 1.96 * se)
    return dict(k=len(tables), np=np_, nh=nh_, or_val=or_val, lo=lo, hi=hi, z=z, p=p, ta=ta, tn1=tn1, tc=tc, tn0=tn0)


def i_squared(tables):
    ys, ws = [], []
    for a, n1, c, n0 in tables:
        b, d = n1 - a, n0 - c
        if 0 in (a, b, c, d):
            a, b, c, d = a + 0.5, b + 0.5, c + 0.5, d + 0.5
        ys.append(math.log((a * d) / (b * c)))
        ws.append(1.0 / (1/a + 1/b + 1/c + 1/d))
    ybar = sum(w * y for w, y in zip(ws, ys)) / sum(ws)
    Q = sum(w * (y - ybar) ** 2 for w, y in zip(ws, ys))
    df = len(ys) - 1
    return max(0.0, (Q - df) / Q * 100.0) if Q > 0 else 0.0


def main():
    print("Fetching live arm-level 'Hot flush' AE tables from ClinicalTrials.gov API v2...\n")
    rows = []
    for nct, name, drug, node, setting, ap, pp in PI3K_AKT_MTOR_TRIALS:
        a, n1, c, n0 = fetch_hot_flush(nct, ap, pp)
        rows.append((nct, name, drug, node, setting, a, n1, c, n0))
        print(f"  {nct} | {name:14s} | {drug:12s} ({node:6s}) | Active: {a:3d}/{n1:3d} ({100*a/n1:5.1f}%) vs Placebo: {c:3d}/{n0:3d} ({100*c/n0:5.1f}%)")

    print("\n" + "=" * 92)
    print("STRATIFIED COCHRAN-MANTEL-HAENSZEL META-ANALYSIS (LIVE CLINICALTRIALS.GOV API v2)")
    print("=" * 92)
    subsets = [
        ("PI3K + mTORC1 (9 Breast RCTs)", [r for r in rows if r[3] in ("PI3K", "mTORC1")]),
        ("  - mTORC1 only (3 RCTs)",       [r for r in rows if r[3] == "mTORC1"]),
        ("  - PI3K only (6 RCTs)",         [r for r in rows if r[3] == "PI3K"]),
        ("  - AKT only (4 RCTs)",          [r for r in rows if r[3] == "AKT"]),
        ("ALL PI3K/AKT/mTORC1 (13 RCTs)",  rows),
    ]
    for label, sub in subsets:
        tbls = [(r[5], r[6], r[7], r[8]) for r in sub]
        st = cmh(tbls)
        i2 = i_squared(tbls)
        print(
            f"{label:32s} | {st['np']:2d}P/{st['nh']}H | OR={st['or_val']:.3f} ({st['lo']:.3f}-{st['hi']:.3f}) | "
            f"z={st['z']:6.2f} | p={st['p']:.2e} | I2={i2:4.1f}% | "
            f"{st['ta']}/{st['tn1']} ({100*st['ta']/st['tn1']:.1f}%) vs {st['tc']}/{st['tn0']} ({100*st['tc']/st['tn0']:.1f}%)"
        )

    # Leave-One-Out sensitivity across all 13 RCTs
    worst_p, worst_name = 0.0, ""
    for i in range(len(rows)):
        tbls = [(r[5], r[6], r[7], r[8]) for j, r in enumerate(rows) if j != i]
        p = cmh(tbls)["p"]
        if p > worst_p:
            worst_p, worst_name = p, rows[i][1]
    print(f"\nLeave-One-Out worst p-value (all 13 RCTs): p = {worst_p:.2e} (dropping {worst_name})")


if __name__ == "__main__":
    main()
