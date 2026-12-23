#!/usr/bin/env python3
"""
Stage 1: Quantitative Pharmacovigilance Disproportionality Triage over 21M+ FDA FAERS Reports.
Scans 12 major modern drugs, computes exact ROR, ROR_025, PRR, IC, IC_025 against the full
21,054,159-report FAERS background, and caches FDA drug labels locally for the Stage 2 agent swarm.
"""

import json
import math
import os
import time
import urllib.parse
import urllib.request
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent
DATA_DIR = BASE_DIR / "data"
LABELS_DIR = DATA_DIR / "labels"
DATA_DIR.mkdir(parents=True, exist_ok=True)
LABELS_DIR.mkdir(parents=True, exist_ok=True)

API_KEY = os.environ.get("FDA_API_KEY", "").strip()
# Also check ~/.env safely without printing
if not API_KEY:
    env_path = Path.home() / ".env"
    if env_path.exists():
        for line in env_path.read_text().splitlines():
            if line.startswith("FDA_API_KEY="):
                API_KEY = line.split("=", 1)[1].strip().strip('"').strip("'")

DRUGS = [
    {"name": "TIRZEPATIDE", "class": "Dual GIP/GLP-1 receptor agonist", "brands": ["MOUNJARO", "ZEPBOUND"]},
    {"name": "SEMAGLUTIDE", "class": "GLP-1 receptor agonist", "brands": ["OZEMPIC", "WEGOVY", "RYBELSUS"]},
    {"name": "DUPILUMAB", "class": "IL-4/IL-13 receptor antagonist", "brands": ["DUPIXENT"]},
    {"name": "UPADACITINIB", "class": "JAK1 inhibitor", "brands": ["RINVOQ"]},
    {"name": "RIMEGEPANT", "class": "Oral CGRP receptor antagonist", "brands": ["NURTEC"]},
    {"name": "ERENUMAB", "class": "CGRP receptor monoclonal antibody", "brands": ["AIMOVIG"]},
    {"name": "ESKETAMINE", "class": "NMDA receptor antagonist", "brands": ["SPRAVATO"]},
    {"name": "EMPAGLIFLOZIN", "class": "SGLT2 inhibitor", "brands": ["JARDIANCE"]},
    {"name": "RISANKIZUMAB", "class": "IL-23 p19 monoclonal antibody", "brands": ["SKYRIZI"]},
    {"name": "OSIMERTINIB", "class": "3rd-gen EGFR tyrosine kinase inhibitor", "brands": ["TAGRISSO"]},
    {"name": "OZANIMOD", "class": "S1P1/S1P5 receptor modulator", "brands": ["ZEPOSIA"]},
    {"name": "TECLISTAMAB", "class": "BCMA x CD3 bispecific T-cell engager", "brands": ["TECVAYLI"]},
]

# Non-clinical administrative / procedural / device / generic terms to skip before background lookup
ADMIN_SKIP_SUBSTRINGS = [
    "OFF LABEL", "DRUG INEFFECTIVE", "PRODUCT DOSE", "INCORRECT DOSE", "INAPPROPRIATE SCHEDULE",
    "PRODUCT STORAGE", "DEVICE", "UNDERDOSE", "OVERDOSE", "PRODUCT USE", "MEDICATION ERROR",
    "THERAPY", "NONCOMPLIANCE", "NO ADVERSE EVENT", "CONDITION AGGRAVATED", "DRUG INTOLERANCE",
    "EXPIRED PRODUCT", "ACCIDENTAL EXPOSURE", "INTENTIONAL", "WRONG TECHNIQUE", "INJECTION SITE",
    "EXTRA DOSE", "MISSED DOSE", "DOSE", "POOR QUALITY", "PRODUCT QUALITY", "COUNTERFEIT",
    "SYRINGE", "NEEDLE", "PEN ", "PREFILLED", "UNAPPROVED", "CONTRAINDICATED", "PRESCRIBING",
    "DISPENSING", "LABELLING", "LABELING", "PACKAGING", "TEMPERATURE", "LEAKAGE", "MALFUNCTION",
    "BROKEN", "DROP", "COMPLAINT", "INSURANCE", "COST", "ECONOMIC", "SWITCH", "INTERCHANGE",
    "DEATH", "HOSPITALISATION", "SURGERY", "PROCEDURE", "TEST ", "SCAN ", "BIOPSY",
    "MATERNAL EXPOSURE", "EXPOSURE DURING PREGNANCY", "FOETAL EXPOSURE",
]

def is_admin_term(term: str) -> bool:
    u = term.upper()
    return any(sub in u for sub in ADMIN_SKIP_SUBSTRINGS)

REQ_COUNT = 0

def fda_get(endpoint: str, params: dict) -> dict | None:
    global REQ_COUNT
    if API_KEY:
        params["api_key"] = API_KEY
    # Build query string carefully; openFDA expects '+' not '%20' for AND/TO in search
    parts = []
    for k, v in params.items():
        if k == "search":
            # encode spaces as +, keep : " [ ] ( ) .
            encoded = urllib.parse.quote(str(v), safe=':+[]"().*')
            parts.append(f"{k}={encoded}")
        else:
            parts.append(f"{k}={urllib.parse.quote(str(v), safe='.')}")
    url = f"https://api.fda.gov/{endpoint}?" + "&".join(parts)
    for attempt in range(3):
        time.sleep(0.28)
        REQ_COUNT += 1
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "FAERS-Discovery-Swarm/1.0"})
            with urllib.request.urlopen(req, timeout=20) as resp:
                return json.loads(resp.read().decode("utf-8"))
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return None
            if e.code == 429:
                time.sleep(2.0 * (attempt + 1))
                continue
            print(f"HTTP {e.code} for {url[:120]}")
            return None
        except Exception as e:
            print(f"ERR {e} for {url[:120]}")
            time.sleep(1.0)
    return None

def compute_stats(a: int, n_drug: int, n_react: int, n_total: int) -> dict:
    b = max(n_drug - a, 1)
    c = max(n_react - a, 1)
    d = max(n_total - n_drug - n_react + a, 1)
    ror = (a * d) / (b * c)
    se = math.sqrt(1/a + 1/b + 1/c + 1/d)
    ror_025 = math.exp(math.log(ror) - 1.96 * se)
    ror_975 = math.exp(math.log(ror) + 1.96 * se)
    prr = (a / (a + b)) / (c / (c + d))
    expected = (n_drug * n_react) / n_total
    ic = math.log2((a + 0.5) / (expected + 0.5))
    ic_025 = ic - 3.3 * ((a + 0.5) ** -0.5) - 2.0 * ((a + 0.5) ** -1.5)
    return {
        "a": a,
        "expected": round(expected, 2),
        "ror": round(ror, 2),
        "ror_025": round(ror_025, 2),
        "ror_975": round(ror_975, 2),
        "prr": round(prr, 2),
        "ic": round(ic, 2),
        "ic_025": round(ic_025, 2),
    }

def main():
    # 1. Total FAERS reports
    meta = fda_get("drug/event.json", {"limit": 1})
    n_total = meta["meta"]["results"]["total"]
    last_updated = meta["meta"]["last_updated"]
    print(f"FAERS Total Reports: {n_total:,} (last updated {last_updated})")

    # Load reaction background cache if exists
    bg_cache_path = DATA_DIR / "reaction_bg_cache.json"
    bg_cache = json.loads(bg_cache_path.read_text()) if bg_cache_path.exists() else {}

    drug_raw = {}
    unique_reactions_to_lookup = set()

    # 2. Fetch per-drug total counts, top 100 reactions, and FDA labels
    for d in DRUGS:
        name = d["name"]
        q = f'patient.drug.openfda.generic_name.exact:"{name}"'
        tot_resp = fda_get("drug/event.json", {"search": q, "limit": 1})
        if not tot_resp:
            # fallback to medicinalproduct
            q = f'patient.drug.medicinalproduct:"{name}"'
            tot_resp = fda_get("drug/event.json", {"search": q, "limit": 1})
        if not tot_resp:
            print(f"[WARN] No FAERS data for {name}")
            continue
        n_drug = tot_resp["meta"]["results"]["total"]

        rx_resp = fda_get("drug/event.json", {
            "search": q,
            "count": "patient.reaction.reactionmeddrapt.exact",
            "limit": 100,
        })
        rx_list = rx_resp.get("results", []) if rx_resp else []
        filtered = []
        for item in rx_list:
            term = item["term"]
            cnt = item["count"]
            if cnt < 20:
                continue
            if is_admin_term(term):
                continue
            filtered.append({"term": term, "count": cnt})
            if term not in bg_cache:
                unique_reactions_to_lookup.add(term)

        drug_raw[name] = {
            "name": name,
            "class": d["class"],
            "brands": d["brands"],
            "query": q,
            "n_drug": n_drug,
            "reactions": filtered,
        }
        print(f"  {name:15s}: {n_drug:7,} reports | {len(filtered):2d} clinical candidate reactions")

        # Fetch and cache FDA label
        label_file = LABELS_DIR / f"{name.lower()}.json"
        if not label_file.exists():
            lbl = fda_get("drug/label.json", {
                "search": f'openfda.generic_name.exact:"{name}"',
                "limit": 1,
            })
            if not lbl or not lbl.get("results"):
                lbl = fda_get("drug/label.json", {
                    "search": f'openfda.brand_name.exact:"{d["brands"][0]}"',
                    "limit": 1,
                })
            if lbl and lbl.get("results"):
                r = lbl["results"][0]
                keep_fields = [
                    "boxed_warning", "indications_and_usage", "warnings_and_cautions",
                    "warnings", "adverse_reactions", "drug_interactions",
                    "clinical_pharmacology", "use_in_specific_populations",
                    "contraindications", "effective_time",
                ]
                slim = {k: r.get(k) for k in keep_fields if k in r}
                slim["openfda"] = {
                    "brand_name": r.get("openfda", {}).get("brand_name", []),
                    "generic_name": r.get("openfda", {}).get("generic_name", []),
                }
                label_file.write_text(json.dumps(slim, indent=2))
                print(f"    -> Cached FDA label ({label_file.stat().st_size:,} bytes)")
            else:
                print(f"    -> [WARN] No FDA label found for {name}")

    # 3. Fetch background counts for unique reactions
    # Limit to reactions that appear in top 60 of each drug to keep API budget super clean
    print(f"\nLooking up background FAERS counts for {len(unique_reactions_to_lookup)} unique MedDRA terms...")
    for idx, term in enumerate(sorted(unique_reactions_to_lookup), 1):
        resp = fda_get("drug/event.json", {
            "search": f'patient.reaction.reactionmeddrapt.exact:"{term}"',
            "limit": 1,
        })
        n_react = resp["meta"]["results"]["total"] if resp else 0
        bg_cache[term] = n_react
        if idx % 50 == 0:
            bg_cache_path.write_text(json.dumps(bg_cache, indent=2))
            print(f"  ... {idx}/{len(unique_reactions_to_lookup)} looked up (total API calls: {REQ_COUNT})")
    bg_cache_path.write_text(json.dumps(bg_cache, indent=2))

    # 4. Compute disproportionality metrics and rank anomalies per drug
    triage_output = {
        "faers_total": n_total,
        "last_updated": last_updated,
        "api_calls_used": REQ_COUNT,
        "drugs": {},
    }
    total_anomalies = 0
    for name, info in drug_raw.items():
        anomalies = []
        for rx in info["reactions"]:
            term = rx["term"]
            a = rx["count"]
            n_react = bg_cache.get(term, 0)
            if n_react < a:
                n_react = a
            stats = compute_stats(a, info["n_drug"], n_react, n_total)
            stats["term"] = term
            stats["n_react_global"] = n_react
            # Strict statistical signal threshold: ROR_025 >= 2.5 AND IC_025 >= 1.2 AND a >= 25
            if stats["a"] >= 25 and stats["ror_025"] >= 2.5 and stats["ic_025"] >= 1.2:
                anomalies.append(stats)
        # Sort by IC_025 descending (balances effect size and sample size)
        anomalies.sort(key=lambda x: (x["ic_025"], x["ror_025"]), reverse=True)
        triage_output["drugs"][name] = {
            "name": name,
            "class": info["class"],
            "brands": info["brands"],
            "query": info["query"],
            "n_drug": info["n_drug"],
            "n_anomalies": len(anomalies),
            "anomalies": anomalies[:35],  # Top 35 strongest signals per drug
        }
        total_anomalies += len(anomalies[:35])
        top3 = ", ".join(f"{x['term']} (n={x['a']}, ROR={x['ror']}, IC025={x['ic_025']})" for x in anomalies[:3])
        print(f"  {name:15s}: {len(anomalies):2d} signals | Top 3: {top3}")

    out_path = DATA_DIR / "stage1_triage.json"
    out_path.write_text(json.dumps(triage_output, indent=2))
    print(f"\nDONE! Saved {total_anomalies} top statistical anomalies across {len(drug_raw)} drugs to {out_path}")
    print(f"Total openFDA API requests used: {REQ_COUNT}")

if __name__ == "__main__":
    main()
