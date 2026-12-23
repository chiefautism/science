#!/usr/bin/env python3
"""
Select top high-digit, long-match, cross-domain candidates from candidates_filtered.json,
fetch their OEIS JSON pages to check for cross-references (direct & 1-hop),
and print detailed diagnostics.
"""

import json
import re
import time
from pathlib import Path
import requests

BASE_DIR = Path("/Users/adaboost/.gemini/antigravity/scratch/corpus-breakthrough-swarm/corpora/oeis")
CACHE_PATH = BASE_DIR / "oeis_json_cache.json"


def load_cache():
    if CACHE_PATH.exists():
        with open(CACHE_PATH) as f:
            return json.load(f)
    return {}


def save_cache(cache):
    with open(CACHE_PATH, "w") as f:
        json.dump(cache, f, indent=2)


def fetch_oeis_json(aid, cache):
    if aid in cache:
        return cache[aid]
    url = f"https://oeis.org/search?q=id:{aid}&fmt=json"
    r = requests.get(url, timeout=15, headers={"User-Agent": "OEIS-Discovery-Scout/1.0"})
    r.raise_for_status()
    data = r.json()
    if isinstance(data, list) and len(data) > 0:
        rec = data[0]
    elif isinstance(data, dict) and data.get("results"):
        rec = data["results"][0]
    else:
        rec = {}
    cache[aid] = rec
    time.sleep(0.25)
    return rec


def extract_all_text(rec):
    parts = []
    for k in ("name", "comment", "reference", "link", "formula", "example", "maple", "mathematica", "program", "xref"):
        v = rec.get(k, [])
        if isinstance(v, str):
            parts.append(v)
        elif isinstance(v, list):
            parts.extend(str(x) for x in v)
    return "\n".join(parts)


def main():
    with open(BASE_DIR / "candidates_filtered.json") as f:
        cands = json.load(f)

    # Focus on truly rich, high-digit, long-match, cross-domain candidates
    # Exclude pure "McKay-Thompson" vs "partitions" (well-known moonshine/eta-quotient) only after noting them,
    # and require max_matched_digits >= 8, full_match_len >= 18 (or >= 15 for hankel)
    rich = []
    for c in cands:
        if not c["cross_domain"]:
            continue
        if len(c["shared_words"]) > 1:
            continue
        min_len = 15 if "hankel" in c["transform"] else 20
        min_dig = 5 if "hankel" in c["transform"] else 10
        if c["full_match_len"] < min_len or c["max_matched_digits"] < min_dig:
            continue
        # Skip trivial "a(n) = Fibonacci..." or "Expansion of..." if both are generic
        rich.append(c)

    # Deduplicate by unordered pair of A-numbers (keep best transform)
    best_by_pair = {}
    for c in rich:
        pk = tuple(sorted([c["src"], c["tgt"]]))
        # Prefer rarer transforms
        tf_rank = {
            "hankel": 10, "hankel_shift1": 10,
            "free_cumulants": 9, "series_reversion": 9,
            "euler": 8, "euler_off1": 8,
            "zeta_logderiv": 7, "ogf_reciprocal": 7,
            "dirichlet_inverse": 7, "dirichlet_square": 7,
            "binomial": 6, "inv_binomial": 5,
            "cauchy_square": 5, "mobius": 4, "inv_mobius": 4,
        }.get(c["transform"], 1)
        score = tf_rank * 10 + min(c["full_match_len"], 35) + min(c["max_matched_digits"], 25) - len(c["shared_words"]) * 5
        c["rich_score"] = score
        if pk not in best_by_pair or score > best_by_pair[pk]["rich_score"]:
            best_by_pair[pk] = c

    ranked = sorted(best_by_pair.values(), key=lambda x: -x["rich_score"])
    print(f"Found {len(ranked)} rich high-digit cross-domain pairs.")

    # Print top 30 before fetching JSON
    for i, c in enumerate(ranked[:30], 1):
        print(f"{i:2d}. [{c['rich_score']:3d}] {c['transform']:16s} len={c['full_match_len']:2d} dig={c['max_matched_digits']:2d} sign={c['sign_mode']} | {c['src']} -> {c['tgt']}")
        print(f"    SRC: {c['src_name'][:115]}")
        print(f"    TGT: {c['tgt_name'][:115]}")

    # Fetch OEIS JSON for top 25 pairs and check direct + 1-hop cross-references!
    cache = load_cache()
    undocumented = []
    print("\n--- Checking OEIS JSON cross-references for top 25 pairs ---")
    for i, c in enumerate(ranked[:25], 1):
        try:
            r1 = fetch_oeis_json(c["src"], cache)
            r2 = fetch_oeis_json(c["tgt"], cache)
        except Exception as e:
            print(f"  [{i}] Error fetching {c['src']}/{c['tgt']}: {e}")
            continue
        t1 = extract_all_text(r1)
        t2 = extract_all_text(r2)
        refs1 = set(re.findall(r"A\d{6}", t1)) - {c["src"]}
        refs2 = set(re.findall(r"A\d{6}", t2)) - {c["tgt"]}
        direct_1_to_2 = c["tgt"] in refs1
        direct_2_to_1 = c["src"] in refs2
        shared_refs = sorted(refs1 & refs2)
        c["direct_xref"] = direct_1_to_2 or direct_2_to_1
        c["shared_refs_count"] = len(shared_refs)
        c["shared_refs_sample"] = shared_refs[:10]
        c["src_offset"] = r1.get("offset", "")
        c["tgt_offset"] = r2.get("offset", "")
        c["src_author"] = r1.get("author", "")
        c["tgt_author"] = r2.get("author", "")
        status = "KNOWN-XREF" if c["direct_xref"] else f"NO-DIRECT-XREF (shared={len(shared_refs)})"
        print(f"  {i:2d}. {c['src']} -> {c['tgt']} ({c['transform']}, len={c['full_match_len']}, dig={c['max_matched_digits']}): {status}")
        if not c["direct_xref"]:
            undocumented.append(c)

    save_cache(cache)

    print(f"\n=== UNDOCUMENTED (NO DIRECT OEIS XREF): {len(undocumented)} / 25 ===")
    for i, c in enumerate(undocumented, 1):
        print(f"{i:2d}. {c['src']} -> {c['tgt']} | {c['transform']} | len={c['full_match_len']} dig={c['max_matched_digits']} sign={c['sign_mode']} off=({c['src_off']},{c['out_off']},{c['tgt_off']}) | shared_refs={c['shared_refs_count']} {c['shared_refs_sample'][:5]}")
        print(f"    SRC ({c['src_offset']}): {c['src_name']}")
        print(f"    TGT ({c['tgt_offset']}): {c['tgt_name']}")

    with open(BASE_DIR / "top_undocumented.json", "w") as f:
        json.dump(undocumented, f, indent=2)


if __name__ == "__main__":
    main()
