#!/usr/bin/env python3
"""
Inspect full OEIS JSON entries for top candidate gems (including A151335->A363682 and A345955->A003080)
and print their formulas, comments, xrefs, and exact data so we can symbolically verify each identity.
"""

import json
import re
from pathlib import Path
import sys

BASE_DIR = Path("/Users/adaboost/.gemini/antigravity/scratch/corpus-breakthrough-swarm/corpora/oeis")
sys.path.insert(0, str(BASE_DIR))
import check_oeis_json as coj

PAIRS = [
    ("A000260", "A022558", "free_cumulants"),
    ("A220910", "A393920", "free_cumulants"),
    ("A324167", "A113207", "free_cumulants"),
    ("A151483", "A007054", "free_cumulants"),
    ("A275448", "A159770", "series_reversion"),
    ("A151335", "A363682", "binomial"),
    ("A345955", "A003080", "euler"),
    ("A071679", "A200757", "series_reversion"),
]


def main():
    cache = coj.load_cache()
    for a, b, tf in PAIRS:
        ra = coj.fetch_oeis_json(a, cache)
        rb = coj.fetch_oeis_json(b, cache)
        ta = coj.extract_all_text(ra)
        tb = coj.extract_all_text(rb)
        refsa = set(re.findall(r"A\d{6}", ta)) - {a}
        refsb = set(re.findall(r"A\d{6}", tb)) - {b}
        direct = (b in refsa) or (a in refsb)
        shared = sorted(refsa & refsb)
        print("=" * 90)
        print(f"PAIR: {a} -> {b}  [{tf}]  direct_xref={direct}  shared_refs={len(shared)} {shared[:8]}")
        for aid, rec in [(a, ra), (b, rb)]:
            print(f"\n  [{aid}] offset={rec.get('offset')} | {rec.get('name')}")
            print(f"  data ({len(rec.get('data','').split(','))} terms): {rec.get('data','')[:120]}...")
            for f in rec.get("formula", [])[:6]:
                print(f"    FORMULA: {f}")
            for c in rec.get("comment", [])[:4]:
                print(f"    COMMENT: {c[:180]}")
            for x in rec.get("xref", [])[:3]:
                print(f"    XREF: {x[:180]}")
    coj.save_cache(cache)


if __name__ == "__main__":
    main()
