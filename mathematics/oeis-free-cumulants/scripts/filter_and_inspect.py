#!/usr/bin/env python3
"""
Filter candidates_raw.json to surface genuinely deep, non-trivial, cross-domain
exact matches across each transform type, verifying across ALL available terms
in stripped.gz (not capped at 35) and filtering out known/trivial patterns.
"""

import gzip
import json
import re
from collections import defaultdict
from pathlib import Path

BASE_DIR = Path("/Users/adaboost/.gemini/antigravity/scratch/corpus-breakthrough-swarm/corpora/oeis")

# Import transform functions from hunt_oeis
import sys
sys.path.insert(0, str(BASE_DIR))
import hunt_oeis as ho


def is_boring_pair(c):
    s = c["src_name"].lower()
    t = c["tgt_name"].lower()
    tf = c["transform"]

    # Filter out "mod <big>" or "not divisible by <big>" or "less than <big>" which cause finite-prefix coincidences
    for txt in (s, t):
        if re.search(r"\bmod\s+\d{2,}", txt):
            return True
        if re.search(r"not divisible by \d{2,}", txt):
            return True
        if re.search(r"multiples of \d{2,}", txt):
            return True
        if re.search(r"at most \d{2,}", txt):
            return True
        if re.search(r"without \d{2,}", txt):
            return True

    # Filter out standard partition <-> divisor-sum zeta_logderiv pairs
    if tf == "zeta_logderiv":
        if ("partition" in s or "product_" in s) and ("divisor" in t or "sigma" in t):
            return True

    # Filter out explicit transform definitions ("Euler transform of ...", "Binomial transform of ...", "Inverse of ...", "Hankel transform of ...")
    explicit_phrases = [
        "euler transform", "inverse euler", "binomial transform", "inverse binomial",
        "moebius transform", "mobius transform", "hankel transform", "reversion of",
        "series reversion", "dirichlet inverse", "free cumulant", "logarithmic derivative",
        "reciprocal of", "1 / (", "1/(", "1 / a", "self-convolution", "convolution of",
    ]
    for p in explicit_phrases:
        if p in s or p in t:
            return True

    # Filter out pure formula-only definitions where one sequence is literally just "Expansion of ..." of a simple rational function
    # (keep if it's a named mathematical object or deep modular/continued-fraction/combinatorial/physical object)
    if re.match(r"^(expansion of |g\.f\.:|a\(n\)\s*=|coefficients of )", s) and re.match(r"^(expansion of |g\.f\.:|a\(n\)\s*=|coefficients of )", t):
        return True

    return False


def compute_full_transform(tf, vals, src_off):
    v = vals[src_off:]
    max_n = min(len(v), 60)
    if tf in ("euler", "euler_off1"):
        return ho.euler_transform(v, max_n)
    elif tf == "mobius":
        return ho.mobius_transform(v, max_n)
    elif tf == "inv_mobius":
        return ho.inv_mobius_transform(v, max_n)
    elif tf == "binomial":
        return ho.binomial_transform(v, max_n, False)
    elif tf == "inv_binomial":
        return ho.binomial_transform(v, max_n, True)
    elif tf == "zeta_logderiv":
        return ho.log_deriv_ogf(v, max_n)
    elif tf == "ogf_reciprocal":
        return ho.ogf_reciprocal(v, max_n)
    elif tf == "series_reversion":
        return ho.series_reversion(v, min(max_n, 45))
    elif tf == "free_cumulants":
        return ho.free_cumulants(v, min(max_n, 45))
    elif tf == "dirichlet_inverse":
        return ho.dirichlet_inverse(v, max_n)
    elif tf == "cauchy_square":
        return ho.cauchy_self_conv(v, max_n)
    elif tf == "dirichlet_square":
        return ho.dirichlet_self_conv(v, max_n)
    elif tf in ("hankel", "hankel_shift1"):
        return ho.hankel_transform_exact(v, min((len(v) + 1) // 2, 30))
    return None


def main():
    seqs, names = ho.load_oeis()
    with open(BASE_DIR / "candidates_raw.json") as f:
        cands = json.load(f)
    print(f"Loaded {len(cands)} raw candidates")

    filtered = []
    for c in cands:
        if is_boring_pair(c):
            continue
        # Re-verify to FULL available length (up to 60 terms)
        src_vals = seqs[c["src"]]
        tgt_vals = seqs[c["tgt"]]
        out_full = compute_full_transform(c["transform"], src_vals, c["src_off"])
        if out_full is None:
            continue
        out_slice = out_full[c["out_off"]:]
        full_match = ho.verify_full_match(out_slice, tgt_vals, c["tgt_off"], c["sign_mode"])
        if full_match < 15:
            continue
        c["full_match_len"] = full_match
        # Check growth rate / richness (max abs value in matched terms)
        max_val = max(abs(x) for x in out_slice[:full_match])
        c["max_matched_digits"] = len(str(max_val))
        filtered.append(c)

    print(f"Filtered to {len(filtered)} non-boring full-verified candidates")

    by_tf = defaultdict(list)
    for c in filtered:
        by_tf[c["transform"]].append(c)

    for tf, lst in sorted(by_tf.items()):
        # Sort by cross_domain, zero shared words, max_matched_digits, full_match_len
        lst.sort(key=lambda x: (
            -int(x["cross_domain"]),
            -int(len(x["shared_words"]) == 0),
            -min(x["full_match_len"], 40),
            -min(x["max_matched_digits"], 30),
        ))
        print(f"\n================ {tf} ({len(lst)} candidates) ================")
        for i, c in enumerate(lst[:8], 1):
            print(f"  {i}. {c['src']} -> {c['tgt']} | len={c['full_match_len']} (src={c['src_len']},tgt={c['tgt_len']}) digits={c['max_matched_digits']} cd={c['cross_domain']} sign={c['sign_mode']} off=({c['src_off']},{c['out_off']},{c['tgt_off']})")
            print(f"     SRC ({c['src_domains']}): {c['src_name'][:120]}")
            print(f"     TGT ({c['tgt_domains']}): {c['tgt_name'][:120]}")

    with open(BASE_DIR / "candidates_filtered.json", "w") as f:
        json.dump(filtered, f, indent=2)


if __name__ == "__main__":
    main()
