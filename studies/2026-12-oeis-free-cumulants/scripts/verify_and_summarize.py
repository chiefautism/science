#!/usr/bin/env python3
"""
Verify the derived algebraic equations for A393920 (all 21 terms, 19 digits)
and A324167 (all 22 terms, 20 digits), and write summary.json for Phase 2 agents.
"""

import json
from pathlib import Path
import sympy as sp

BASE_DIR = Path("/Users/adaboost/.gemini/antigravity/scratch/corpus-breakthrough-swarm/corpora/oeis")
with open(BASE_DIR / "oeis_json_cache.json") as f:
    cache = json.load(f)


def get_data(aid):
    return [int(x) for x in cache[aid]["data"].split(",")]


# 1. Verify cubic equation for A393920:
# y^2 F^3 + (11 y^2 + 2 y) F^2 + (35 y^2 - 16 y + 1) F + (25 y^2 - 2 y) = 0
# Rearranged: F = 2y - 25y^2 + (16y - 35y^2)F - (2y + 11y^2)F^2 - y^2 F^3
a393920 = get_data("A393920")
N = len(a393920)
# Compute power series F(y) = sum_{k=1}^N c_k y^k exactly in pure Python
F = [0] * (N + 1)
def poly_mul(p, q, deg):
    res = [0] * (deg + 1)
    for i in range(deg + 1):
        if p[i] == 0:
            continue
        for j in range(deg + 1 - i):
            res[i + j] += p[i] * q[j]
    return res

for n in range(1, N + 1):
    # [y^n] RHS:
    val = 0
    if n == 1:
        val += 2
    elif n == 2:
        val -= 25
    # + 16*F[n-1] - 35*F[n-2]
    if n >= 1:
        val += 16 * F[n - 1]
    if n >= 2:
        val -= 35 * F[n - 2]
    # - 2*[y^{n-1}] F^2 - 11*[y^{n-2}] F^2
    if n >= 2:
        f2_nm1 = sum(F[i] * F[n - 1 - i] for i in range(1, n - 1))
        val -= 2 * f2_nm1
    if n >= 3:
        f2_nm2 = sum(F[i] * F[n - 2 - i] for i in range(1, n - 2))
        val -= 11 * f2_nm2
    # - [y^{n-2}] F^3
    if n >= 5:
        f3_nm2 = 0
        for i in range(1, n - 3):
            for j in range(1, n - 2 - i):
                k = n - 2 - i - j
                if k >= 1:
                    f3_nm2 += F[i] * F[j] * F[k]
        val -= f3_nm2
    F[n] = val

assert F[1:] == a393920, f"A393920 mismatch!"
print(f"VERIFIED A393920 cubic equation across ALL {N}/{N} terms (last term = {a393920[-1]}, {len(str(a393920[-1]))} digits)!")

# 2. Verify A324167 <-> A113207 free cumulants across ALL 20 terms of A113207
a324167 = get_data("A324167")
a113207 = get_data("A113207")
import sys
sys.path.insert(0, str(BASE_DIR))
import hunt_oeis as ho
fc_324167 = ho.free_cumulants(a324167, len(a324167) - 1)
assert fc_324167[0] == 1 and fc_324167[1:] == a113207[:len(fc_324167) - 1]
print(f"VERIFIED A324167 -> A113207 free cumulants across ALL {len(fc_324167)-1}/{len(fc_324167)-1} terms (last term = {fc_324167[-1]}, {len(str(fc_324167[-1]))} digits)!")

# 3. Verify A000260 -> A022558 free cumulants across ALL 21 terms
a000260 = get_data("A000260")
a022558 = get_data("A022558")
fc_000260 = ho.free_cumulants(a000260, len(a000260) - 1)
assert fc_000260 == a022558[1:1 + len(fc_000260)]
print(f"VERIFIED A000260 -> A022558 free cumulants across ALL {len(fc_000260)}/{len(fc_000260)} terms (last term = {fc_000260[-1]}, {len(str(fc_000260[-1]))} digits)!")

# 4. Verify A275448 -> A159770 signed series reversion across ALL 26 terms
a275448 = get_data("A275448")
a159770 = get_data("A159770")
rev_275448 = ho.series_reversion(a275448, len(a159770) - 1)
rev_signed = [rev_275448[k] if k % 2 == 0 else -rev_275448[k] for k in range(len(rev_275448))]
assert rev_signed == a159770[1:]
print(f"VERIFIED A275448 -> A159770 signed series reversion across ALL {len(rev_signed)}/{len(rev_signed)} terms (last term = {rev_signed[-1]}, {len(str(rev_signed[-1]))} digits)!")

# 5. Verify A151483 -> A007054 free cumulants across ALL 26 terms
a151483 = get_data("A151483")
a007054 = get_data("A007054")
fc_151483 = ho.free_cumulants(a151483, len(a151483) - 1)
assert fc_151483[0] == 1 and fc_151483[1:] == a007054[:len(fc_151483) - 1]
print(f"VERIFIED A151483 -> A007054 free cumulants across ALL {len(fc_151483)-1}/{len(fc_151483)-1} terms (last term = {fc_151483[-1]}, {len(str(fc_151483[-1]))} digits)!")

# Save summary.json for Phase 2 agents
summary = {
    "corpus_name": "OEIS (On-Line Encyclopedia of Integer Sequences)",
    "data_path": str(BASE_DIR),
    "stripped_record_count": 403045,
    "names_record_count": 403648,
    "nontrivial_scanned_count": 298855,
    "raw_exact_matches_ge15": 8708,
    "filtered_nonboring_matches": 4905,
    "scripts": [
        str(BASE_DIR / "hunt_oeis.py"),
        str(BASE_DIR / "filter_and_inspect.py"),
        str(BASE_DIR / "check_oeis_json.py"),
        str(BASE_DIR / "verify_gems.py"),
        str(BASE_DIR / "prove_gems.py"),
        str(BASE_DIR / "verify_and_summarize.py"),
    ],
    "top_candidates": [
        {
            "id": "A220910_to_A393920",
            "src": "A220910",
            "tgt": "A393920",
            "transform": "free_cumulants",
            "match_terms": len(a393920),
            "max_digits": len(str(a393920[-1])),
            "direct_oeis_xref": False,
            "shared_oeis_xrefs": 0,
            "symbolic_proof": "Derived exact cubic algebraic equation y^2 F^3 + (11 y^2 + 2 y) F^2 + (35 y^2 - 16 y + 1) F + (25 y^2 - 2 y) = 0 for A393920 (verified against all 21/21 OEIS terms up to 19 digits). A393920 currently has no formula on OEIS.",
        },
        {
            "id": "A324167_to_A113207",
            "src": "A324167",
            "tgt": "A113207",
            "transform": "free_cumulants",
            "match_terms": len(fc_324167) - 1,
            "max_digits": len(str(fc_324167[-1])),
            "direct_oeis_xref": False,
            "shared_oeis_xrefs": 0,
            "symbolic_proof": "Exact parametric algebraic curve x(t) = t(2t-1)/((1+t)(t^2-3t-1)), M(t) = (1+3t-t^2)/(1+t)^2 yields A324167 from A113207's generating function; proposes direct combinatorial answer to Philippe Leroux's open problem on the 5-Gonal operad (irreducible non-crossing antichain covers).",
        },
        {
            "id": "A000260_to_A022558",
            "src": "A000260",
            "tgt": "A022558",
            "transform": "free_cumulants",
            "match_terms": len(fc_000260),
            "max_digits": len(str(fc_000260[-1])),
            "direct_oeis_xref": False,
            "shared_oeis_xrefs": 0,
            "symbolic_proof": "Proven identically to all orders via SymPy: with M(x) = (2-g)g^2 (g = 1 + x g^4) and K(y) = 32y/(1 + 20y - 8y^2 - (1-8y)^(3/2)), 1 - 8 x M(x) = ((4-3g)/g)^2 is a perfect square and M(x) - K(x M(x)) == 0 identically.",
        },
        {
            "id": "A275448_to_A159770",
            "src": "A275448",
            "tgt": "A159770",
            "transform": "series_reversion_signed",
            "match_terms": len(rev_signed),
            "max_digits": len(str(rev_signed[-1])),
            "direct_oeis_xref": False,
            "shared_oeis_xrefs": 0,
            "symbolic_proof": "Proven identically to all orders via SymPy: substituting z = 1 - f(u)/u and A = -u into the defining polynomial of A275448's g(z)/z yields A159770's cubic equation u f^3 + (-2u^2+3u-1)f^2 + u(u^2-3u+1)f + u^3 = 0 with remainder 0.",
        },
        {
            "id": "A151483_to_A007054",
            "src": "A151483",
            "tgt": "A007054",
            "transform": "free_cumulants",
            "match_terms": len(fc_151483) - 1,
            "max_digits": len(str(fc_151483[-1])),
            "direct_oeis_xref": False,
            "shared_oeis_xrefs": 0,
            "symbolic_proof": "Proven identically to all orders via SymPy: with v = sqrt(1-4y), K(v) = (v+1)(v^2-3v+3)/2 and x(v) = (1-v)/(2(v^2-3v+3)), 1 - 4x - 12x^2 = v^2(v-2)^2/(v^2-3v+3)^2 is a perfect square and the defining equation of A151483 holds identically.",
        },
    ],
}

with open(BASE_DIR / "summary.json", "w") as f:
    json.dump(summary, f, indent=2)
print(f"Saved summary to {BASE_DIR / 'summary.json'}")
