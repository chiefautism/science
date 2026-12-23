#!/usr/bin/env python3
"""
OEIS Cross-Domain Exact Mathematical Relationship Hunter.
Scans all ~403,000 OEIS sequences for non-trivial exact transform identities
connecting unrelated branches of mathematics/physics.
"""

import gzip
import json
import math
import re
import time
from collections import defaultdict
from pathlib import Path

BASE_DIR = Path("/Users/adaboost/.gemini/antigravity/scratch/corpus-breakthrough-swarm/corpora/oeis")
STRIPPED_PATH = BASE_DIR / "stripped.gz"
NAMES_PATH = BASE_DIR / "names.gz"

# Stopwords for name similarity filtering
STOPWORDS = {
    "a", "an", "the", "of", "in", "to", "for", "with", "on", "at", "by", "from",
    "and", "or", "is", "are", "be", "that", "which", "as", "into", "of", "n",
    "number", "numbers", "sequence", "expansion", "terms", "integers", "integer",
    "positive", "nonnegative", "negative", "sum", "sums", "coefficients", "powers",
    "powers", "such", "whose", "where", "when", "all", "not", "no", "one", "two",
    "three", "four", "five", "first", "second", "third", "given", "defined",
    "generating", "function", "series", "formula", "array", "triangle", "table",
    "read", "rows", "columns", "row", "column", "k", "m", "x", "y", "z", "i", "j",
    "1", "2", "3", "4", "5", "0", "n-th", "nth", "a(n)", "b(n)", "c(n)", "f(n)",
    "g(n)", "s(n)", "t(n)", "p(n)", "q(n)", "equals", "equal", "mod", "modulo",
    "base", "decimal", "binary", "value", "values", "count", "total", "size",
    "length", "order", "degree", "index", "indices", "set", "sets", "elements",
    "having", "containing", "without", "using", "each", "other", "same", "than",
    "less", "greater", "most", "least", "between", "over", "under", "up", "down",
}

DOMAIN_KEYWORDS = {
    "number_theory": {"prime", "primes", "divisor", "divisors", "totient", "mobius", "dirichlet", "modular", "congruence", "quadratic", "residue", "legendre", "jacobi", "kronecker", "elliptic", "zeta", "riemann", "bernoulli", "eulerian", "cyclotomic", "ramanujan", "dedekind", "eta", "theta", "j-invariant", "hecke", "galois", "ideal", "class", "discriminant", "diophantine", "pell", "continued", "fraction", "convergents", "farey", "stern", "collatz", "aliquot", "sigma", "omega", "radical", "squarefree", "palindromic", "repunit", "mersenne", "fermat", "carmichael"},
    "graphs_maps": {"graph", "graphs", "tree", "trees", "forest", "forests", "planar", "map", "maps", "triangulation", "triangulations", "spanning", "chromatic", "tutte", "clique", "matching", "matchings", "hamiltonian", "eulerian", "digraph", "tournament", "tournaments", "bipartite", "hypergraph", "cactus", "cacti", "unlabeled", "labeled", "connected", "biconnected", "2-connected", "3-connected", "cubic", "regular", "bipartite", "embedding", "genus", "orientable", "quadrangulation"},
    "algebra_groups": {"group", "groups", "lie", "algebra", "algebras", "ring", "rings", "field", "fields", "module", "modules", "representation", "representations", "character", "characters", "weyl", "coxeter", "root", "roots", "dynkin", "hecke", "hopf", "operad", "operads", "koszul", "cohomology", "homology", "homotopy", "betti", "poincare", "hilbert", "syzygy", "groebner", "monoid", "semigroup", "quiver", "cluster", "associahedron", "braid", "braids", "symmetric", "alternating", "dihedral", "abelian", "nilpotent", "solvable", "finite", "simple", "sporadic", "monster", "moonshine", "matroid", "matroids", "lattice", "lattices", "poset", "posets"},
    "topology_knots": {"knot", "knots", "link", "links", "tangle", "tangles", "jones", "alexander", "homfly", "kauffman", "vassiliev", "chord", "diagram", "diagrams", "manifold", "manifolds", "surface", "surfaces", "orbifold", "cobordism", "triangulated", "simplicial", "complex", "complexes", "sphere", "spheres", "torus", "hyperbolic", "geodesic", "mapping", "moduli", "hurwitz", "dessins", "ribbon"},
    "physics_statmech": {"ising", "potts", "percolation", "feynman", "quantum", "boson", "fermion", "spin", "spins", "dimer", "dimers", "monomer", "polymer", "self-avoiding", "walk", "walks", "saw", "sap", "polygon", "polygons", "polyomino", "polyominoes", "polycube", "polycubes", "animal", "animals", "sandpile", "chip-firing", "tasep", "asep", "bethe", "yang-baxter", "integrable", "soliton", "kdv", "kp", "calogero", "susy", "string", "brane", "calabi-yau", "mirror", "gromov-witten", "donaldson-thomas", "bps", "black", "hole", "entropy", "partition", "ferromagnetic", "antiferromagnetic", "hard-core", "hard-square", "ice", "six-vertex", "eight-vertex", "virial", "mayer", "cluster", "susceptibility", "magnetization", "free", "energy", "hamiltonian", "schrodinger", "dirac", "higgs", "gauge", "chern-simons", "witten", "seiberg"},
    "geometry_polytopes": {"polytope", "polytopes", "polyhedron", "polyhedra", "polygon", "polygons", "simplex", "simplices", "cube", "cubes", "hypercube", "octahedron", "icosahedron", "dodecahedron", "ehrhart", "volume", "facet", "facets", "vertex", "vertices", "edge", "edges", "face", "faces", "tiling", "tilings", "tessellation", "packing", "kissing", "voronoi", "delaunay", "convex", "hull", "dissection", "dissections", "chords", "arrangement", "hyperplane", "hyperplanes", "zonotope", "permutohedron", "stellahedron", "sphere", "circle", "circles", "ellipse", "conic", "projective", "grassmannian", "schubert", "flag", "toric", "tropical"},
    "combinatorics_perm": {"permutation", "permutations", "pattern", "avoiding", "involution", "involutions", "derangement", "derangements", "young", "tableau", "tableaux", "ferrers", "skew", "partition", "partitions", "composition", "compositions", "dyck", "motzkin", "schroder", "catalan", "narayana", "delannoy", "parking", "ballot", "noncrossing", "non-crossing", "nonnesting", "set", "bell", "stirling", "lah", "fubini", "necklace", "necklaces", "bracelet", "bracelets", "lyndon", "word", "words", "de", "bruijn", "latin", "square", "squares", "rook", "rooks", "domino", "dominoes", "aztec", "alternating", "sign", "matrix", "matrices", "asm", "tsspp", "plane", "lozenge"},
    "analysis_ode": {"differential", "equation", "ode", "pde", "integral", "asymptotic", "hypergeometric", "bessel", "legendre", "chebyshev", "hermite", "laguerre", "jacobi", "gegenbauer", "orthogonal", "polynomial", "polynomials", "pade", "stieltjes", "hankel", "toeplitz", "moment", "moments", "cumulant", "cumulants", "probability", "random", "matrix", "gaussian", "wishart", "free", "markov", "brownian", "wiener", "airy", "painleve", "heun", "picard-fuchs", "fuchsian"},
    "cs_automata": {"automaton", "automata", "turing", "machine", "cellular", "rule", "grammar", "language", "regular", "context-free", "boolean", "function", "functions", "circuit", "circuits", "sorting", "network", "binary", "search", "heap", "stack", "queue", "prefix", "suffix", "fibonacci", "zeckendorf", "thue-morse", "kolakoski", "gray", "code", "codes", "hamming", "error-correcting", "golay", "reed-muller"},
}


def load_oeis():
    t0 = time.time()
    names = {}
    with gzip.open(NAMES_PATH, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("A"):
                parts = line.strip().split(" ", 1)
                if len(parts) == 2:
                    names[parts[0]] = parts[1]
                else:
                    names[parts[0]] = ""

    seqs = {}
    with gzip.open(STRIPPED_PATH, "rt", encoding="ascii", errors="replace") as f:
        for line in f:
            if line.startswith("A"):
                aid = line[:7]
                rest = line[9:].strip().strip(",")
                if not rest:
                    continue
                try:
                    vals = [int(x) for x in rest.split(",") if x]
                except ValueError:
                    continue
                if len(vals) >= 12:
                    seqs[aid] = vals
    print(f"Loaded {len(names)} names and {len(seqs)} sequences (>=12 terms) in {time.time()-t0:.2f}s")
    return seqs, names


def is_trivial_seq(vals, check_len=15):
    """Filter out constant, periodic, arithmetic, geometric, low-degree polynomials, and order<=2 linear recurrences."""
    v = vals[:min(len(vals), check_len)]
    if len(v) < 12:
        return True
    if len(set(v)) <= 5:
        return True
    # Check absolute values too (e.g., alternating constants)
    if len(set(abs(x) for x in v)) <= 4:
        return True
    # Check finite differences up to order 4 (polynomials of degree <= 4)
    cur = list(v)
    for _ in range(4):
        cur = [cur[i+1] - cur[i] for i in range(len(cur)-1)]
        if len(set(cur)) <= 1:
            return True
    # Check geometric progression (after skipping initial zeros)
    nz = [x for x in v if x != 0]
    if len(nz) < 8:
        return True
    # Check order-1 recurrence a(n) = c*a(n-1) + d
    if all(v[i] != 0 for i in range(2, 10)):
        # Check if (v[i+1]-v[i]) / (v[i]-v[i-1]) is constant
        diffs = [v[i+1] - v[i] for i in range(1, 10)]
        if all(d != 0 for d in diffs):
            if all(diffs[i+1]*diffs[i-1] == diffs[i]*diffs[i] for i in range(1, len(diffs)-1)):
                return True
    # Check order-2 linear recurrence a(n) = c1*a(n-1) + c2*a(n-2)
    # Determinant of 3x3 Hankel matrix = 0 for all shifts
    det3_zero = True
    for i in range(len(v) - 4):
        a, b, c = v[i], v[i+1], v[i+2]
        d, e, f = v[i+1], v[i+2], v[i+3]
        g, h, k = v[i+2], v[i+3], v[i+4]
        det = a*(e*k - f*h) - b*(d*k - f*g) + c*(d*h - e*g)
        if det != 0:
            det3_zero = False
            break
    if det3_zero:
        return True
    return False


def tokenize_name(name):
    # Remove A-numbers from tokens, return set of meaningful words and mentioned A-numbers
    a_refs = set(re.findall(r"A\d{6}", name))
    words = set(re.findall(r"[a-zA-Z][a-zA-Z0-9-]{2,}", name.lower()))
    words -= STOPWORDS
    return words, a_refs


def get_domains(words):
    doms = set()
    for d, kw in DOMAIN_KEYWORDS.items():
        if words & kw:
            doms.add(d)
    return doms


def build_index(seqs, key_len=10):
    """
    Build hash index mapping canonical prefix tuples of length key_len -> list of (aid, offset, sign_mode).
    sign_mode: 0 = exact, 1 = alternating (-1)^k, 2 = negated -a_k
    """
    t0 = time.time()
    idx = defaultdict(list)
    for aid, vals in seqs.items():
        if len(vals) < 15:
            continue
        # Index offsets 0 and 1 (and if vals[0]==0, also offset 1; if vals[0]==1, also offset 1)
        for off in (0, 1):
            if len(vals) - off < 15:
                continue
            sub = vals[off:off+key_len]
            # Exact
            idx[tuple(sub)].append((aid, off, 0))
            # Alternating sign: (-1)^k * sub[k]
            alt = tuple(sub[k] if k % 2 == 0 else -sub[k] for k in range(key_len))
            if alt != tuple(sub):
                idx[alt].append((aid, off, 1))
    print(f"Built index with {len(idx)} keys in {time.time()-t0:.2f}s")
    return idx


def verify_full_match(out_seq, target_vals, off, sign_mode):
    """Verify exact match across all overlapping terms. Returns match_len or 0 if mismatch."""
    avail = min(len(out_seq), len(target_vals) - off)
    if avail < 15:
        return 0
    for k in range(avail):
        tv = target_vals[off + k]
        if sign_mode == 1 and (k % 2 == 1):
            tv = -tv
        if out_seq[k] != tv:
            return 0
    return avail


# --- Transform implementations (exact arbitrary-precision integer arithmetic) ---

def precompute_mobius(N):
    mu = [0] * (N + 1)
    mu[1] = 1
    for i in range(1, N + 1):
        for j in range(2 * i, N + 1, i):
            mu[j] -= mu[i]
    divs = [[] for _ in range(N + 1)]
    for i in range(1, N + 1):
        for j in range(i, N + 1, i):
            divs[j].append(i)
    return mu, divs

MU, DIVS = precompute_mobius(65)


def euler_transform(a, max_n):
    """a is 1-indexed list a[1..N]. Returns b[1..max_n]."""
    n = min(len(a), max_n)
    # c[k] = sum_{d|k} d * a[d-1]
    c = [0] * (n + 1)
    for k in range(1, n + 1):
        s = 0
        for d in DIVS[k]:
            s += d * a[d - 1]
        c[k] = s
    b = [0] * (n + 1)
    b[0] = 1
    for k in range(1, n + 1):
        s = 0
        for j in range(1, k + 1):
            s += c[j] * b[k - j]
        if s % k != 0:
            return None
        b[k] = s // k
    return b[1:]


def mobius_transform(a, max_n):
    """b[n] = sum_{d|n} mu(n/d) * a[d-1] for n=1..max_n."""
    n = min(len(a), max_n)
    res = []
    for k in range(1, n + 1):
        s = 0
        for d in DIVS[k]:
            m = MU[k // d]
            if m != 0:
                s += m * a[d - 1]
        res.append(s)
    return res


def inv_mobius_transform(a, max_n):
    """b[n] = sum_{d|n} a[d-1] for n=1..max_n."""
    n = min(len(a), max_n)
    res = []
    for k in range(1, n + 1):
        s = 0
        for d in DIVS[k]:
            s += a[d - 1]
        res.append(s)
    return res


def log_deriv_ogf(a, max_n):
    """
    Given A(x) = 1 + a[0] x + a[1] x^2 + ... (or a[0]=1, A(x) = sum a[k] x^k),
    compute b[1..n] such that x A'(x) / A(x) = sum_{k>=1} b[k] x^k.
    Equivalent to A(x) = exp(sum_{k>=1} b[k] x^k / k).
    Recurrence: k * a_k = b_k + sum_{j=1}^{k-1} b_j * a_{k-j} => b_k = k*a_k - sum_{j=1}^{k-1} b_j * a_{k-j}.
    Note: b_k is ALWAYS an integer when a_0 = 1!
    """
    # Expect a[0] == 1
    n = min(len(a) - 1, max_n)
    if n < 10 or a[0] != 1:
        return None
    b = [0] * (n + 1)
    for k in range(1, n + 1):
        s = k * a[k]
        for j in range(1, k):
            s -= b[j] * a[k - j]
        b[k] = s
    return b[1:]


def ogf_reciprocal(a, max_n):
    """Given A(x) = 1 + a[1] x + ..., compute B(x) = 1/A(x)."""
    n = min(len(a), max_n)
    if n < 10 or a[0] != 1:
        return None
    b = [0] * n
    b[0] = 1
    for k in range(1, n):
        s = 0
        for j in range(1, k + 1):
            s += a[j] * b[k - j]
        b[k] = -s
    return b


def series_reversion(a, max_n):
    """
    Given A(x) = x + a[1] x^2 + a[2] x^3 + ... (so a[0] == 1),
    compute B(x) = x + b[1] x^2 + ... such that A(B(x)) = x.
    Uses iterative power series composition in O(N^3) (fast for N<=20).
    """
    n = min(len(a), max_n)
    if n < 10 or a[0] != 1:
        return None
    # Maintain powers of B: P[m][k] = [x^k] B(x)^m for 1 <= m <= k
    # Easier: compute b[k] sequentially for k = 1..n-1 (where B(x) = sum_{j>=1} b[j-1] x^j)
    # Wait: let B(x) = sum_{j=1}^n b_j x^j with b_1 = 1, A(x) = sum_{m=1}^n a_{m-1} x^m with a_0 = 1.
    # For each k from 2 to n:
    # [x^k] A(B(x)) = b_k + sum_{m=2}^k a_{m-1} * [x^k] (B_{<k}(x))^m = 0
    b = [0] * n
    b[0] = 1
    # Maintain pow_b[m] = coeffs of B(x)^m up to x^n (0-indexed: pow_b[m][j] = [x^{j+1}] B(x)^m? Let's use 1-indexed arrays!)
    # pow_b[m][k] = [x^k] B(x)^m for k = m..n
    pow_b = [[0] * (n + 1) for _ in range(n + 1)]
    pow_b[1][1] = 1
    for k in range(2, n + 1):
        # Compute pow_b[m][k] for m = 2..k using b[0..k-2] (i.e. b_1..b_{k-1})
        for m in range(2, k + 1):
            s = 0
            # [x^k] (B^{m-1} * B) = sum_{j=1}^{k-(m-1)} b_j * pow_b[m-1][k-j]
            # Wait: for m>=2, max j is k-m+1 <= k-1, so b_j is already known!
            pm1 = pow_b[m - 1]
            for j in range(1, k - m + 2):
                s += b[j - 1] * pm1[k - j]
            pow_b[m][k] = s
        # Now b_k = - sum_{m=2}^k a_{m-1} * pow_b[m][k]
        bk = 0
        for m in range(2, k + 1):
            bk -= a[m - 1] * pow_b[m][k]
        b[k - 1] = bk
        pow_b[1][k] = bk
    return b


def free_cumulants(a, max_n):
    """
    Given moments m_0 = 1, m_1 = a[1], m_2 = a[2], ...,
    compute free cumulants k_1, k_2, ... via M(z) = 1 + sum_{r>=1} k_r (z M(z))^r.
    So for n >= 1: m_n = k_n + sum_{r=1}^{n-1} k_r * [z^{n-r}] M(z)^r.
    All k_n are guaranteed integers when m_n are integers!
    """
    n = min(len(a) - 1, max_n)
    if n < 10 or a[0] != 1:
        return None
    # Precompute powers of M(z) = sum_{j=0}^n a[j] z^j up to z^n
    # pow_m[r][j] = [z^j] M(z)^r for r=1..n, j=0..n-r
    pow_m = [[0] * (n + 1) for _ in range(n + 1)]
    for j in range(n + 1):
        pow_m[1][j] = a[j]
    for r in range(2, n + 1):
        prev = pow_m[r - 1]
        cur = pow_m[r]
        limit = n - r + 1
        for j in range(limit):
            s = 0
            for i in range(j + 1):
                s += prev[i] * a[j - i]
            cur[j] = s
    kap = [0] * (n + 1)
    for k in range(1, n + 1):
        s = a[k]
        for r in range(1, k):
            s -= kap[r] * pow_m[r][k - r]
        kap[k] = s
    return kap[1:]


def dirichlet_inverse(a, max_n):
    """Given a[0] == 1 (1-indexed a_1=1, a_2, ...), compute Dirichlet inverse b_1=1, b_2, ..."""
    n = min(len(a), max_n)
    if n < 10 or a[0] != 1:
        return None
    b = [0] * (n + 1)
    b[1] = 1
    for k in range(2, n + 1):
        s = 0
        for d in DIVS[k]:
            if d < k:
                s += a[k // d - 1] * b[d]
        b[k] = -s
    return b[1:]


def binomial_transform(a, max_n, inverse=False):
    n = min(len(a), max_n)
    if n < 10:
        return None
    # Use difference triangle / Pascal recurrence in O(n^2)
    res = []
    # b_k = sum_{j=0}^k C(k, j) * ((-1)^{k-j} if inverse else 1) * a[j]
    row = [1]
    for k in range(n):
        s = 0
        if not inverse:
            for j in range(k + 1):
                s += row[j] * a[j]
        else:
            for j in range(k + 1):
                if (k - j) % 2 == 0:
                    s += row[j] * a[j]
                else:
                    s -= row[j] * a[j]
        res.append(s)
        # next Pascal row
        nxt = [1] * (k + 2)
        for j in range(1, k + 1):
            nxt[j] = row[j - 1] + row[j]
        row = nxt
    return res


def hankel_transform_exact(a, max_k):
    """
    Compute Hankel determinants H_m = det(a[i+j])_{0<=i,j<=m} for m = 0..max_k-1.
    Requires len(a) >= 2*max_k - 1.
    Uses exact Bareiss algorithm on the max_k x max_k Hankel matrix?
    Wait: Bareiss gives all leading principal minors simultaneously if no pivot is 0!
    If a pivot is 0, fall back to exact Gaussian elimination with Fraction or skip.
    Let's do exact Bareiss (super fast!) and if pivot==0, compute remaining minors individually if needed or return None.
    Actually, Bareiss only takes O(k^3) with k=15 (~1500 ops!), and if a leading minor is 0, Hankel transform has a 0 in it; we can still handle 0 pivots? No, if a leading minor is 0, Bareiss breaks, so we can just do fast mod-P first or handle 0s.
    """
    k = min((len(a) + 1) // 2, max_k)
    if k < 10:
        return None
    # Quick size guard: if values are huge (>10^30), skip to keep runtime fast
    if max(abs(x) for x in a[:2*k - 1]) > 10**25:
        return None
    M = [[a[i + j] for j in range(k)] for i in range(k)]
    dets = []
    prev_pivot = 1
    for p in range(k):
        pivot = M[p][p]
        dets.append(pivot)
        if pivot == 0:
            # Leading principal minor is 0; skip for fast scan (most non-trivial Hankel transforms are nonzero)
            return None
        for i in range(p + 1, k):
            mip = M[i][p]
            row_i = M[i]
            row_p = M[p]
            for j in range(p + 1, k):
                row_i[j] = (row_i[j] * pivot - mip * row_p[j]) // prev_pivot
        prev_pivot = pivot
    return dets


def cauchy_self_conv(a, max_n):
    n = min(len(a), max_n)
    if n < 10:
        return None
    res = []
    for k in range(n):
        s = 0
        for j in range(k + 1):
            s += a[j] * a[k - j]
        res.append(s)
    return res


def dirichlet_self_conv(a, max_n):
    n = min(len(a), max_n)
    if n < 10:
        return None
    res = []
    for k in range(1, n + 1):
        s = 0
        for d in DIVS[k]:
            s += a[d - 1] * a[k // d - 1]
        res.append(s)
    return res


def main():
    seqs, names = load_oeis()
    print("Filtering trivial sequences...")
    t0 = time.time()
    nontrivial = {}
    for aid, vals in seqs.items():
        if len(vals) >= 15 and not is_trivial_seq(vals):
            nontrivial[aid] = vals
    print(f"Non-trivial sequences (>=15 terms): {len(nontrivial)} / {len(seqs)} ({time.time()-t0:.2f}s)")

    # Build index over ALL non-trivial sequences
    KEY_LEN = 10
    idx = build_index(nontrivial, key_len=KEY_LEN)

    # Pre-tokenize names for non-trivial sequences
    name_tokens = {}
    name_refs = {}
    name_domains = {}
    for aid in nontrivial:
        nm = names.get(aid, "")
        w, refs = tokenize_name(nm)
        name_tokens[aid] = w
        name_refs[aid] = refs
        name_domains[aid] = get_domains(w)

    # Run transforms!
    # For speed, compute initial 12 terms, check index, and if hit, compute full up to 35 terms and verify!
    INIT_N = 12
    FULL_N = 35
    HANKEL_INIT = 11  # needs 21 terms
    HANKEL_FULL = 22  # needs 43 terms

    candidates = []
    seen_pairs = set()

    def check_hit(src_aid, transform_name, out_init, full_fn, src_vals, src_off=0):
        if out_init is None or len(out_init) < KEY_LEN:
            return
        # Check prefix at offset 0 and offset 1 of out_init
        for out_off in (0, 1):
            if len(out_init) - out_off < KEY_LEN:
                continue
            key = tuple(out_init[out_off:out_off + KEY_LEN])
            hits = idx.get(key)
            if not hits:
                continue
            for tgt_aid, tgt_off, sign_mode in hits:
                if tgt_aid == src_aid:
                    continue
                pair_key = (min(src_aid, tgt_aid), max(src_aid, tgt_aid), transform_name)
                if pair_key in seen_pairs:
                    continue
                # Quick name ref check
                if tgt_aid in name_refs[src_aid] or src_aid in name_refs[tgt_aid]:
                    continue
                # Quick lexical overlap check (Jaccard)
                w1, w2 = name_tokens[src_aid], name_tokens[tgt_aid]
                inter = w1 & w2
                union = w1 | w2
                jacc = len(inter) / len(union) if union else 1.0
                if jacc > 0.20:
                    continue
                # Full verification!
                out_full = full_fn(src_vals)
                if out_full is None:
                    continue
                out_slice = out_full[out_off:]
                match_len = verify_full_match(out_slice, nontrivial[tgt_aid], tgt_off, sign_mode)
                if match_len < 15:
                    continue
                # Verify that out_slice itself isn't trivial
                if is_trivial_seq(out_slice, check_len=min(15, len(out_slice))):
                    continue
                # Ensure not a trivial shift/sign/multiple of src_vals
                seen_pairs.add(pair_key)
                d1, d2 = name_domains[src_aid], name_domains[tgt_aid]
                cross_domain = bool(d1 and d2 and not (d1 & d2))
                candidates.append({
                    "src": src_aid,
                    "tgt": tgt_aid,
                    "transform": transform_name,
                    "src_off": src_off,
                    "out_off": out_off,
                    "tgt_off": tgt_off,
                    "sign_mode": sign_mode,
                    "match_len": match_len,
                    "src_len": len(nontrivial[src_aid]),
                    "tgt_len": len(nontrivial[tgt_aid]),
                    "jaccard": round(jacc, 4),
                    "shared_words": sorted(inter),
                    "src_domains": sorted(d1),
                    "tgt_domains": sorted(d2),
                    "cross_domain": cross_domain,
                    "src_name": names.get(src_aid, ""),
                    "tgt_name": names.get(tgt_aid, ""),
                    "src_head": nontrivial[src_aid][:12],
                    "tgt_head": nontrivial[tgt_aid][:12],
                })

    t0 = time.time()
    count = 0
    aids = list(nontrivial.keys())
    total = len(aids)
    for aid in aids:
        count += 1
        if count % 50000 == 0:
            print(f"Processed {count}/{total} sequences ({time.time()-t0:.1f}s), candidates so far: {len(candidates)}")
        vals = nontrivial[aid]
        # Skip sequences with gigantic terms in first 12 to keep arithmetic fast
        if max(abs(x) for x in vals[:12]) > 10**18:
            continue

        # 1. Euler transform (from offset 0, and if vals[0]==0 from offset 1)
        check_hit(aid, "euler", euler_transform(vals, INIT_N), lambda v: euler_transform(v, FULL_N), vals, 0)
        if vals[0] == 0:
            v1 = vals[1:]
            check_hit(aid, "euler_off1", euler_transform(v1, INIT_N), lambda v: euler_transform(v, FULL_N), v1, 1)

        # 2. Mobius & Inverse Mobius
        check_hit(aid, "mobius", mobius_transform(vals, INIT_N), lambda v: mobius_transform(v, FULL_N), vals, 0)
        check_hit(aid, "inv_mobius", inv_mobius_transform(vals, INIT_N), lambda v: inv_mobius_transform(v, FULL_N), vals, 0)

        # 3. Binomial & Inverse Binomial
        check_hit(aid, "binomial", binomial_transform(vals, INIT_N, False), lambda v: binomial_transform(v, FULL_N, False), vals, 0)
        check_hit(aid, "inv_binomial", binomial_transform(vals, INIT_N, True), lambda v: binomial_transform(v, FULL_N, True), vals, 0)

        # 4. Transforms requiring a[0] == 1 (or a[0] == 0, a[1] == 1)
        v_one = None
        v_off = 0
        if vals[0] == 1:
            v_one = vals
            v_off = 0
        elif vals[0] == 0 and vals[1] == 1 and len(vals) >= 16:
            v_one = vals[1:]
            v_off = 1

        if v_one is not None:
            # 4a. Logarithmic derivative / Zeta point-count transform
            check_hit(aid, "zeta_logderiv", log_deriv_ogf(v_one, INIT_N), lambda v: log_deriv_ogf(v, FULL_N), v_one, v_off)
            # 4b. OGF reciprocal 1/A(x)
            check_hit(aid, "ogf_reciprocal", ogf_reciprocal(v_one, INIT_N), lambda v: ogf_reciprocal(v, FULL_N), v_one, v_off)
            # 4c. Series reversion (Lagrange inversion)
            check_hit(aid, "series_reversion", series_reversion(v_one, INIT_N), lambda v: series_reversion(v, FULL_N), v_one, v_off)
            # 4d. Free cumulants
            check_hit(aid, "free_cumulants", free_cumulants(v_one, INIT_N), lambda v: free_cumulants(v, FULL_N), v_one, v_off)
            # 4e. Dirichlet inverse
            check_hit(aid, "dirichlet_inverse", dirichlet_inverse(v_one, INIT_N), lambda v: dirichlet_inverse(v, FULL_N), v_one, v_off)

        # 5. Cauchy & Dirichlet self-convolution
        check_hit(aid, "cauchy_square", cauchy_self_conv(vals, INIT_N), lambda v: cauchy_self_conv(v, FULL_N), vals, 0)
        check_hit(aid, "dirichlet_square", dirichlet_self_conv(vals, INIT_N), lambda v: dirichlet_self_conv(v, FULL_N), vals, 0)

        # 6. Hankel transform (requires >= 29 terms for 15-term Hankel match)
        if len(vals) >= 29:
            h_init = hankel_transform_exact(vals, HANKEL_INIT)
            if h_init is not None:
                check_hit(aid, "hankel", h_init, lambda v: hankel_transform_exact(v, HANKEL_FULL), vals, 0)
            h1_init = hankel_transform_exact(vals[1:], HANKEL_INIT)
            if h1_init is not None:
                check_hit(aid, "hankel_shift1", h1_init, lambda v: hankel_transform_exact(v, HANKEL_FULL), vals[1:], 1)

    print(f"Done scanning {total} sequences in {time.time()-t0:.1f}s! Found {len(candidates)} candidate matches.")

    # Rank candidates: prioritize cross-domain, zero shared words, longer match_len, rarer transforms
    transform_bonus = {
        "hankel": 5, "hankel_shift1": 5,
        "free_cumulants": 4, "series_reversion": 4,
        "zeta_logderiv": 3, "euler": 3, "euler_off1": 3,
        "dirichlet_inverse": 3, "dirichlet_square": 3,
        "mobius": 2, "inv_mobius": 2,
        "ogf_reciprocal": 2, "cauchy_square": 2,
        "binomial": 1, "inv_binomial": 1,
    }
    for c in candidates:
        score = (
            (10 if c["cross_domain"] else 0)
            + (5 if len(c["shared_words"]) == 0 else 0)
            + min(c["match_len"], 35) * 0.5
            + transform_bonus.get(c["transform"], 1) * 2
            - c["jaccard"] * 20
        )
        c["score"] = round(score, 2)

    candidates.sort(key=lambda x: (-x["score"], -x["match_len"]))

    out_path = BASE_DIR / "candidates_raw.json"
    with open(out_path, "w") as f:
        json.dump(candidates, f, indent=2)
    print(f"Saved {len(candidates)} candidates to {out_path}")

    # Print summary by transform and top 40 cross-domain hits
    by_tf = defaultdict(int)
    by_tf_cd = defaultdict(int)
    for c in candidates:
        by_tf[c["transform"]] += 1
        if c["cross_domain"]:
            by_tf_cd[c["transform"]] += 1
    print("\nCandidates by transform (total / cross-domain):")
    for tf, cnt in sorted(by_tf.items(), key=lambda x: -x[1]):
        print(f"  {tf:20s}: {cnt:5d} / {by_tf_cd[tf]:4d}")

    print("\nTop 35 candidates:")
    for i, c in enumerate(candidates[:35], 1):
        print(f"{i:2d}. [{c['score']:5.1f}] {c['transform']:17s} len={c['match_len']:2d} cd={str(c['cross_domain']):5s} {c['src']} -> {c['tgt']} (sign={c['sign_mode']})")
        print(f"    SRC ({c['src_domains']}): {c['src_name'][:110]}")
        print(f"    TGT ({c['tgt_domains']}): {c['tgt_name'][:110]}")


if __name__ == "__main__":
    main()
