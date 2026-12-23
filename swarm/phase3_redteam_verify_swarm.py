import json

BASE_DIR = "/Users/adaboost/.gemini/antigravity/scratch/corpus-breakthrough-swarm"
PYTHON = f"{BASE_DIR}/.venv/bin/python"

PHASE3_SCHEMA = {
    "type": "object",
    "properties": {
        "agent_role": {"type": "string"},
        "verdict": {"type": "string"},
        "confirmed_breakthroughs": {
            "type": "array",
            "items": {
                "type": "object",
                "properties": {
                    "name": {"type": "string"},
                    "status": {"type": "string"},
                    "key_quantitative_proof": {"type": "string"},
                    "caveats": {"type": "string"},
                },
                "required": ["name", "status", "key_quantitative_proof", "caveats"],
            },
        },
        "killed_or_downgraded_claims": {
            "type": "array",
            "items": {"type": "string"},
        },
        "artifacts_created": {
            "type": "array",
            "items": {"type": "string"},
        },
    },
    "required": [
        "agent_role",
        "verdict",
        "confirmed_breakthroughs",
        "killed_or_downgraded_claims",
        "artifacts_created",
    ],
}

MISSIONS = [
    {
        "role": "Verifier 1: REBOUND N-Body Backward Integration",
        "prompt": (
            f"You are Verifier 1 (Celestial Mechanics N-Body Specialist) working in `{BASE_DIR}/corpora/mpcorb` with Python `{PYTHON}` (which has `rebound 4.6.0`, `numpy`, `scipy`, `matplotlib`).\n"
            "Phase 2 discovered 5 candidate brand-new ultra-young (<0.5 Myr) asteroid families in `phase2_mpcorb_results.json`:\n"
            "  1. (373218) 2012 FK40 (N=12)\n"
            "  2. (838882) 2014 OZ100 (N=9)\n"
            "  3. (82256) 2001 KM8 (N=6)\n"
            "  4. (305697) 2009 BR149 / (336152) 2008 QQ45 (N=7)\n"
            "  5. (35055) 1984 RB (N=5)\n\n"
            "YOUR MISSION (GOLD-STANDARD N-BODY BACKWARD CONVERGENCE TEST):\n"
            "1. Read `phase2_mpcorb_results.json` and `MPCORB.DAT.gz` to extract the exact osculating orbital elements `(a, e, inc, Omega, omega, M)` at epoch `K2669` (`JD 2461200.5` = 2026-06-09 00:00 TDB) for all 39 members of the 5 families PLUS the benchmark known young family `(1270) Datura` (top 8 members from `scan4_strict_5d_clusters.json` / `MPCORB.DAT.gz`).\n"
            "2. Build a high-accuracy Solar System N-body simulation in REBOUND (`sim.integrator = 'whfast'`, `sim.dt = -0.02 * 2*pi` yr = ~7.3 days, or `-0.015 * 2*pi` yr for Hungaria/inner belt) with Sun + Venus + Earth-Moon + Mars + Jupiter + Saturn + Uranus + Neptune initialized at `2026-06-09 00:00` (using REBOUND's built-in Horizons fetcher `sim.add('Jupiter', date='2026-06-09 00:00')` or querying JPL Horizons API once and caching planetary state vectors in JSON so all runs are fast and identical!). Add all asteroids as test particles (`sim.N_active = 8` or `9` so planets perturb asteroids but asteroids don't perturb planets).\n"
            "3. Integrate BACKWARDS from t = 0 to t = -1.0 Myr (sampling every 1,000 years = 1,000 snapshots; WHFast with ~50 test particles takes only ~15-30 seconds for 1 Myr in C!).\n"
            "4. First check the **`(1270) Datura` benchmark**: verify that our N-body integration reproduces Datura's famous nodal + apsidal convergence around t ≈ -450 to -530 kyr!\n"
            "5. For EACH of the 5 candidate families, compute at every 1 kyr snapshot:\n"
            "   - Circular dispersion of `Delta_Omega(t)` (relative to primary) and `Delta_varpi(t)` (relative to primary), both across ALL members and with robust outlier trimming (detecting if 1-2 members are interlopers!).\n"
            "   - Combined angular convergence metric `D_ang(t) = sqrt(median(|Delta_Omega|)^2 + median(|Delta_varpi|)^2)` and tightest-core convergence epoch `t_conv` (kyr ago).\n"
            "   - Compare `D_ang(t_conv)` vs `D_ang(0)` (today!) and vs the distribution of `D_ang(t)` over [-1000, 0] kyr to prove TRUE backward orbital convergence (tighter in the past than today!).\n"
            "6. Generate a clean, publication-grade multi-panel figure `nbody_convergence_proof.png` showing `Delta_Omega(t)` and `Delta_varpi(t)` converging in the past for the benchmark Datura and the confirmed brand-new families!\n"
            "Save `phase3_nbody_verify.py` and `phase3_nbody_results.json`, and report exact convergence epochs, interloper counts, and pass/fail status for each family."
        ),
    },
    {
        "role": "Red-Teamer 2: Adversarial Asteroid Novelty Auditor",
        "prompt": (
            f"You are Red-Teamer 2 (Adversarial Planetary Science Referee) working in `{BASE_DIR}/corpora/mpcorb`.\n"
            "Your ONLY job is to TRY TO KILL the novelty claims of the 5 candidate brand-new asteroid families in `phase2_mpcorb_results.json`:\n"
            "  1. (373218) 2012 FK40 (N=12)\n"
            "  2. (838882) 2014 OZ100 (N=9)\n"
            "  3. (82256) 2001 KM8 (N=6)\n"
            "  4. (305697) 2009 BR149 / (336152) 2008 QQ45 (N=7)\n"
            "  5. (35055) 1984 RB (N=5)\n\n"
            "ADVERSARIAL AUDIT PROTOCOL:\n"
            "1. Read `phase2_mpcorb_results.json` to get EVERY SINGLE member designation (all 39 asteroids!) and orbital elements `(a, e, i)`.\n"
            "2. For EACH family, run exhaustive `search_web` queries on:\n"
            "   - Every numbered member AND top provisional members (e.g. `\"373218\" asteroid`, `\"2012 FK40\"`, `\"838882\"`, `\"2014 OZ100\"`, `\"82256\" \"2001 KM8\"`, `\"305697\"`, `\"336152\"`, `\"35055\" \"1984 RB\"`, plus secondary numbered members like `327257`, `411234`, `431301`, `689188`, `827242`, etc.).\n"
            "   - Known young asteroid cluster catalogs: Pravec et al. (2018, 2019, 2023), Fatka et al. (2020), Vokrouhlicky et al. (2021, 2024), Nesvorny et al. (2015, 2024), Novakovic et al. (2022), Rosaev & Plavalova, and AstDyS / Asteroid Families Portal (AFP)!\n"
            "   - Check whether the `(a, e, i)` coordinates of ANY of the 5 clusters match a KNOWN young cluster or pair under a DIFFERENT primary asteroid name (for instance, is `(373218) 2012 FK40` actually inside a known young cluster like Datura/Adelaide/Hobson/Rampo/etc. or a known Pravec pair? Check `scan4_strict_5d_clusters.json` and web catalogs!).\n"
            "3. Also check whether any of the 5 clusters sit on top of a major secular resonance or mean-motion resonance that could artificially align `Omega` or `varpi`.\n"
            "4. Save `phase3_asteroid_novelty_audit.json` and return a brutally honest verdict (`CONFIRMED_BRAND_NEW`, `PARTIALLY_KNOWN_PAIR_EXPANDED`, or `PREVIOUSLY_KNOWN_KILL`) for each of the 5 families."
        ),
    },
    {
        "role": "Red-Teamer 3: Adversarial Mathematician (OEIS Proofs)",
        "prompt": (
            f"You are Red-Teamer 3 (Adversarial Pure Mathematician & Referee for Annals of Mathematics / JCTA) working in `{BASE_DIR}/corpora/oeis` with Python `{PYTHON}`.\n"
            "Your job is to RUTHLESSLY AUDIT and STRENGTHEN (or KILL any flawed claims in) Deep Miner 3's 3 OEIS theorems in `phase2_oeis_results.json` and `phase2_oeis_proofs.py`:\n"
            "  1. Theorem 1: Universal k-Gonal Operad Free-Cumulant Theorem (solving Leroux's 2005 open problem on A113207 via connected non-crossing antichain covers).\n"
            "  2. Theorem 2: Universal Fuss-Catalan Degree-Collapse Theorem (A000260 <-> A022558 via free cumulants, claiming free infinite divisibility of A000260).\n"
            "  3. Theorem 3: Exact cubic generating function & asymptotics for 2026 sequence A393920 (via free cumulants of A220910).\n\n"
            "BRUTAL ADVERSARIAL CHECKS:\n"
            "1. **CRITICAL FREE INFINITE DIVISIBILITY AUDIT (Theorem 2)**:\n"
            "   - Deep Miner 3 claimed `A000260` is freely infinitely divisible because its free cumulants `A022558` are positive. THAT IS ONLY NECESSARY, NOT SUFFICIENT! By Voiculescu-Bercovici-Nica-Speicher, a compactly supported probability measure is freely infinitely divisible iff the shifted free cumulant sequence `(k_{n+2})_{n >= 0}` is a Hamburger moment sequence, i.e., ALL Hankel determinants `det([k_{i+j+2}]_{0 <= i,j <= m}) >= 0`! (Careful with indexing: check exact indexing `M(x) = 1 + sum_{n>=1} m_n x^n`, `K(y) = 1 + sum_{n>=1} k_n y^n`, so `k_1, k_2, k_3, ...` -> check `det([k_{i+j+2}])` in exact SymPy rational arithmetic up to m = 15!). If any Hankel determinant is negative, KILL the free infinite divisibility claim immediately; if ALL are strictly positive (and even better, if you can identify the exact positive Lévy measure `d mu(t)` via Stieltjes inversion of the Cauchy/R-transform!), PROVE IT!\n"
            "2. **FIRST-PRINCIPLES PROOF OF THEOREM 1 (Leroux's 2005 Open Problem on A113207)**:\n"
            "   - Independently verify connected non-crossing antichain covers on {1,...,n} by brute force up to n = 6 (and n = 7 if fast enough!).\n"
            "   - Attempt a completely self-contained combinatorial/generating-function derivation of `P_5(y) = y(1+P_5)^3 / (1 - 2 P_5)` from connected non-crossing antichain covers (or verify Andrew Howroyd's A359984 generating function rigorously from the definition of antichain covers of a set with no crossings!).\n"
            "   - Double-check via `search_web` whether ANY paper (2005-2026) has ever given a combinatorial interpretation of A113207 or linked Leroux's 5-Gonal operad to non-crossing antichain covers!\n"
            "3. **RECURRENCE & NOVELTY AUDIT OF THEOREM 3 (A220910 <-> A393920)**:\n"
            "   - Search `search_web` for `A393920`, `2607.00651`, `2601.22649`, `Mazorchuk`, `Krause Stoye` to verify what is known about A393920.\n"
            "   - Check if the cubic equation `y^2 F^3 + (11y^2+2y)F^2 + (35y^2-16y+1)F + (25y^2-2y) = 0` matches ALL available OEIS terms of A393920 and check whether `A220910` and `A393920` have ANY known connection.\n"
            "Save `phase3_oeis_audit.py` and `phase3_oeis_audit.json`, and return an uncompromising mathematical referee report."
        ),
    },
]

phase("Phase 3: Gold-Standard N-Body Verification & Adversarial Red-Team Swarm")
log("Launching 3 parallel Phase 3 agents: REBOUND N-Body Verifier, Asteroid Novelty Red-Teamer, and OEIS Adversarial Mathematician...")

async def run_phase3(scope):
    results = await parallel(
        MISSIONS,
        lambda m: agent(
            prompt=m["prompt"],
            schema=PHASE3_SCHEMA,
            role=m["role"],
            model="inherit",
        ),
    )
    log("Phase 3 tokens used:", tokens_used(scope)["total_tokens"])
    return results

results = await with_budget(run_phase3, max_agents=3, max_seconds=900)

out_path = f"{BASE_DIR}/phase3_results.json"
with open(out_path, "w") as f:
    json.dump(results, f, indent=2)

for r in results:
    log(f"[{r['agent_role']}] verdict={r['verdict']} confirmed={len(r['confirmed_breakthroughs'])} killed={len(r['killed_or_downgraded_claims'])}")

print(f"Saved Phase 3 results to {out_path}")
