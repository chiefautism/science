import json

BASE_DIR = "/Users/adaboost/.gemini/antigravity/scratch/corpus-breakthrough-swarm"
PYTHON = f"{BASE_DIR}/.venv/bin/python"

DEEP_SCHEMA = {
    "type": "object",
    "properties": {
        "track_name": {"type": "string"},
        "breakthrough_title": {"type": "string"},
        "is_genuinely_novel": {"type": "boolean"},
        "novelty_evidence": {"type": "string"},
        "headline_statistics_or_proof": {"type": "string"},
        "mechanistic_explanation": {"type": "string"},
        "confounds_ruled_out": {
            "type": "array",
            "items": {"type": "string"},
        },
        "remaining_vulnerabilities": {
            "type": "array",
            "items": {"type": "string"},
        },
        "overall_breakthrough_rating_1_to_10": {"type": "integer"},
        "artifacts_created": {
            "type": "array",
            "items": {"type": "string"},
        },
    },
    "required": [
        "track_name",
        "breakthrough_title",
        "is_genuinely_novel",
        "novelty_evidence",
        "headline_statistics_or_proof",
        "mechanistic_explanation",
        "confounds_ruled_out",
        "remaining_vulnerabilities",
        "overall_breakthrough_rating_1_to_10",
        "artifacts_created",
    ],
}

DEEP_MISSIONS = [
    {
        "name": "uniprot_deep",
        "role": "Deep Miner 1: UniProt Universal Laws",
        "cwd": f"{BASE_DIR}/corpora/uniprot_sprot",
        "prompt": (
            f"You are Deep Miner 1 working in `{BASE_DIR}/corpora/uniprot_sprot` with Python `{PYTHON}`.\n"
            "Phase 1 discovered TWO extraordinary universal phenomena across all 576,073 curated proteins (96,079 deduplicated families) in UniProtKB/Swiss-Prot:\n"
            "  (A) Universal C-Terminal Threonine (-1) Avoidance across ALL FOUR domains of life (A: O/E=0.582 Z=-5.75; B: 0.455 Z=-20.31; E: 0.698 Z=-18.63; V: 0.434 Z=-8.86), while chemically near-identical Serine is O/E=1.00-1.22, vanishing completely at position -2, and holding across low/high GC and 20/20 penultimate AAs!\n"
            "  (B) Universal Dipeptide Arrow-of-Time Curl: Helmholtz-Hodge decomposition of the 20x20 skew-symmetric dipeptide flow matrix shows 97.5%-99.2% rotational curl across all 4 domains of life, with 25 identical oriented 3-cycles (e.g. E->N->P->E, I->P->W->I, E->N->G->E) conserved across Archaea, Bacteria, Eukaryota, and Viruses.\n\n"
            "YOUR MISSION:\n"
            "1. LITERATURE NOVELTY CHECK (`search_web`): Thoroughly search PubMed/Google Scholar/bioRxiv/Nature/Science/Cell for BOTH (A) C-terminal -1 Threonine avoidance across Archaea/Bacteria/Eukaryota/Viruses (check release factor RF1/RF2/eRF1 termination studies, C-degron studies like Koren 2018 / Lin 2018 / Yen / Elledge, Berezovsky, etc.) and (B) Helmholtz-Hodge curl / non-transitive 3-cycles in protein dipeptide asymmetry across domains of life. Be brutally honest about what IS known vs what has NEVER been reported!\n"
            "2. DEEP MECHANISTIC DISSECTION of (A) on `uniprot_sprot.fasta.gz`:\n"
            "   - Compare ALL 20 amino acids at -1 vs -2 vs -3 vs interior across A, B, E, V. Is T the #1 most universally avoided C-terminal residue across all 4 domains? Compare beta-branched (T, V, I) vs hydroxyl (S, T, Y) vs Proline (P).\n"
            "   - Stratify by eukaryotic clades (Animals/Metazoa, Plants/Viridiplantae, Fungi, Protists), bacterial phyla (Gram+ Firmicutes, Gram- Proteobacteria, Actinobacteria), archaeal phyla, and virus types (dsDNA, ssRNA, phages).\n"
            "   - Test if T avoidance is equally strong in cytosolic vs membrane/secreted proteins (using Swiss-Prot headers/keywords or hydrophobicity/signal-peptide proxies), short vs long proteins, and exclude proteins ending in known targeting motifs (KDEL, SKL, CAAX, PDZ-binding -S/T-X-V, etc.).\n"
            "   - Check codon-level / stop-codon context hypotheses (e.g. Thr codons ACN vs Ser codons TCN/AGY: could ACN-UAA/UAG/UGA create a frameshift or translation-termination penalty, or is it purely chemical/steric at the ribosome PTC or C-degron?).\n"
            "3. DEEP STATISTICAL AUDIT of (B) (Helmholtz-Hodge curl):\n"
            "   - Test the 97.5%-99.2% curl fraction against the exact random skew-symmetric null (where E[curl] = 171/190 = 90.0%) via 10,000 Monte Carlo permutations! Compute exact Z-score and p-value of excess curl over 90%, AND test whether the 25 shared 3-cycles survive removing Proline, Glycine, and known secondary-structure helix caps.\n"
            "Save a clean reproducible script `phase2_uniprot_deep.py` and results JSON `phase2_uniprot_results.json`, then finish with your strongest genuinely novel finding."
        ),
    },
    {
        "name": "mpcorb_deep",
        "role": "Deep Miner 2: MPCORB New Asteroid Families",
        "cwd": f"{BASE_DIR}/corpora/mpcorb",
        "prompt": (
            f"You are Deep Miner 2 working in `{BASE_DIR}/corpora/mpcorb` with Python `{PYTHON}`.\n"
            "Phase 1 downloaded the entire IAU MPCORB catalog (~1.4M+ minor planets) into `mpcorb_parsed.npz` and found 30+ ultra-tight 5D orbital clusters (`scan4_strict_5d_clusters.json`, with `a, e, i, Node, Peri` ALL aligned with `R_node > 0.995`, `R_varpi > 0.998`, enrichment 50x-2400x!).\n\n"
            "YOUR MISSION:\n"
            "1. IDENTIFY 100% BRAND-NEW, NEVER-BEFORE-PUBLISHED YOUNG ASTEROID CLUSTERS / FAMILIES:\n"
            "   - Read `scan4_strict_5d_clusters.json` and also run a dedicated refined 5D clustering scan on `mpcorb_parsed.npz` restricted strictly to **high-quality multi-opposition orbits** (e.g., numbered asteroids or multi-opposition arcs >= 2 oppositions, excluding single-opposition or poorly determined orbits!) across the Main Belt, Hungaria, Hilda, Cybele, and Trojan regions.\n"
            "   - For every candidate cluster with n >= 5 multi-opposition members and extreme 5D enrichment, check via `search_web` (ADS, arXiv, Icarus, A&A, MNRAS, Pravec et al. 2018/2019/2023, Nesvorny 2015, Vokrouhlicky, Novakovic, Fatka) whether the brightest member or ANY member has EVER been published as a young asteroid cluster/family!\n"
            "   - Filter out ALL known clusters (like Adelaide, Datura, Hobson, Rampo, Schulhof, Wasserburg, Emilkowalski, Martes, Iochroma, Bascom, etc.) and keep ONLY clusters with ZERO literature mentions!\n"
            "2. FULL CELESTIAL-MECHANICS VERIFICATION of your top 3-5 brand-new undiscovered asteroid clusters:\n"
            "   - Verify every member's orbital arc length, number of oppositions, observation span (years), and discovery years directly from `MPCORB.DAT.gz` (to prove they are real, independent multi-opposition asteroids, NOT duplicate designations or single-night artifacts!).\n"
            "   - Compute exact **local 5D false-alarm probability** (Poisson + Monte Carlo permutation of angles `Node` and `varpi` among local 3D neighbors in `(a, e, i)`).\n"
            "   - Compute **secular precession rates** `g` (apsidal) and `s` (nodal) using analytic Lagrange-Laplace / Brouwer-van Woerkom secular theory (Jupiter + Saturn perturbations) and estimate the **dynamical age (Myr)** of the breakup from the angular spread `Delta_Node` and `Delta_varpi` vs `Delta_s` and `Delta_g`!\n"
            "   - Compute **ejection velocities `Delta_v` (m/s)** via Gauss's planetary equations and estimated diameters (assuming albedo p_V = 0.05-0.20) from `H`.\n"
            "Save `phase2_mpcorb_new_families.py` and `phase2_mpcorb_results.json`, and finish with a rigorous report on the brand-new Solar System asteroid families."
        ),
    },
    {
        "name": "oeis_deep",
        "role": "Deep Miner 3: OEIS Exact Theorems",
        "cwd": f"{BASE_DIR}/corpora/oeis",
        "prompt": (
            f"You are Deep Miner 3 working in `{BASE_DIR}/corpora/oeis` with Python `{PYTHON}`.\n"
            "Phase 1 scanned 403,045 OEIS sequences and symbolically proved 5 undocumented free-cumulant / series-reversion identities with ZERO OEIS cross-references:\n"
            "  1. A000260 <-> A022558 (free cumulants, 21/21 terms, SymPy proved)\n"
            "  2. A324167 <-> A113207 (free cumulants, 20/20 terms; Leroux 5-Gonal operad open problem!)\n"
            "  3. A220910 <-> A393920 (free cumulants, 21/21 terms; exact cubic equation for A393920 which has NO formula on OEIS)\n"
            "  4. A275448 <-> A159770 (signed series reversion, 26/26 terms, SymPy proved)\n"
            "  5. A151483 <-> A007054 (free cumulants, 26/26 terms, SymPy proved)\n\n"
            "YOUR MISSION:\n"
            "1. INSPECT FULL OEIS DEFINITIONS & CHECK LITERATURE NOVELTY (`search_web`):\n"
            "   - Read `oeis_json_cache.json`, `prove_gems.py`, and `top_undocumented.json`.\n"
            "   - For EACH of the 5 proved pairs (and any other top gems in `top_undocumented.json`), inspect the exact combinatorial/physical/algebraic definitions of BOTH sequences.\n"
            "   - Search arXiv, Google Scholar, OEIS, and MathOverflow via `search_web` for each pair (both by A-numbers AND by their mathematical object names!) to confirm with 100% certainty which connections have NEVER been noticed by any mathematician!\n"
            "2. ELEVATE THE DEEPEST 2-3 THEOREMS TO PUBLICATION-GRADE MATHEMATICS:\n"
            "   - Especially examine **A000260 <-> A022558** (planar triangulations vs whatever A022558 is!), **A324167 <-> A113207** (Leroux's 5-Gonal operad!), and **A220910 <-> A393920**.\n"
            "   - Write a completely rigorous, self-contained **algebraic + free-probability / combinatorial proof** explaining *WHY* the free cumulants (non-crossing partition decomposition via Voiculescu's R-transform `M(x) = K(x M(x))`) connect these two seemingly unrelated mathematical objects!\n"
            "   - Check if the theorem generalizes to an entire **infinite k-parameter family** (e.g., k-gonal operads, m-ary trees, or k-connected planar maps!) — if you can generalize a single OEIS match into a **universal theorem for all k >= 2**, that is a TRUE mathematical breakthrough!\n"
            "   - Verify all algebraic identities and generalizations symbolically in SymPy and numerically to 50+ terms in `phase2_oeis_proofs.py`.\n"
            "Save `phase2_oeis_proofs.py` and `phase2_oeis_results.json`, then finish with your strongest mathematical breakthrough."
        ),
    },
    {
        "name": "gwas_deep",
        "role": "Deep Miner 4: GWAS Antagonistic Pleiotropy",
        "cwd": f"{BASE_DIR}/corpora/gwas",
        "prompt": (
            f"You are Deep Miner 4 working in `{BASE_DIR}/corpora/gwas` with Python `{PYTHON}`.\n"
            "Phase 1 mined 1,213,683 associations from the full NHGRI-EBI GWAS Catalog and flagged:\n"
            "  (A) 9/9 (100%) Non-MHC, Non-Pigmentation Antagonistic Pleiotropy between Autoimmune Thyroid Disease and Cutaneous Malignancies (PTPN22, CTLA4-ICOS, LPP, BACH2, RNASET2, IL2RA, CCDC88B, TICAM1, SCAF1/IRF3).\n"
            "  (B) Paradoxical directional inversion at MTMR11 (rs11205303) between Aortic Stenosis (+) and Carpal Tunnel / Spinal Stenosis / Mammographic Density (-).\n\n"
            "YOUR MISSION:\n"
            "1. BRUTAL NOVELTY CHECK (`search_web`): Check whether the autoimmune-thyroid <-> skin-cancer antagonistic pleiotropy (and specifically this 9-locus immune checkpoint axis) is already published (e.g., Khan et al. Nature Medicine 2021, Groha et al. 2022, UK Biobank pleiotropy papers, or BCC/thyroiditis GWAS papers). Also check MTMR11 rs11205303 and aortic stenosis vs carpal tunnel/spinal stenosis!\n"
            "2. FULL-CATALOG STRAND-VERIFIED AUDIT & EXPANSION:\n"
            "   - Verify every single SNP's risk allele, effect direction (OR/beta), study accession, and ancestry directly in `gwas-catalog-download-associations-alt-full.tsv` (ruling out strand flips, palindromic A/T C/G ambiguity, or overlapping UK Biobank sample artifacts).\n"
            "   - Test whether this immune-surveillance antagonistic axis extends across ALL cancers vs ALL autoimmune diseases in the 1.21M-row catalog — compute the exact 2D matrix of Autoimmune Disease x Cancer antagonistic vs concordant loci! Is skin cancer uniquely ~100% antagonistic with autoimmune thyroiditis compared to breast/prostate/lung/colorectal cancer, or is there an even stronger, 100% undocumented disease-pair inversion in the catalog?\n"
            "   - Check `MTMR11 rs11205303` across ALL 19,072 mapped traits in the catalog to map its full mechanistic footprint (height, extracellular matrix, valve calcification, connective tissue).\n"
            "Save `phase2_gwas_deep.py` and `phase2_gwas_results.json`, then finish with your most genuinely novel, artifact-free genetic discovery."
        ),
    },
]

phase("Phase 2: Deep Mining, Mechanistic Dissection & Proof Swarm")
log("Launching 4 parallel Deep Miner agents on UniProt, MPCORB, OEIS, and GWAS Catalog...")

async def run_deep_miners(scope):
    results = await parallel(
        DEEP_MISSIONS,
        lambda m: agent(
            prompt=m["prompt"],
            schema=DEEP_SCHEMA,
            role=m["role"],
            model="inherit",
        ),
    )
    log("Phase 2 tokens used:", tokens_used(scope)["total_tokens"])
    return results

results = await with_budget(run_deep_miners, max_agents=4, max_seconds=900)

out_path = f"{BASE_DIR}/phase2_results.json"
with open(out_path, "w") as f:
    json.dump(results, f, indent=2)

for r in results:
    log(
        f"[{r['track_name']}] novel={r['is_genuinely_novel']} "
        f"rating={r['overall_breakthrough_rating_1_to_10']}/10 | {r['breakthrough_title']}"
    )

print(f"Saved Phase 2 results to {out_path}")
