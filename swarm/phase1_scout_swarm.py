import json

BASE_DIR = "/Users/adaboost/.gemini/antigravity/scratch/corpus-breakthrough-swarm"
PYTHON = f"{BASE_DIR}/.venv/bin/python"

SCOUT_SCHEMA = {
    "type": "object",
    "properties": {
        "corpus_name": {"type": "string"},
        "download_succeeded": {"type": "boolean"},
        "data_path": {"type": "string"},
        "record_count": {"type": "integer"},
        "top_candidates": {
            "type": "array",
            "items": {
                "type": "object",
                "properties": {
                    "title": {"type": "string"},
                    "summary": {"type": "string"},
                    "quantitative_evidence": {"type": "string"},
                    "novelty_check_result": {"type": "string"},
                    "breakthrough_score_1_to_10": {"type": "integer"},
                    "biggest_risk_or_confound": {"type": "string"},
                },
                "required": [
                    "title",
                    "summary",
                    "quantitative_evidence",
                    "novelty_check_result",
                    "breakthrough_score_1_to_10",
                    "biggest_risk_or_confound",
                ],
            },
        },
        "recommended_next_deep_dive": {"type": "string"},
    },
    "required": [
        "corpus_name",
        "download_succeeded",
        "data_path",
        "record_count",
        "top_candidates",
        "recommended_next_deep_dive",
    ],
}

TARGETS = [
    {
        "name": "oeis",
        "role": "Scout 1: OEIS Mathematics",
        "mission": (
            "Download the full OEIS corpus (`https://oeis.org/stripped.gz` and `https://oeis.org/names.gz`) "
            f"into `{BASE_DIR}/corpora/oeis/`. Verify record count (~380,000+ sequences). "
            "Write a fast Python script using " + PYTHON + " to hunt for DEEP, NON-TRIVIAL, UNDOCUMENTED exact "
            "mathematical relationships connecting *completely unrelated* branches of mathematics or physics. "
            "Ideas: (1) Exact Euler transforms, Mobius transforms, Dirichlet convolutions, binomial transforms, or "
            "Cauchy convolutions `c(n) = sum_{k=0}^n a(k)b(n-k)` where `a`, `b`, `c` come from unrelated domains; "
            "(2) Exact Hankel determinant identities `det(a(i+j))` matching another unrelated OEIS sequence; "
            "(3) Exact unexpected modular congruences or growth-rate / ratio-limit coincidences across unrelated fields. "
            "Filter out trivial shifts, sign flips, constant multiples, and sequences whose names already mention each other. "
            "For your top 2-3 most jaw-dropping exact matches (matching >= 15-20+ terms with zero exceptions), "
            "fetch their actual OEIS JSON pages (`https://oeis.org/search?q=id:Axxxxxx&fmt=json`) to check if they "
            "cross-reference each other, and use `search_web` to verify whether ANY human has ever noted the connection!"
        ),
    },
    {
        "name": "mpcorb",
        "role": "Scout 2: MPCORB Asteroids",
        "mission": (
            "Download the full IAU Minor Planet Center Orbital Catalog (`https://minorplanetcenter.net/iau/MPCORB/MPCORB.DAT.gz`) "
            f"into `{BASE_DIR}/corpora/mpcorb/`. Verify record count (~1.4M+ minor planets). "
            "Write a fast Python script using " + PYTHON + " to parse the orbital elements `(a, e, i, Node, Peri, M, H, n)` "
            "and scan for UNDOCUMENTED dynamical structures or physical anomalies across the 1.4M+ bodies. "
            "Ideas: (1) Unrecognized tight orbital clusters / asteroid families or mini-families in `(a, e, sin(i))` or "
            "high-inclination / Hungaria / Hilda / Trojan / TNO regions; (2) Sharp, previously unnoted high-order "
            "mean-motion resonances (e.g., with Jupiter, Mars, Saturn, or three-body resonances) showing dramatic voids or "
            "spikes in semi-major axis `a` or period ratio; (3) Unexpected anomalies in absolute magnitude `H` distributions "
            "or orbital-angle alignments (Node/Peri/varpi) that persist even among bright, observationally complete subsets (e.g., H < 15 or numbered asteroids). "
            "Use `search_web` to check if your top 2-3 sharpest anomalies are already known in planetary science literature."
        ),
    },
    {
        "name": "gwas",
        "role": "Scout 3: GWAS Catalog Genetics",
        "mission": (
            "Download the full NHGRI-EBI GWAS Catalog associations file "
            "(`https://www.ebi.ac.uk/gwas/api/search/downloads/alternative` or `https://www.ebi.ac.uk/gwas/api/search/downloads/full`) "
            f"into `{BASE_DIR}/corpora/gwas/`. Verify record count (~500,000+ SNP-trait associations). "
            "Write a fast Python script using " + PYTHON + " to mine for UNDOCUMENTED, statistically extreme (p < 1e-12) "
            "cross-system pleiotropic structures across completely different organ systems or disease domains "
            "(excluding trivial MHC/HLA chr6:25-35Mb and excluding obviously related traits like height/BMI or LDL/CAD). "
            "Ideas: (1) Unexpected directional/antagonistic pleiotropy (same risk allele strongly increases Disease A while "
            "protecting against unrelated Disease B across multiple independent loci); (2) Specific non-MHC genes/SNPs "
            "acting as hidden hubs linking two seemingly unrelated trait clusters; (3) Extreme sex-chromosomal, "
            "intergenic, or genomic-coordinate clustering anomalies. "
            "Use `search_web` to check whether the specific trait-pair genetic link or locus-pair discovery has ever been reported!"
        ),
    },
    {
        "name": "uniprot_sprot",
        "role": "Scout 4: UniProt Swiss-Prot Proteome",
        "mission": (
            "Download the full curated UniProt Swiss-Prot protein database "
            "(`https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/uniprot_sprot.fasta.gz`) "
            f"into `{BASE_DIR}/corpora/uniprot_sprot/`. Verify record count (~570,000+ curated proteins across all life). "
            "Write a fast Python script using " + PYTHON + " to scan the entire 570k+ protein corpus for UNDOCUMENTED "
            "universal sequence laws, cryptic cross-kingdom conserved motifs, or biophysical anomalies. "
            "Ideas: (1) Long exact or near-exact k-mers (k >= 12-18) shared across completely unrelated protein families "
            "AND distant kingdoms of life (e.g., Viruses <-> Eukaryotes or Archaea <-> Bacteria) that are NOT known "
            "universal catalytic sites (like Walker A/B or ribosomal); (2) Surprising universal statistical regularities "
            "in N-terminal/C-terminal amino acid positioning, periodicity, or dipeptide/tripeptide avoidance/enrichment "
            "across the tree of life; (3) Length-distribution or charge-asymmetry quantum peaks across kingdoms. "
            "Use `search_web` to verify whether your top 2-3 sharpest discoveries are already documented in biochemistry/proteomics."
        ),
    },
    {
        "name": "usgs_quakes",
        "role": "Scout 5: USGS Global Seismicity",
        "mission": (
            "Download a massive multi-decade global earthquake corpus (M >= 4.5 from 1975 to 2026, ~250,000+ earthquakes, "
            "or M >= 4.0 from 1990 to 2026, ~400,000+ earthquakes) from the USGS FDSN Event Web Service "
            "(`https://earthquake.usgs.gov/fdsnws/event/1/query?format=csv&starttime=...&endtime=...&minmagnitude=4.5`) "
            f"into `{BASE_DIR}/corpora/usgs_quakes/` (query in 2-year chunks to stay well under the 20,000 row/query limit). "
            "Write a fast Python script using " + PYTHON + " to search for UNDOCUMENTED, statistically ironclad global "
            "geophysical laws or anomalies — strictly controlling for catalog completeness (e.g., M >= 5.0 or M >= 5.5), "
            "declustering (removing local aftershocks), and reporting artifacts (like fixed 10 km / 33 km default depths!). "
            "Ideas: (1) Antipodal or long-range (>5000 km) dynamic triggering asymmetries by focal depth or azimuth; "
            "(2) Deep-focus (>300 km) earthquake clustering, depth-gap fine structure, or magnitude-depth scaling breaks; "
            "(3) Unexpected multi-year / seasonal / Earth-rotation / lunar-phase modulation that survives strict declustering "
            "and permutation tests on M >= 5.5 events. "
            "Use `search_web` to check if your top 2-3 anomalies are already known in seismology."
        ),
    },
]

phase("Phase 1: Multi-Corpus Swarm Recon")
log("Launching 5 parallel domain scout agents across OEIS, MPCORB, GWAS Catalog, UniProt Swiss-Prot, and USGS Seismicity...")

async def run_scouts(scope):
    results = await parallel(
        TARGETS,
        lambda t: agent(
            prompt=(
                f"You are {t['role']}, part of an autonomous scientific discovery swarm.\n"
                f"Working directory: `{BASE_DIR}/corpora/{t['name']}` (create it if needed).\n"
                f"Python interpreter with numpy/scipy/pandas/sklearn/sympy/requests/statsmodels/networkx: `{PYTHON}`.\n\n"
                f"MISSION:\n{t['mission']}\n\n"
                "CRITICAL RULES:\n"
                "- Be brutally honest and scientifically rigorous. Do NOT hallucinate or exaggerate.\n"
                "- Report exact numbers, p-values / term match counts, and concrete artifacts/confounds.\n"
                "- Save your analysis script(s) and a summary JSON in your corpus directory so Phase 2 agents can build on them.\n"
                "- Return your structured findings via `finish`."
            ),
            schema=SCOUT_SCHEMA,
            role=t["role"],
            model="inherit",
        ),
    )
    log("Phase 1 tokens used:", tokens_used(scope)["total_tokens"])
    return results

results = await with_budget(run_scouts, max_agents=5, max_seconds=600)

summary_path = f"{BASE_DIR}/phase1_results.json"
with open(summary_path, "w") as f:
    json.dump(results, f, indent=2)

for r in results:
    top_score = max((c["breakthrough_score_1_to_10"] for c in r["top_candidates"]), default=0)
    log(
        f"[{r['corpus_name']}] downloaded={r['download_succeeded']} "
        f"records={r['record_count']:,} candidates={len(r['top_candidates'])} max_score={top_score}/10"
    )
    for c in r["top_candidates"]:
        log(f"   - ({c['breakthrough_score_1_to_10']}/10) {c['title']}: {c['quantitative_evidence'][:140]}")

print(f"Saved full Phase 1 results to {summary_path}")
