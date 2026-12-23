"""
Multi-Wave Agent Swarm Workflow for Novel Pharmacovigilance & Data-Integrity Discovery
across the 21,054,159-report FDA FAERS corpus.

Phase 1: 10 parallel Drug Novelty Auditors (FDA Label + PubMed + Europe PMC + OpenAlex)
Phase 2: Parallel Case-Level Forensic Investigators (100-case FAERS forensics, confounding, dechallenge, temporal trends)
Phase 3: Adversarial Red-Team Skeptic (attempts to debunk every surviving discovery)
"""

import json
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent
TRIAGE_PATH = BASE_DIR / "data" / "stage1_triage.json"
TOOLS_PATH = BASE_DIR / "lit_and_case_tools.py"
OUT_PATH = BASE_DIR / "data" / "swarm_results.json"

triage = json.loads(TRIAGE_PATH.read_text())
TARGET_DRUGS = [
    "TIRZEPATIDE", "SEMAGLUTIDE", "DUPILUMAB", "UPADACITINIB", "ERENUMAB",
    "ESKETAMINE", "EMPAGLIFLOZIN", "RISANKIZUMAB", "OSIMERTINIB", "TECLISTAMAB",
]

# Schema for Phase 1
PHASE1_SCHEMA = {
    "type": "object",
    "properties": {
        "drug": {"type": "string"},
        "candidates": {
            "type": "array",
            "items": {
                "type": "object",
                "properties": {
                    "drug": {"type": "string"},
                    "term": {"type": "string"},
                    "category": {"type": "string", "enum": ["NOVEL_CLINICAL_SIGNAL", "FAERS_DATA_ANOMALY"]},
                    "faers_count": {"type": "integer"},
                    "ror": {"type": "number"},
                    "ic025": {"type": "number"},
                    "label_status": {"type": "string"},
                    "pubmed_exact_hits": {"type": "integer"},
                    "pubmed_broad_hits": {"type": "integer"},
                    "europe_pmc_hits": {"type": "integer"},
                    "synonyms_checked": {"type": "array", "items": {"type": "string"}},
                    "why_promising": {"type": "string"},
                },
                "required": [
                    "drug", "term", "category", "faers_count", "ror", "ic025",
                    "label_status", "pubmed_exact_hits", "pubmed_broad_hits",
                    "europe_pmc_hits", "synonyms_checked", "why_promising"
                ],
            },
        },
        "rejected_summary": {"type": "string"},
    },
    "required": ["drug", "candidates", "rejected_summary"],
}

# Schema for Phase 2
PHASE2_SCHEMA = {
    "type": "object",
    "properties": {
        "drug": {"type": "string"},
        "term": {"type": "string"},
        "category": {"type": "string"},
        "verdict": {
            "type": "string",
            "enum": [
                "CONFIRMED_NOVEL_SIGNAL",
                "CONFIRMED_DATA_CORRUPTION_DISCOVERY",
                "CONFOUNDED_OR_KNOWN",
                "INSUFFICIENT_EVIDENCE",
            ],
        },
        "novelty_grade": {"type": "string", "enum": ["A", "B", "C", "REJECT"]},
        "total_faers_cases": {"type": "integer"},
        "ror": {"type": "number"},
        "ic025": {"type": "number"},
        "sole_primary_suspect_pct": {"type": "number"},
        "hcp_reported_pct": {"type": "number"},
        "serious_cases_in_sample": {"type": "integer"},
        "deaths_in_sample": {"type": "integer"},
        "hospitalizations_in_sample": {"type": "integer"},
        "yearly_trend_summary": {"type": "string"},
        "label_verification": {"type": "string"},
        "literature_verification": {"type": "string"},
        "confounding_analysis": {"type": "string"},
        "mechanism_hypothesis": {"type": "string"},
        "devils_advocate": {"type": "string"},
        "sample_safetyreportids": {"type": "array", "items": {"type": "string"}},
    },
    "required": [
        "drug", "term", "category", "verdict", "novelty_grade", "total_faers_cases",
        "ror", "ic025", "sole_primary_suspect_pct", "hcp_reported_pct",
        "serious_cases_in_sample", "deaths_in_sample", "hospitalizations_in_sample",
        "yearly_trend_summary", "label_verification", "literature_verification",
        "confounding_analysis", "mechanism_hypothesis", "devils_advocate",
        "sample_safetyreportids",
    ],
}

# Schema for Phase 3
PHASE3_SCHEMA = {
    "type": "object",
    "properties": {
        "verified_discoveries": {
            "type": "array",
            "items": {
                "type": "object",
                "properties": {
                    "rank": {"type": "integer"},
                    "drug": {"type": "string"},
                    "term": {"type": "string"},
                    "discovery_type": {"type": "string"},
                    "confidence_grade": {"type": "string"},
                    "headline": {"type": "string"},
                    "key_metrics": {"type": "string"},
                    "red_team_checks_passed": {"type": "string"},
                    "clinical_or_scientific_significance": {"type": "string"},
                    "caveats": {"type": "string"},
                    "sample_safetyreportids": {"type": "array", "items": {"type": "string"}},
                },
                "required": [
                    "rank", "drug", "term", "discovery_type", "confidence_grade",
                    "headline", "key_metrics", "red_team_checks_passed",
                    "clinical_or_scientific_significance", "caveats", "sample_safetyreportids"
                ],
            },
        },
        "debunked_or_downgraded": {
            "type": "array",
            "items": {
                "type": "object",
                "properties": {
                    "drug": {"type": "string"},
                    "term": {"type": "string"},
                    "reason_debunked": {"type": "string"},
                },
                "required": ["drug", "term", "reason_debunked"],
            },
        },
    },
    "required": ["verified_discoveries", "debunked_or_downgraded"],
}


def build_phase1_prompt(drug_name: str) -> str:
    info = triage["drugs"][drug_name]
    anomalies_lines = "\n".join(
        f"  - {a['term']} | count={a['a']} | ROR={a['ror']} (95%CI_low={a['ror_025']}) | IC025={a['ic_025']}"
        for a in info["anomalies"]
    )
    extra_note = ""
    if drug_name == "ERENUMAB":
        extra_note = (
            "\nSPECIAL NOTE FOR ERENUMAB: Notice ~90 bizarre signals with ROR 300-1336 (e.g., FACET JOINT SYNDROME, "
            "BLEPHAROSPASM, BREAST CANCER STAGE III, PEMPHIGUS) out of only 2,366 reports! "
            "Run `case-forensics` on 1-2 of those terms (e.g. BLEPHAROSPASM) to check if there is a massive "
            "FAERS data-corruption / duplicate-report / spam cluster! If so, report it as category='FAERS_DATA_ANOMALY'."
        )
    return f"""Audit FAERS anomalies for {drug_name} ({info['class']}, brands: {', '.join(info['brands'])}, N={info['n_drug']:,} reports).

Your job: find 1 to 3 GENUINELY NOVEL, UNLABELLED, UNPUBLISHED clinical adverse event signals (or major FAERS data-integrity anomalies) from the statistical anomalies below.

Statistical anomalies for {drug_name} (from 21,054,159 FAERS reports):
{anomalies_lines}
{extra_note}

Instructions:
1. Immediately ignore obvious indication-bias terms (the disease the drug treats or its direct progression/surgery), administrative/product-use terms, and well-known textbook class side effects.
2. Pick the 3 to 5 MOST SURPRISING, clinically specific, potentially unlabelled/unpublished signals from the list above.
3. For each of those 3-5 signals, run our verification CLI via `run_command`:
   - `python3 {TOOLS_PATH} label-search --drug {drug_name} --terms "<term>,<synonym1>,<synonym2>"`
   - `python3 {TOOLS_PATH} lit-check --drug {drug_name} --term "<term>" --synonyms "<synonym1>,<synonym2>"`
   (You can chain commands with `;` in one `run_command` call to be fast!)
4. Keep ONLY signals that are:
   - ABSENT from the official FDA drug label (even under synonyms!), AND
   - ZERO or VERY FEW (<= 3) hits in PubMed / Europe PMC (genuinely unreported or near-unreported in medical literature!),
   - OR a major FAERS data-corruption anomaly (category='FAERS_DATA_ANOMALY').
5. If NO anomalies survive for {drug_name}, return an empty `candidates` list — NEVER fabricate or force weak candidates!
6. Return your final answer via `finish` matching the required JSON schema.
"""


def build_phase2_prompt(cand: dict) -> str:
    drug = cand["drug"]
    term = cand["term"]
    syns = ",".join(cand.get("synonyms_checked", []))
    return f"""Forensic case-level investigation: {drug} -> {term} (category: {cand['category']}).

Prior triage numbers: FAERS count={cand['faers_count']}, ROR={cand['ror']}, IC025={cand['ic025']}.
Phase 1 note: {cand['why_promising']}

Instructions:
1. Run `case-forensics` via `run_command`:
   `python3 {TOOLS_PATH} case-forensics --drug "{drug}" --term "{term}" --limit 100`
2. Also run an expanded `label-search` and `lit-check` with additional clinical synonyms / parent terms (beyond: {syns}) to double-check that the FDA label and PubMed/Europe PMC truly do NOT mention this reaction under another name!
3. Carefully analyze the forensic output:
   - Check `sole_primary_suspect_pct`: Is {drug} the sole primary suspect, or is a co-suspect/concomitant drug (like metformin, an SGLT2i, a GLP-1, a steroid, chemo, etc.) actually driving it?
   - Check `reporter_qualification`: Compute `hcp_reported_pct` = 100 * (Physician + Pharmacist + Other_HCP) / sampled_cases.
   - Check `top_co_reported_reactions` and `countries_top5` and `yearly_trend`: Is this a genuine clinical pattern across independent patients, or a duplicate/spam/litigation/single-patient cluster? (If it is a massive duplicate/corrupted cluster in live FDA FAERS, grade it as `CONFIRMED_DATA_CORRUPTION_DISCOVERY`!)
   - Check `seriousness` (deaths, hospitalizations, life-threatening, disabling) and `action_taken_with_drug` / `reaction_outcome` (dechallenge recovery!).
   - Formulate a rigorous mechanistic pharmacological hypothesis AND a brutal devil's advocate counter-argument.
4. Be ruthlessly honest:
   - Grade `A`: Unlabelled (even under synonyms), 0-2 PubMed hits, high sole-primary-suspect %, HCP-confirmed cases, clear non-confounded pattern (or undeniable major FAERS database corruption discovery).
   - Grade `B`: Strong signal with minor caveats (e.g., 3-5 lit hits, or moderate confounding that cannot fully explain the signal).
   - Grade `C` or `REJECT`: Actually labelled under a synonym, well-published, clearly confounded by indication or co-drug, or trivial noise.
5. Return your structured forensic dossier via `finish`.
"""


# ========================
# EXECUTE PHASE 1 SWARM
# ========================
phase("Phase 1: Parallel Label & Literature Novelty Swarm (10 Drugs)")
log(f"Launching 10 parallel specialist agents over {triage['faers_total']:,} FAERS reports...")

phase1_results = await parallel(
    TARGET_DRUGS,
    lambda d: agent(
        build_phase1_prompt(d),
        schema=PHASE1_SCHEMA,
        role=f"Novelty Auditor: {d}",
        model="flash",
    ),
)

all_candidates = []
for res in phase1_results:
    cands = res.get("candidates", [])
    log(f"  [{res['drug']}] {len(cands)} candidate(s) survived Phase 1 | Rejected: {res['rejected_summary'][:140]}")
    for c in cands:
        all_candidates.append(c)

# Deduplicate by (drug, term) and cap at 14 strongest by IC025
seen = set()
deduped = []
for c in sorted(all_candidates, key=lambda x: x["ic025"], reverse=True):
    key = (c["drug"].upper(), c["term"].upper())
    if key not in seen:
        seen.add(key)
        deduped.append(c)
deduped = deduped[:14]

log(f"Phase 1 complete: {len(deduped)} unique novel candidates advancing to Phase 2 Forensic Swarm.")

# ========================
# EXECUTE PHASE 2 SWARM
# ========================
phase("Phase 2: Parallel Case-Level Forensic Swarm")
if deduped:
    phase2_results = await parallel(
        deduped,
        lambda c: agent(
            build_phase2_prompt(c),
            schema=PHASE2_SCHEMA,
            role=f"Forensic Investigator: {c['drug']} -> {c['term'][:28]}",
            model="flash",
        ),
    )
else:
    phase2_results = []

survivors = []
for r in phase2_results:
    log(
        f"  [{r['verdict']} | Grade {r['novelty_grade']}] {r['drug']} -> {r['term']} "
        f"(n={r['total_faers_cases']}, ROR={r['ror']}, solePS={r['sole_primary_suspect_pct']}%, HCP={r['hcp_reported_pct']}%)"
    )
    if r["verdict"] in ("CONFIRMED_NOVEL_SIGNAL", "CONFIRMED_DATA_CORRUPTION_DISCOVERY") and r["novelty_grade"] in ("A", "B"):
        survivors.append(r)

log(f"Phase 2 complete: {len(survivors)} Grade A/B discoveries advancing to Phase 3 Adversarial Red-Team.")

# ========================
# EXECUTE PHASE 3 RED-TEAM
# ========================
phase("Phase 3: Adversarial Red-Team Verification")
red_team_prompt = f"""You are an adversarial, skeptical FDA pharmacovigilance reviewer and scientific red-teamer.

Below are {len(survivors)} Grade A/B discoveries proposed by our Phase 2 Forensic Swarm from the 21,054,159-report FDA FAERS corpus:
{json.dumps(survivors, indent=2)}

Your mission: TRY YOUR HARDEST TO DEBUNK EACH ONE!
For each candidate above, use `run_command` with `{TOOLS_PATH}` to run adversarial checks that the earlier agents might have missed:
1. Search the FDA label for broader/alternative clinical synonyms, MedDRA parent terms, or class terms (`label-search`).
2. Search PubMed / Europe PMC (`lit-check`) using alternative phrasing, brand names, or drug class terms to see if a case report or pharmacovigilance paper ALREADY published this exact signal!
3. Check the forensic JSON in `{BASE_DIR}/data/cases/` if needed to spot hidden co-medication confounding, indication bias, or duplicate reporting artifacts.

Rules:
- If you find that a candidate IS actually on the FDA label under a synonym, OR IS already well-published in PubMed, OR is clearly caused by a co-prescribed drug / underlying disease, move it to `debunked_or_downgraded` with the exact evidence!
- If a candidate SURVIVES your hardest adversarial attack, include it in `verified_discoveries` ranked from most extraordinary (#1) to least, citing exact numbers, sample FDA safetyreportids, and the exact red-team checks it survived!
- Return your verdict via `finish`.
"""

red_team_result = await agent(
    red_team_prompt,
    schema=PHASE3_SCHEMA,
    role="Adversarial Red-Team Skeptic",
    model="inherit",
)

final_bundle = {
    "faers_total": triage["faers_total"],
    "faers_last_updated": triage["last_updated"],
    "phase1_results": phase1_results,
    "phase2_results": phase2_results,
    "phase3_red_team": red_team_result,
}
OUT_PATH.write_text(json.dumps(final_bundle, indent=2))
log(
    f"ALL PHASES COMPLETE! {len(red_team_result['verified_discoveries'])} red-team-verified discoveries saved to {OUT_PATH}"
)
print(json.dumps(red_team_result, indent=2))
