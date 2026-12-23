# FAERS Discovery Swarm

**A 25-agent forensic swarm deployed on the 21,054,159-report live FDA Adverse Event Reporting System (FAERS) corpus.**

We built a 3-phase multi-agent swarm to hunt for undocumented, unpublished adverse drug reactions across 12 modern blockbuster drugs—and uncovered something even more striking: **every apparent "blockbuster novel safety signal" (up to ROR = 1,892.7) collapsed under case-level forensic inspection into previously undocumented FDA, Health Canada, or EMA database corruption, E2B cloning loops, or regulatory coding distortions**—one of which has already contaminated peer-reviewed pharmacovigilance literature.

Read the full red-team-verified dossier in **[REPORT.md](REPORT.md)** or explore the interactive site with live `api.fda.gov` verification at **[chiefautism.github.io/fda-faers-forensics](https://chiefautism.github.io/fda-faers-forensics/)**.

---

## Key Verified Discoveries

| Rank | Grade | Drug | MedDRA Term | Finding | Key Evidence |
| :--- | :---: | :--- | :--- | :--- | :--- |
| **1** | **A** | `UPADACITINIB` *(platform-wide)* | `CROHN^S DISEASE` | Systemic live openFDA apostrophe-to-caret (`^`) corruption & HTTP 400 `.exact` parser crash across **>93,000+ records** | `59,092` `CROHN^S` (89.6% of all Crohn's); HTTP 400 on `.exact` query; **58,117×** ROR inflation |
| **2** | **A** | `TIRZEPATIDE` | `THERAPEUTIC RESPONSE CHANGED` | Internal `FDA-CTU` MedWatch coding anomaly locked to the **July 1, 2025 CVS Caremark Zepbound formulary exclusion** | `2,262/2,265` (99.87%) `FDA-CTU`, 0 Eli Lilly; 99–100% stripped metadata; ROR = `64.84` (#1 drug globally) |
| **3** | **A** | `ERENUMAB` | `BLEPHAROSPASM` (+ `FACET JOINT SYNDROME`) | Catastrophic Health Canada → FAERS multi-MAH cloning of Canadian female(s) aged 40/43 with **pre-approval 2015/2018 dates** | `1,086` `ERENUMAB-AOOE` reports (68.6% of CA); up to `1,343` drugs & `1,201` dup links/record; contaminated **PMID 38264523** |
| **4** | **B** | `DUPILUMAB` | `EXPOSURE VIA SKIN CONTACT` | `16,495`-case Sanofi Patient-Support-Program dual-coding distortion (>10× any other drug worldwide) | `99.77%` dual-coded; `87.0%` Sanofi (99.8% in 2025–2026); `96.7%` non-serious; 2022: `150` → 2026: `5,875` |
| **5** | **B** | `TECLISTAMAB` | `IGA NEPHROPATHY` (+ `IVTH NERVE PARALYSIS`) | Extreme EMA `AUTODUP` loop inflating **1 UK male (age 79)** into 35 records, `861` dup links & `704` drug entries | `35` records = `1` patient across 15 MAHs; `30/30` overlap with IVth nerve palsy (`ROR=1,892.7`); 44× teclistamab in 1 ICSR |
| **6** | **B** | `SEMAGLUTIDE` | `SLEEP DISORDER DUE TO A GENERAL MEDICAL CONDITION` | Health Canada multi-MAH cascade of 3–4 severe-asthma females fabricating Ozempic sleep/cough signals | `90.8%` CA; `83.5%` at exactly 3 ages (`51`, `61`, `32`); `0.0%` sole PS; `94%` co-reported asthma/wheezing |

---

## Architecture

```mermaid
flowchart LR
    A["21,054,159 FAERS Reports<br/>12 Modern Drugs"] --> B["Stage 1: Quantitative Triage<br/>256 Anomalies (ROR025>=2.5, IC025>=1.2)"]
    B --> C["Phase 1 Swarm: 10 Parallel<br/>Label & Literature Auditors"]
    C --> D["14 Surviving Candidates"]
    D --> E["Phase 2 Swarm: 14 Parallel<br/>Case-Level Forensic Investigators"]
    E --> F["13 Grade A/B Dossiers"]
    F --> G["Phase 3: Adversarial<br/>Red-Team Skeptic"]
    G --> H["6 Verified Novel Discoveries<br/>(3 Grade A, 3 Grade B)<br/>7 Debunked / Deduplicated"]
```

---

## Repository Contents

- [`REPORT.md`](REPORT.md) — Full publication-style forensic report with exact metrics, sample FDA Safety Report IDs, and the debunked candidates table.
- [`stage1_triage.py`](stage1_triage.py) — Quantitative pharmacovigilance disproportionality scanner (computes exact ROR, 95% CI, PRR, IC, and WHO $\text{IC}_{025}$ against the full 21M-report openFDA FAERS background and caches FDA SPL labels).
- [`lit_and_case_tools.py`](lit_and_case_tools.py) — Standalone forensic CLI (`label-search`, `lit-check` across PubMed / Europe PMC / OpenAlex, and `case-forensics` over 100 individual FAERS ICSRs).
- [`swarm_workflow.py`](swarm_workflow.py) — 3-phase multi-agent orchestration script (10 parallel Novelty Auditors → 14 parallel Case-Level Forensic Investigators → Adversarial Red-Team Skeptic).
- [`data/`](data/) — Complete reproducible artifacts:
  - [`data/stage1_triage.json`](data/stage1_triage.json) — All 256 statistical anomalies from Stage 1.
  - [`data/swarm_results.json`](data/swarm_results.json) — Full JSON outputs from Phases 1, 2, and 3.
  - [`data/cases/`](data/cases/) — Cached 100-case forensic summaries for each investigated signal.
  - [`data/labels/`](data/labels/) — Cached FDA SPL prescribing labels.

---

## Quick Reproduction (Zero External Dependencies)

All Python scripts use only the Python 3 standard library.

```bash
# 1. Verify the live openFDA apostrophe-to-caret HTTP 400 bug directly:
curl -s 'https://api.fda.gov/drug/event.json?search=patient.reaction.reactionmeddrapt.exact:"CROHN%5ES+DISEASE"&limit=1'

# 2. Run case-level forensics on any drug + MedDRA reaction:
python3 lit_and_case_tools.py case-forensics --drug TIRZEPATIDE --term "THERAPEUTIC RESPONSE CHANGED" --limit 100

# 3. Check FDA label & literature novelty across PubMed, Europe PMC, and OpenAlex:
python3 lit_and_case_tools.py label-search --drug TIRZEPATIDE --terms "therapeutic response,efficacy,loss of effect"
python3 lit_and_case_tools.py lit-check --drug TIRZEPATIDE --term "therapeutic response changed"

# 4. Re-run the full Stage 1 scan (optional: export FDA_API_KEY=... for 120k req/day):
python3 stage1_triage.py
```

---

## Data Attribution

All adverse event and drug labeling data was retrieved from the public [openFDA API](https://open.fda.gov/apis/) under the [openFDA license](https://open.fda.gov/license). Literature verification used public [NCBI PubMed E-utilities](https://www.ncbi.nlm.nih.gov/books/NBK25501/), [Europe PMC](https://europepmc.org/RestfulWebService), and [OpenAlex](https://openalex.org/).
