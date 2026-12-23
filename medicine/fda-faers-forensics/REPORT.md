# Forensic Discovery Report: 25-Agent Swarm Audit of the 21M-Report FDA FAERS Corpus

> **The Meta-Discovery:** Across **21,054,159** live FDA Adverse Event Reporting System (FAERS) reports (updated `2026-10-28`) and **256** statistically extreme disproportionality signals across 12 modern drugs, **zero** genuinely novel, unlabelled, unpublished *clinical* adverse drug reactions survived case-level forensic auditing and adversarial red-teaming. Instead, every apparent "blockbuster novel signal" (including signals with ROR > 800–1,890) proved to be a **previously undocumented, systemic FDA, Health Canada, or EMA database corruption, E2B duplication cascade, or regulatory coding distortion**—one of which has already contaminated peer-reviewed pharmacovigilance literature.

---

## Swarm Architecture & Funnel

- **Corpus:** Live openFDA FAERS (`21,054,159` reports, last updated `2026-10-28`), cross-referenced against official FDA SPL prescribing labels, PubMed (NCBI E-utilities), Europe PMC, and OpenAlex.
- **Stage 1 (`stage1_triage.py`):** Quantitative disproportionality scan across 12 modern drugs → **256 anomalies** ($\text{ROR}_{025} \ge 2.5$, $\text{IC}_{025} \ge 1.2$, $a \ge 25$).
- **Phase 1 Swarm:** 10 parallel Label & Literature Novelty Auditors → **14 surviving candidates**.
- **Phase 2 Swarm:** 14 parallel Case-Level Forensic Investigators (pulling up to 100 individual FAERS ICSRs each) → **13 Grade A/B dossiers**.
- **Phase 3 Red-Team:** Adversarial Red-Team Skeptic → **6 verified novel discoveries (3 Grade A, 3 Grade B)** and **7 debunked/deduplicated candidates**.

---

## Verified Novel Discoveries (Survived Adversarial Red-Teaming)

### #1 — Systemic Live OpenFDA Apostrophe-to-Caret (`^`) MedDRA Corruption & HTTP 400 Parser Failure (Grade A)
- **Scope:** Platform-wide across **>93,000+ live FAERS records** on every possessive eponymous MedDRA Preferred Term:
  - `CROHN^S DISEASE`: **59,092** records (89.6% of all Crohn's reports vs 6,865 with apostrophe)
  - `PARKINSON^S DISEASE`: **16,798** records
  - `DEMENTIA ALZHEIMER^S TYPE`: **7,924** records
  - `SJOGREN^S SYNDROME`: **4,514** records
  - `NON-HODGKIN^S LYMPHOMA`: **4,458** records
  - `RAYNAUD^S PHENOMENON`: **4,148** records
  - `HODGKIN^S DISEASE`: **3,042** records
  - `FOURNIER^S GANGRENE`: **2,491** records
- **Mechanism of Failure:** OpenFDA's ETL converts apostrophes (`'`) into carets (`^`) in indexed MedDRA strings. Because `^` is the Elasticsearch/Lucene boost operator, querying those exact server-returned strings back via OpenFDA's documented `.exact:"TERM"` syntax returns **HTTP 400 `BAD_REQUEST`** (`"Search not supported: patient.reaction.reactionmeddrapt.exact:\"CROHN^S DISEASE\""`). Any automated disproportionality pipeline that falls back or drops the denominator suffers catastrophic false-positive inflation (e.g., Upadacitinib `CROHN^S DISEASE` inflated **58,117×** from true ROR `5.11` to `296,979.89`).
- **Red-Team Verification:** Confirmed live on `api.fda.gov`; verified undocumented in PubMed/pharmacovigilance literature; deduplicated against the redundant `RISANKIZUMAB → CROHN^S DISEASE` twin.
- **Sample FDA Safety Report IDs:** `27327203`, `27328370`, `27322164`, `27325060`, `27312409`, `27304144`.

---

### #2 — Internal FDA-CTU MedWatch Coding Anomaly Locked to the July 1, 2025 CVS Caremark Formulary Exclusion (Grade A)
- **Drug & Term:** `TIRZEPATIDE` → `THERAPEUTIC RESPONSE CHANGED` (`n = 2,265`, ROR = `64.84`, $\text{IC}_{025} = 5.29$)
- **Forensic Signature:**
  - **2,262 of 2,265 (99.87%)** were transmitted by the FDA's own internal Central Triage Unit (`FDA-CTU`); **0** came from manufacturer Eli Lilly.
  - **2,261 of 2,265 (99.82%)** specifically name **Zepbound / KwikPen**, versus only 3 mentioning Mounjaro (0% primary suspect)—despite identical active ingredient.
  - **99–100% stripped E2B metadata** (missing patient sex, age, indication, action taken, and outcome), **99% non-serious** (0 deaths, 1 hospitalization), and **1% HCP-reported**.
  - **Exact Temporal Lock:** **2,264 of 2,265** arrived between **July 2025 and August 2026**, surging abruptly on **July 1, 2025** (the exact date CVS Caremark excluded Zepbound from its commercial formulary in favor of Wegovy) and tapering immediately after CVS Health's May 2026 reversal announcement.
- **Impact:** Coding formulary/insurance-access consumer complaints solely to MedDRA PT `Therapeutic response changed` artificially propelled tirzepatide to the **#1 drug worldwide** for this PT (2,265 vs #2 lisdexamfetamine at 152).
- **Sample FDA Safety Report IDs:** `27012246`, `27003437`, `27003438`, `27003439`, `27003440`.

---

### #3 — Health Canada Multi-MAH Mega-Polypharmacy Cloning Catastrophe Contaminating Published Literature (Grade A)
- **Drug & Terms:** `ERENUMAB` (`ERENUMAB-AOOE`) → `BLEPHAROSPASM` (`n = 437` medicinalproduct / `1,086` `ERENUMAB-AOOE`; ROR = `812.65`, $\text{IC}_{025} = 8.34$) and co-clustered `FACET JOINT SYNDROME` (`n = 924` `ERENUMAB-AOOE`, ROR = `1,336.24`; **671 reports co-report both**).
- **Forensic Signature:**
  - **95.6% (1,038/1,086)** originate from Canada (`occurcountry=CA`); **100% (381/381)** Female; **95.3%** aged exactly **40 or 43**; **0.0% sole primary suspect**.
  - Single records contain a median of **190 drugs** (max **1,343 drugs**), **236 reactions**, and up to **1,201 `reportduplicate` cross-links**, with **75.1% coded as fatal (328/437)** across an 11-year span—including **pre-approval timestamps (`2015-09-18`, `2018-03-14`)** before erenumab's May 2018 FDA approval.
  - Accounts for **68.6% of all Canadian blepharospasm** and **75.8% of all facet joint syndrome worldwide** in FAERS.
- **Scientific Impact:** Red-team literature auditing confirmed that early duplicates from this exact Canadian cluster **already contaminated peer-reviewed FAERS literature** (*Frontiers in Pharmacology* 2024, PMID `38264523`).
- **Sample FDA Safety Report IDs:** `11519456`, `14638057`, `16008854`, `16075902`, `17433139`, `24802681`.

---

### #4 — 16,495-Case Sanofi Patient-Support-Program MedDRA Dual-Coding Distortion (Grade B)
- **Drug & Term:** `DUPILUMAB` → `EXPOSURE VIA SKIN CONTACT` (`n = 16,495`, ROR = `71.4`, $\text{IC}_{025} = 4.66$)
- **Forensic Signature:** Over **10× larger** than any other drug globally; **91.2%** occurred in 2024–2026 (surging from `150` in 2022 to `5,875` in 2026, after the latest published Dupilumab FAERS paper PMID `40074775`). Sanofi Aventis transmitted **87.0%** overall (**99.8%** in 2025–2026) of US consumer/patient-support calls about pen/syringe dripping onto skin, systematically dual-coding **99.77% (16,457/16,495)** with `Accidental exposure to product` + `Exposure via skin contact` despite **96.7% non-seriousness** and zero biological plausibility for transdermal IgG4 (~147 kDa) toxicity.
- **Sample FDA Safety Report IDs:** `27325611`, `27325616`, `27325632`, `27325655`, `27325879`.

---

### #5 — Extreme EMA `AUTODUP` & Multi-MAH E2B Bloat: 1 Patient → 35 Records, 861 Duplicate Links & 704 Drug Entries (Grade B)
- **Drug & Terms:** `TECLISTAMAB` → `IGA NEPHROPATHY` (`n = 35`, ROR = `282.32`, $\text{IC}_{025} = 5.25$) and strict subset `IVTH NERVE PARALYSIS` (`n = 30`, ROR = `1,892.72`, $\text{IC}_{025} = 5.27$; **30/30 overlap**).
- **Forensic Signature:** Both extreme statistical signals originate from **one single 79-year-old UK male multiple myeloma patient** (100% GB/EU, 100% Other HCP, 32/32 Male age `79.0`, 100% co-reported COVID-19, 0% sole primary suspect) amplified by an EMA `AUTODUP` / multi-MAH E2B routing loop across **15 pharmaceutical senders** over 16 months—reaching version 27, **861 `reportduplicate` cross-links** in report `27184317`, and **704 drug entries (including 44 duplicate teclistamab rows)** inside single record `26305843`.
- **Sample FDA Safety Report IDs:** `27184317`, `27173085`, `27129382`, `26565935`, `26305843`.

---

### #6 — Health Canada Multi-MAH Duplication Cascade Fabricating Semaglutide Sleep & Respiratory Signals (Grade B)
- **Drug & Terms:** `SEMAGLUTIDE` → `SLEEP DISORDER DUE TO A GENERAL MEDICAL CONDITION` (`n = 109`, ROR = `16.65`, $\text{IC}_{025} = 3.62$) and co-clustered `PRODUCTIVE COUGH` (`n = 143`).
- **Forensic Signature:** **90.8% (99/109)** Canadian; **91/100** known-sex Female; **83.5% (91/109)** clustered at **exactly 3 ages (`51`: 37, `61`: 35, `32`: 19)**; **0.0% sole primary suspect**; **94%** co-reported wheezing/dyspnea and **92%** asthma on prednisone (`285`), mepolizumab (`194`), and albuterol (`182`). Cross-MAH reporting of just ~3–4 Canadian severe-asthma polypharmacy patients across ~20 non-Novo-Nordisk MAHs fabricated spurious sleep and respiratory safety signals for Ozempic.
- **Sample FDA Safety Report IDs:** `27168185`, `27009293`, `26973331`, `26929144`, `26930276`.

---

## Debunked / Deduplicated Candidates (Caught by Phase 3 Red-Team)

| Drug | Term | Why Debunked or Deduplicated |
| :--- | :--- | :--- |
| `RISANKIZUMAB` | `CROHN^S DISEASE` | Redundant twin of Rank #1 (`^` HTTP 400 bug) + FDA-approved indication bias (Skyrizi Section 1.3) + INN suffix mismatch (`RISANKIZUMAB-RZAA`). |
| `ERENUMAB` | `FACET JOINT SYNDROME` | Redundant co-clustered twin of Rank #3 (`671` reports co-report both blepharospasm and facet joint syndrome). |
| `TECLISTAMAB` | `IVTH NERVE PARALYSIS` | 100% strict subset (`30/30`) of Rank #5 + cranial nerve palsy already labelled on TECVAYLI (Sections 5.2 & 6.1) + bortezomib/thalidomide confounding. |
| `SEMAGLUTIDE` | `PRODUCTIVE COUGH` | Redundant co-clustered twin of Rank #6 (`11/15` identical sample IDs) + severe asthma confounding + labelled pulmonary aspiration warning. |
| `ESKETAMINE` | `ANAPHYLACTIC SHOCK` | 0/48 US Spravato cases—all 48 are EU/CN IV surgical anesthesia polypharmacy cases confounded by rocuronium (`42/48`), propofol (`39/48`), cefazolin (`16/48`); parent ketamine already lists anaphylaxis. |
| `RISANKIZUMAB` | `INFLAMMATORY BOWEL DISEASE` | Approved indication bias + overwhelming co-suspect confounding by secukinumab (IL-17A inhibitor, `27/27` cluster cases) + modest 27-record single-patient EMA cluster. |
| `TECLISTAMAB` | `MULTIPLE ORGAN DYSFUNCTION SYNDROME` | Terminal manifestation of already-labelled Boxed Warning CRS/sepsis + modest 21-record EMA duplicate cluster superseded by Rank #5. |
