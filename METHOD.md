# Autonomous Discovery Swarm Methodology

All studies in this repository follow a **3-phase adversarial discovery protocol** engineered to avoid the classic failure modes of automated science (p-hacking, data artifacts, rediscovering known literature, and plausible-sounding but invalid proofs).

## Phase 1 — Multi-Corpus Scout Swarm
* **Goal:** Ingest entire public scientific corpora locally (100k–20M+ records) rather than cherry-picking small API slices, and run broad algorithmic anomaly/structure scans across domains in parallel.
* **Outputs:** Parsed local corpora, raw candidate lists, preliminary statistical significance, and initial confound flags.
* **Orchestrator:** [`swarm/phase1_scout_swarm.py`](swarm/phase1_scout_swarm.py)

## Phase 2 — Deep Mechanistic Mining & Proof Generation
* **Goal:** Take the highest-signal tracks from Phase 1 and push them to mechanistic depth:
  * Stratification across independent cohorts, taxonomic clades, or orbital regions.
  * Exact Monte Carlo null models and look-elsewhere corrections.
  * Symbolic proofs (SymPy) and infinite-parameter generalizations for mathematical findings.
  * Systematic prior-art searches across arXiv, PubMed, ADS, OEIS, and domain catalogs.
* **Orchestrator:** [`swarm/phase2_deep_mine_swarm.py`](swarm/phase2_deep_mine_swarm.py)

## Phase 3 — Independent Gold-Standard Verification & Adversarial Red-Teaming
* **Goal:** Assign dedicated specialist agents whose explicit mandate is to **falsify, break, or downgrade** Phase 2's claims:
  * **Physics / Astronomy:** Run full 8-planet symplectic backward N-body integration (`REBOUND` WHFast) benchmarked against known ground truth (`(1270) Datura`) and cross-check every member designation against all recent published catalogs.
  * **Pure Mathematics:** Audit every logical step as a hostile journal referee, test necessary-vs-sufficient conditions (e.g., exact Hamburger/Stieltjes Hankel determinants and Stieltjes–Perron inversion), close external formula dependencies with first-principles proofs, and push independent brute-force verification.
  * **Biomedicine / Proteomics:** Control for cohort overlap, strand flips, curation bugs, sequence-continuity invariants (e.g., Kirchhoff's law on 1D walks), and prior literature.
* **Rule:** Any claim that fails Phase 3 is **killed or downgraded in writing** in the study's `REPORT.md`.
* **Orchestrator:** [`swarm/phase3_redteam_verify_swarm.py`](swarm/phase3_redteam_verify_swarm.py)
