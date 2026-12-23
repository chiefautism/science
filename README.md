# chiefautism / science

**Autonomous multi-agent scientific discovery, forensic data mining, and adversarial verification across massive public corpora.**

This repository is an open research lab notebook. Every study pairs large-scale empirical or symbolic mining with **independent physical/mathematical verification and adversarial red-teaming**—explicitly documenting both surviving breakthroughs and killed/debunked false leads.

---

## Studies & Verified Discoveries

| Study | Domain | Corpus Scale | Headline Finding | Status | Report |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **`2026-12-mpcorb-young-families`** | Astrophysics / Solar System | **1,375,016** multi-opposition minor planets (IAU MPCORB) | Three brand-new ultra-young (`< 0.8 Myr`) Solar System asteroid families—**`(82256) 2001 KM8`** (binary primary, `-724 kyr`, `0.22°` pinch), **`(838882) 2014 OZ100`** (`-429 kyr`), and **`(373218) 2012 FK40`** (`-178 to -364 kyr`)—zero prior hits in 2018–2026 catalogs | **N-BODY CONFIRMED** | [REPORT.md](studies/2026-12-mpcorb-young-families/REPORT.md) |
| **`2026-12-oeis-free-cumulants`** | Pure Mathematics / Combinatorics | **403,045** integer sequences (OEIS) | **1.** First-principles solution to Philippe Leroux's 21-year-old 2005 open problem (`A113207` = connected non-crossing antichain covers, verified to `n=8`). **2.** Rigorous Stieltjes–Perron proof that Tutte's `A000260` (3-connected triangulations) is a **unit-rate compound free Poisson law** linked to `A022558`. **3.** Exact cubic GF & asymptotics for 2026 sequence `A393920` (21/21 terms) | **PROVED** *(Thms 1–2)* / **CONJECTURE** *(3)* | [REPORT.md](studies/2026-12-oeis-free-cumulants/REPORT.md) |
| **`2026-12-gwas-mtmr11-inversion`** | Human Genetics | **1,213,683** SNP–trait associations (NHGRI-EBI GWAS Catalog) | Missense variant **`MTMR11` p.Met159Val (`rs11205303-C`)** is the sole genome-wide significant SNP inverting calcific aortic stenosis (`+`), height, scoliosis, and breast cancer against four fibro-compressive / ECM-stiffening disorders (carpal tunnel, spinal stenosis, glaucoma, dense stroma) while breaking the 233/238 height–lean-mass law | **REPLICATED** *(multi-biobank)* | [REPORT.md](studies/2026-12-gwas-mtmr11-inversion/REPORT.md) |
| **`2026-12-uniprot-cterm-threonine`** | Molecular Biology / Proteomics | **576,073** curated proteins / 96,079 families (UniProt Swiss-Prot) | Universal single-position C-terminal (`-1`) **Threonine avoidance** across Archaea, Bacteria, Eukaryota, and Viruses (`Z = -27.24`, `O/E = 0.43–0.70`, surviving secreted-protein & Ser/Val/Ile factorial controls) | **VERIFIED** *(pan-domain)* | [REPORT.md](studies/2026-12-uniprot-cterm-threonine/REPORT.md) |
| **`2026-12-ctgov-causal-discovery`** | Clinical Pharmacology | **6,729** randomized placebo-controlled trials (ClinicalTrials.gov) | PI3K/AKT/mTORC1 hot-flush suppression (`p = 9.75 × 10^-13`) & GLP-1R vs SGLT2i bacterial SSTI dissociation (`p = 4.4 × 10^-7`) | **VERIFIED** *(RCT meta-analysis)* | [README.md](studies/2026-12-ctgov-causal-discovery/README.md) |
| **`2026-12-fda-faers-forensics`** | Pharmacovigilance Forensics | **21M+** FDA FAERS adverse event reports (openFDA) | Undocumented openFDA query/indexing bugs, E2B report cloning loops, and regulatory coding distortions across 21M+ live reports | **VERIFIED** *(live API forensics)* | [REPORT.md](studies/2026-12-fda-faers-forensics/REPORT.md) |

---

## Explicitly Killed / Debunked Claims (Scientific Hygiene)

Every study enforces an adversarial red-team stage designed to **destroy** candidate discoveries before publication. Notable self-caught false leads documented in this repo:

* **Protein Dipeptide "99% Helmholtz–Hodge Curl"** (*UniProt*): Debunked as a **Kirchhoff 1D sequence continuity artifact**—in-degree ≈ out-degree along any 1D walk forces ~96–99% curl even in i.i.d. random sequences.
* **Two Candidate Asteroid Clusters** (*MPCORB*): **`(305697) 2009 BR149`** killed by 1-Myr `REBOUND` N-body divergence (two gross interlopers); **`(35055) 1984 RB`** killed by dynamical refereeing (unphysical `Δv = 101–257 m/s`, 5.7× background angular bias, 1 interloper).
* **Naive Free Infinite Divisibility Proof** (*OEIS*): Phase 2's argument ("positive free cumulants ⇒ free infinite divisibility") was refuted by an explicit counterexample in the same Fuss–Catalan family ($M_{5,1}$ has positive cumulants $k_1,\dots,k_{16} > 0$ yet Hankel determinant $H_3 = -36 < 0$), and replaced with a rigorous Stieltjes–Perron proof for `A000260`.
* **Autoimmune Thyroid ↔ Skin Cancer Antagonistic Axis** (*GWAS*): Statistically real (9/9 non-MHC loci), but explicitly downgraded from "novel discovery" after literature audit confirmed prior publication in FinnGen/UKB and checkpoint-inhibitor irAE studies.

---

## Methodology & Repository Layout

See [METHOD.md](METHOD.md) for the 3-phase swarm architecture (**Phase 1: Multi-Corpus Scout Swarm → Phase 2: Deep Mechanistic Mining & Symbolic Proofs → Phase 3: Independent Verification & Adversarial Red-Teaming**).

```text
science/
├── README.md                              # Master index of studies & verification status
├── METHOD.md                              # 3-phase autonomous discovery & red-team protocol
├── index.html                             # Static GitHub Pages lab showcase
├── swarm/                                 # Multi-agent orchestration scripts & phase summaries
└── studies/
    ├── 2026-12-mpcorb-young-families/     # MPCORB 1.375M asteroids + REBOUND N-body proof
    ├── 2026-12-oeis-free-cumulants/       # OEIS 403k sequences + SymPy/brute-force proofs
    ├── 2026-12-gwas-mtmr11-inversion/     # GWAS Catalog 1.21M associations
    ├── 2026-12-uniprot-cterm-threonine/   # UniProt Swiss-Prot 576k proteins
    ├── 2026-12-ctgov-causal-discovery/    # ClinicalTrials.gov 6,729 placebo RCTs
    └── 2026-12-fda-faers-forensics/       # FDA FAERS 21M+ live reports
```

### Related Standalone Tools
* [`chiefautism/sky-search`](https://github.com/chiefautism/sky-search) — Archival astronomy discovery & vetting toolkit
* [`chiefautism/skydex`](https://github.com/chiefautism/skydex) — Fast astronomical finding reporting
* [`chiefautism/fpexp`](https://github.com/chiefautism/fpexp) — Exact equivalence & zero-testing for `exp`/`log`/`softmax` expressions mod $p$

---

## Reproducibility

Raw bulk corpora (hundreds of megabytes each) are intentionally excluded from git. Every study includes standalone Python scripts under `scripts/` (or `reproduce.py`) that download the authoritative public corpus and reproduce all statistics, proofs, and figures from scratch.

```bash
python3 -m venv .venv && source .venv/bin/activate
pip install numpy scipy pandas scikit-learn sympy requests statsmodels networkx matplotlib rebound
```

## License

MIT — see [LICENSE](LICENSE).
