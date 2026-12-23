# science

Autonomous agent swarms mining massive public datasets for new, verifiable discoveries.

Every project runs through the same loop: **mine the full dataset → prove or simulate it independently → try to break it**. Ideas that fail the red-team stay logged as debunked.

---

### Physics
* **[Cometary Meteoroid Thermal Kinetics & Two New Southern Showers](physics/gmn-meteoroid-kinetics/)** — `SIMULATION CONFIRMED`  
  Scanned 3.84M optical meteoroids (Global Meteor Network, 2018–2026). Proved an orbital-period shift in the perihelion thermal-hardening cliff $q_{\mathrm{crit}}(a)$ across pure retrograde & shower-purged cometary orbits ($\Delta\chi^2 = 235.7, >15\sigma$; $E_a \approx 126\text{–}134\text{ kJ/mol}$ via coupled Arrhenius + Hawkes–Jones ablation ODE, plus 84× quenching of $>115\text{ km}$ onset, $p = 7.5 \times 10^{-107}$) and uncovered **2 unpublished Southern Hemisphere meteor showers** confirmed coherent over 10 kyr in 8-planet `REBOUND` N-body simulations.

### Astronomy
* **[New Young Asteroid Families](astronomy/mpcorb-young-families/)** — `N-BODY CONFIRMED`  
  Scanned 1.375M asteroids (IAU MPCORB) and found **3 unpublished young families** (`< 0.8 Myr`). Verified with 1-million-year backward 8-planet N-body simulations (`REBOUND`). Highlight: `(82256) 2001 KM8`, a binary asteroid whose family pinches tighter than Datura.

### Mathematics
* **[New OEIS Free-Cumulant Theorems](mathematics/oeis-free-cumulants/)** — `PROVED`  
  Scanned 403k sequences (OEIS) and proved two new theorems from first principles:
  1. Solved Philippe Leroux's 2005 open problem (`A113207` counts connected non-crossing antichain covers).
  2. Proved Tutte's 3-connected triangulations (`A000260`) are linked to 1342-avoiding permutations (`A022558`) and follow a compound free Poisson law.
  3. Found an exact cubic formula matching all 21 known terms of 2026 sequence `A393920` *(conjecture)*.

### Genetics
* **[`MTMR11` Systemic Inversion Hub](genetics/gwas-mtmr11-inversion/)** — `REPLICATED`  
  Scanned 1.21M genetic associations (GWAS Catalog). One missense variant (`rs11205303`) flips 10 traits in opposite directions—raising height, aortic stenosis, and breast cancer while protecting against carpal tunnel, spinal stenosis, glaucoma, and dense breast stroma.

### Biology
* **[Universal C-Terminal Threonine Avoidance](biology/uniprot-cterm-threonine/)** — `VERIFIED`  
  Scanned 576k curated proteins (UniProt). Threonine is sharply avoided at the final (`-1`) position across Archaea, Bacteria, Eukaryota, and Viruses (`Z = -27.2`), even in secreted proteins—pointing to a universal ribosomal termination constraint.

### Medicine
* **[ClinicalTrials.gov Causal Mining](medicine/ctgov-causal-discovery/)** — `VERIFIED`  
  Mined 6,729 placebo-controlled trials: PI3K/AKT/mTORC1 hot-flush suppression (`p = 9.8 × 10^-13`) and GLP-1R vs SGLT2i bacterial skin-infection dissociation (`p = 4.4 × 10^-7`).
* **[FDA FAERS Forensics](medicine/fda-faers-forensics/)** — `VERIFIED`  
  Audited 21M+ live FDA adverse-event reports, uncovering undocumented openFDA bugs, E2B report cloning loops, and coding distortions.

---

### What We Killed (Red-Team Log)
* **311,667 "Hyperbolic / Interstellar" Meteors** (*Physics*) — Velocity-error tail; 27.7% of strict $5\sigma$ survivors belong to known bound showers (`0/3.84M` survive ultra-strict 6-station cuts).
* **7 Pilot Showers & Candidate `A3`** (*Physics*) — Killed as drifted wings of known IAU MDC showers (`NOO`, `HYD`, `SLY`, `EHY`, `AAN #110`) and diffuse Apex background.
* **Unified Asteroidal+Cometary Arrhenius Curve & Kirkwood Gaps** (*Physics*) — Asteroidal baseline mismatch ($K_B \approx 7.61$ vs $7.07$) and flat MMR ratios (`1.00–1.04×`).
* **Protein "99% Curl"** (*Biology*) — Debunked as a Kirchhoff 1D walk artifact.
* **2 Asteroid Clusters** (*Astronomy*) — `(305697)` diverged in N-body simulation; `(35055)` failed dynamical velocity checks.
* **Naive Free-ID Proof** (*Mathematics*) — Refuted by counterexample `M_{5,1}` and replaced with a rigorous Stieltjes–Perron proof.
* **Thyroid–Skin Cancer GWAS Link** (*Genetics*) — Real signal, but already published.

---

*Web view: [chiefautism.github.io/science](https://chiefautism.github.io/science/) · License: [MIT](LICENSE)*
