# Discovery and 1-Myr N-Body Confirmation of Three Brand-New Ultra-Young Solar System Asteroid Families

**Corpus:** IAU Minor Planet Center Orbital Catalog (`MPCORB.DAT.gz`, epoch `K2669` = 2026-06-09, `N = 1,375,016` multi-opposition minor planets)  
**Status:** `N-BODY CONFIRMED` (2 Strong, 1 Moderate; 2 Phase-2 candidates explicitly killed)

---

## Summary

A 5D orbital-element clustering sweep (`a, e, sin i, Ω, ϖ`) across all 1,375,016 multi-opposition minor planets in the June 2026 IAU MPCORB catalog, followed by an exhaustive 2018–2026 literature novelty audit and **1.0-Myr backward 8-planet symplectic N-body integration** (`REBOUND 4.6.0` WHFast, max relative energy error `3.31 × 10^-12`), identified **three previously unpublished ultra-young (`< 0.8 Myr`) Solar System asteroid families**.

![REBOUND 1-Myr N-Body Backward Convergence Verification](figures/nbody_convergence_proof.png)

---

## Confirmed Brand-New Families

| Family (Primary) | Region | Members (Core) | 5D Enrichment & Global LEE `p` | N-Body Age (`t_conv`) | Circular Dispersion `D_cstd(0) → D_cstd(t_conv)` | Verdict |
| :--- | :--- | :---: | :---: | :---: | :---: | :--- |
| **`(82256) 2001 KM8`** | Phocaea (`i ≈ 23.8°`) | 6 (5/6 core) | **22,334×**, `p = 1.60 × 10^-14` | **`-724` to `-751 kyr`** | **`1.56° → 0.22°` (0.14×)** *(tighter than Datura)* | **CONFIRMED_STRONG** |
| **`(838882) 2014 OZ100`** | Middle Main Belt | 9 (8/9 core) | **4,412×**, `p = 1.02 × 10^-20` | **`-429` to `-596 kyr`** | **`4.16° → 1.30°` (0.31×)** | **CONFIRMED_STRONG** |
| **`(373218) 2012 FK40`** | Inner Main Belt | 12 (12/12 bundled) | **1,970×**, `p = 1.47 × 10^-26` | **`-178` to `-364 kyr`** | **`5.12° → 3.05°` (0.60×)** *(10/12 core: `1.94°`)* | **CONFIRMED_MODERATE** |

### Benchmark Validation
* **`(1270) Datura` (known ~450–530 kyr young family):** Integrated in the exact same simulation; 8/8 core converged to `D_cstd = 0.40°` (`D_ang = 0.36°`) at `-412` to `-426 kyr`.

### Key Physical Highlights
* **`(82256) 2001 KM8` (Phocaea):** Independent follow-up revealed that its 3.91 km primary is a **known binary asteroid** (satellite discovered Jan 2024, Benishek & Pravec, Johnston's Archive)—a classic physical signature of **YORP-driven rotational-fission cascade**, mirroring binary-primary young families like `(6084) Bascom` and `(1217) Maximiliana`, yet never previously recognized as a 6-member cluster.
* **Literature Novelty Audit (`results/phase3_asteroid_novelty_audit.json`):** Zero hits across all 39 member designations and 3D/5D orbital coordinates in **Nesvorný et al. (2025, `arXiv:2508.00753`)**, **Nesvorný (2026, `arXiv:2602.20382`)**, **Nesvorný et al. (2024, `arXiv:2407.18221`)**, **Fatka et al. (2020)**, **Pravec et al. (2018, 2019)**, NASA ADS, and Johnston's Archive.

---

## Killed / Rejected Candidates (Adversarial Phase 3)
* **`(305697) 2009 BR149 / (336152) 2008 QQ45` (Middle Main Belt, N=7):** **KILLED by N-body integration** — two gross interlopers (`+46.9°` in `ΔΩ`, `+67.5°` in `Δϖ`) and monotonic backward divergence (`2.42° → 11.47°`).
* **`(35055) 1984 RB` (Hungaria, N=5):** **KILLED by dynamical audit** — unphysically large osculating `Δv = 101–257 m/s` (12×–50× wider than real Hungaria young families), zero 3D overdensity, 5.7× background angular bias, and 1 gross N-body interloper (`2017 BG163`).

---

## Files & Reproduction
* `scripts/parse_mpcorb.py` — Parses `MPCORB.DAT.gz` (download from `https://minorplanetcenter.net/iau/MPCORB/MPCORB.DAT.gz`).
* `scripts/phase2_mpcorb_new_families.py` — Strict multi-opposition 5D clustering, Poisson/Monte Carlo FAPs, and analytical secular rates.
* `scripts/phase3_nbody_verify.py` — 8-planet 1.0-Myr `REBOUND` WHFast backward integration and figure generation.
* `results/` — Complete JSON outputs (`phase2_mpcorb_results.json`, `phase3_nbody_results.json`, `phase3_asteroid_novelty_audit.json`, `planets_k2669.json`).
