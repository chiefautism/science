# `MTMR11` p.Met159Val (`rs11205303`, 1q21.2): A Unique Multi-Ancestry Allometric and Fibro-Calcific Inversion Hub in the NHGRI-EBI GWAS Catalog

**Corpus:** NHGRI-EBI GWAS Catalog v1.0.2 Full Ontology-Annotated Release (`1,213,683` SNP–trait associations across `76,808` studies)  
**Status:** `REPLICATED` (multi-biobank / multi-ancestry; Phase 1 autoimmune–skin-cancer candidate explicitly downgraded as prior art)

---

## Summary

Mining all 1,213,683 associations in the NHGRI-EBI GWAS Catalog (excluding MHC/HLA and auditing for strand flips and catalog curation bugs) revealed that the non-palindromic missense variant **`rs11205303-C` (`MTMR11` p.Met159Val, chr1:149,934,520)** is the **sole exact genome-wide significant SNP in the entire catalog** exhibiting a unanimous 10-trait fibro-calcific and allometric inversion across independent European, East Asian, and multi-ancestry biobanks (Small 2025, Kany 2025, Skuladottir 2022, Verma 2024 MVP, Kou 2019 BioBank Japan, Michailidou 2017 BCAC, Sieh 2020, Pirruccello 2022):

* **Risk / Increasing (`rs11205303-C`):**
  * Body height (`p = 2.0 × 10^-305`)
  * Body fat percentage (`p = 3.2 × 10^-35`)
  * **Calcific aortic valve stenosis** (`p = 7.0 × 10^-21`, OR `1.05–1.06`)
  * **Breast carcinoma** (`p = 1.0 × 10^-14`) — *paradoxically opposing lower mammographic density*
  * **Adolescent idiopathic scoliosis** (`p = 2.0 × 10^-10`, OR `1.17` in East Asians)
* **Protective / Decreasing (`rs11205303-C`):**
  * **Carpal tunnel syndrome** (`p = 7.0 × 10^-21`, OR `0.934`)
  * **Mammographic dense stroma** (`p = 7.0 × 10^-20`)
  * **Pulmonary artery root diameter** (`p = 4.0 × 10^-16`)
  * **Lumbar / spinal stenosis** (`p = 1.0 × 10^-15` / `7.0 × 10^-13`)
  * **Open-angle glaucoma** (`p = 6.0 × 10^-13`)
  * **Appendicular lean mass** (`p = 3.2 × 10^-10`)

### Breaking the Genome-Wide Allometric Scaling Law
Across 238 independent 1 Mb height loci in the GWAS Catalog, **233/238 (97.9%, binomial `p = 2.82 × 10^-62`)** increase appendicular lean mass alongside height. `rs11205303-C` is one of only **5/238 (2.1%)** extreme outliers that increases height while *decreasing* lean mass and pulmonary artery diameter, and simultaneously **inverts the clinical ATTR-amyloidosis comorbidity triad** (aortic stenosis vs carpal tunnel & lumbar spinal stenosis).

---

## Killed / Downgraded Claims & Curation Bugs Found
* **Autoimmune Thyroid ↔ Skin Cancer 9/9 Antagonistic Axis:** Statistically genuine (9/9 independent non-MHC loci, enriched in cutaneous vs non-skin solid tumors, Fisher `p = 6.97 × 10^-3`), but **downgraded from novel discovery** after literature audit confirmed prior publication in FinnGen/UKB hypothyroidism GWAS and checkpoint-inhibitor irAE studies (Khan et al. 2021; Groha et al. 2022).
* **GWAS Catalog Curation Artifact Detected:** Identified and excluded an allele-flip error in Visconti et al. 2018 (`GCST005896`) affecting 6/6 SNPs relative to Liyanage et al. 2019 (`GCST008870`).

---

## Files & Reproduction
* `scripts/phase2_gwas_deep.py` — Full strand-verified audit, 238-locus allometric scaling test, and cross-disease pleiotropy matrix.
* `results/phase2_gwas_results.json` — Complete summary tables and SNP-level replication records.
