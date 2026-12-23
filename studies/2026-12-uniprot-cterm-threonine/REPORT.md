# Universal Single-Position (`-1`) C-Terminal Threonine Avoidance Across All Four Domains of Life (and Debunking of Protein Dipeptide Helmholtz–Hodge Curl)

**Corpus:** UniProtKB/Swiss-Prot Release 2026_04 (`576,073` curated proteins; `96,079` deduplicated full-length families across Archaea, Bacteria, Eukaryota, and Viruses)  
**Status:** `VERIFIED` (C-terminal `-1` Threonine cliff) / `DEBUNKED` (Helmholtz–Hodge curl)

---

## Verified Finding: Universal `-1` C-Terminal Threonine Cliff

Across 96,079 deduplicated full-length protein families (`A = 3,767`, `B = 23,438`, `E = 64,998`, `V = 3,876`), **Threonine (`T`) is the #1 most universally avoided C-terminal (`-1`) residue across all four domains of life** and the **only amino acid exhibiting a pan-domain single-position `-1` step-function cliff**:

| Domain | `T(-1)` O/E | `Z`-score | `T(-1) / T(-2)` Cliff | `S(-1)` O/E (Control) |
| :--- | :---: | :---: | :---: | :---: |
| **Archaea (A)** | `0.569` | `-6.01` | `0.669` | `1.023` |
| **Bacteria (B)** | `0.451` | `-20.53` | `0.478` | `1.216` |
| **Eukaryota (E)** | `0.694` | `-18.94` | `0.728` | `1.001` |
| **Viruses (V)** | `0.429` | `-9.00` | `0.455` | `1.029` |
| **Combined** | **`0.535`** | **`-27.24`** | **`0.582`** | **`1.068`** |

### Mechanistic Controls
1. **2×2 Chemical–Steric Factorial Contrast:** Neither a hydroxyl group alone (**Serine** `O/E = 1.068`, `m1/m2 = 0.953`) nor β-branching alone (**Valine** `0.861`, **Isoleucine** `0.857`, `m1/m2 ≈ 1.00`) produces universal `-1` avoidance—only their intersection (`Thr`'s rigid β-branched `-CH(OH)CH3` side chain) triggers the cliff strictly at `-1`, vanishing at `-2` (`0.923`).
2. **Secreted-Protein Control:** Secreted proteins (which exit the cytosol and bypass cytosolic C-degron E3 ligases and ClpXP/Lon proteases) show **equal or stronger** `T(-1)` depletion (`B = 0.239, Z = -10.68`; `E = 0.490, Z = -13.54`), implicating the universally conserved **ribosomal peptidyl transferase center (PTC)** during Class-I release-factor (`RF1`/`RF2`/`aRF1`/`eRF1`) GGQ-catalyzed peptidyl-tRNA hydrolysis.
3. **Robustness:** Holds across 14/15 taxonomic clades, all 4 length bins, low- and high-GC genomes, 18–20/20 penultimate (`-2`) residues, and after stripping all known C-terminal targeting/degron motifs (`KDEL`, `SKL`, `CAAX`, PDZ, Sortase, Gly-degrons).

---

## Explicitly Debunked Finding: Protein Dipeptide "99% Helmholtz–Hodge Curl"

Phase 1 initially flagged that Helmholtz–Hodge decomposition of the 20×20 skew-symmetric dipeptide asymmetry matrix yielded **97.5%–99.2% rotational curl** across all four domains of life. **Phase 2 completely debunked this as a mathematical artifact of Kirchhoff's current law on 1D walks:**
* Along any 1D sequence, in-degree equals out-degree at every amino acid vertex up to ±1 (`∑_j (N_ij − N_ji) ∈ {-1, 0, +1}`), which forces `99.998%` curl on raw `N_ij − N_ji` and `96.3%–97.7%` curl on `log2(N_ij / N_ji)` **even in purely random i.i.d. 1D sequences**.
* Biological excess curl over the Kirchhoff null drops to `Z = +0.44` to `+2.26`, and strong conserved 3-cycles collapse from 7 to **0** after removing Proline and Glycine.

---

## Files & Reproduction
* `scripts/phase2_uniprot_deep.py` — Full deduplication, 2×2 chemical contrast, clade/GC/secreted-protein stratification, and Kirchhoff Monte Carlo debunking.
* `results/phase2_uniprot_results.json` — Complete numerical outputs.
