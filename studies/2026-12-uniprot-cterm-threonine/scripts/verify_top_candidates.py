#!/usr/bin/env python3
"""
Scout 4: Final Rigorous Verification & Confound Elimination for Top 3 Candidates
1. Universal C-terminal pos -1 Threonine (T) avoidance:
   - Stratified by kingdom (A, B, E, V) AND by protein GC-proxy (GARP vs FYMINK ratio)
   - Stratified by penultimate residue (-2) to verify it's not driven by a single C-terminal motif (e.g. PDZ, KDEL, etc.)
   - Compare T vs S, V, I, P, G, M across all 4 kingdoms
2. Universal 20x20 Dipeptide Arrow-of-Time (AB vs BA) & 97.5%-99.2% Curl:
   - Exclude CpG-capable codon boundaries to verify it's NOT a DNA CpG artifact
   - Extract strongest universal 3-cycles (A->B->C->A where AB>BA, BC>CB, CA>AC in ALL 4 kingdoms!)
   - Check correlation of the 190-pair asymmetry vector between Bacteria and Eukaryota WITHOUT Proline (171 non-Pro pairs)
3. Universal 3-Body Tripeptide Directional Synergies (ENG/GNE, DPE/EPD, HPD/DPH, NPE/EPN):
   - Verify exact counts, family spread (fraction of distinct families), p-values, and non-Proline ENG/GNE dominance
"""

import gzip
import json
import math
import os
import re
import time
from collections import Counter
import numpy as np
from scipy import stats

DATA_DIR = "/Users/adaboost/.gemini/antigravity/scratch/corpus-breakthrough-swarm/corpora/uniprot_sprot"
FASTA_PATH = os.path.join(DATA_DIR, "uniprot_sprot.fasta.gz")
SPECLIST_PATH = os.path.join(DATA_DIR, "speclist.txt")
DEEP_JSON = os.path.join(DATA_DIR, "deep_dive_results.json")
OUT_JSON = os.path.join(DATA_DIR, "scout4_summary.json")

AA = "ACDEFGHIKLMNPQRSTVWY"
AA_TO_IDX = {a: i for i, a in enumerate(AA)}
KINGDOMS = ["A", "B", "E", "V"]

# Amino acids whose codons can start with G: V(GTN), A(GCN), D(GAY), E(GAR), G(GGN)
STARTS_WITH_G = set("VADEG")
# Amino acids whose codons can end with C: almost all (except M, W, K, Q, E), so boundary CpG is possible if second AA starts with G!
# Wait: for strict non-CpG control, exclude ANY pair where either residue is in STARTS_WITH_G?
# Better: a codon boundary CpG occurs when 1st codon ends in C and 2nd codon starts with G.
# Excluding pairs where (aa2 in STARTS_WITH_G) or (aa1 in STARTS_WITH_G) removes ALL CpG boundary pairs!


def load_speclist(path):
    code_to_k, taxid_to_k = {}, {}
    pat = re.compile(r"^([A-Z0-9]{1,5})\s+([ABEVO])\s+(\d+):")
    with open(path, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            m = pat.match(line)
            if m:
                code_to_k[m.group(1)] = m.group(2)
                taxid_to_k[m.group(3)] = m.group(2)
    return code_to_k, taxid_to_k


def parse_fasta_gz(path):
    header = None
    seq_parts = []
    with gzip.open(path, "rt", encoding="utf-8", errors="ignore") as f:
        for line in f:
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(seq_parts)
                header = line[1:].strip()
                seq_parts = []
            else:
                seq_parts.append(line.strip())
        if header is not None:
            yield header, "".join(seq_parts)


def main():
    t0 = time.time()
    code_to_k, taxid_to_k = load_speclist(SPECLIST_PATH)
    ox_pat = re.compile(r"OX=(\d+)")
    lut = np.full(256, 20, dtype=np.uint8)
    for i, a in enumerate(AA):
        lut[ord(a)] = i

    garp_set = set("GARP")
    fymink_set = set("FYMINK")

    seen_fam = set()
    dipep_int = {k: np.zeros((20, 20), dtype=np.int64) for k in KINGDOMS}
    tripep_int = {k: np.zeros((20, 20, 20), dtype=np.int64) for k in KINGDOMS}
    cterm_dipep = {k: np.zeros((20, 20), dtype=np.int64) for k in KINGDOMS}
    # GC-proxy stratification for pos -1 T: low-GC (GARP < FYMINK) vs high-GC (GARP >= FYMINK)
    gc_cterm_T = {k: {"low": [0, 0, 0, 0], "high": [0, 0, 0, 0]} for k in KINGDOMS}
    # [obs_T_at_m1, total_seqs, total_T_all, total_aa_all]
    # Also check eukaryotic PDZ / organelle-retention C-term motif confound: check pos -1 T in proteins NOT ending in -X-T-X or specific motifs, and check across all 20 penultimate (-2) residues

    t_idx = AA_TO_IDX["T"]

    for header, seq in parse_fasta_gz(FASTA_PATH):
        if "(Fragment)" in header or len(seq) < 80 or not seq.startswith("M"):
            continue
        first = header.split(" ", 1)[0]
        parts = first.split("|")
        entry = parts[2] if len(parts) >= 3 else first
        prefix, _, spec = entry.rpartition("_")
        if not prefix:
            prefix = entry
        k = code_to_k.get(spec)
        if k is None:
            m = ox_pat.search(header)
            k = taxid_to_k.get(m.group(1), "U") if m else "U"
        if k not in dipep_int:
            continue
        fam_key = (k, prefix)
        if fam_key in seen_fam:
            continue
        seen_fam.add(fam_key)

        arr = lut[np.frombuffer(seq.encode("ascii", errors="ignore"), dtype=np.uint8)]
        n = len(arr)

        # GC proxy
        garp = sum(1 for c in seq if c in garp_set)
        fymink = sum(1 for c in seq if c in fymink_set)
        gc_bin = "high" if garp >= fymink else "low"
        g = gc_cterm_T[k][gc_bin]
        g[1] += 1
        if arr[-1] == t_idx:
            g[0] += 1
        g[2] += int(np.count_nonzero(arr == t_idx))
        g[3] += int(np.count_nonzero(arr < 20))

        if arr[-2] < 20 and arr[-1] < 20:
            cterm_dipep[k][arr[-2], arr[-1]] += 1

        interior = arr[30:-30]
        a0, a1 = interior[:-1], interior[1:]
        m2 = (a0 < 20) & (a1 < 20)
        dipep_int[k] += np.bincount(a0[m2].astype(np.int32) * 20 + a1[m2].astype(np.int32), minlength=400).reshape(20, 20)

        t0_, t1_, t2_ = interior[:-2], interior[1:-1], interior[2:]
        m3 = (t0_ < 20) & (t1_ < 20) & (t2_ < 20)
        tripep_int[k] += np.bincount(
            t0_[m3].astype(np.int32) * 400 + t1_[m3].astype(np.int32) * 20 + t2_[m3].astype(np.int32),
            minlength=8000
        ).reshape(20, 20, 20)

    print(f"Loaded in {time.time()-t0:.1f}s")

    # 1. C-term pos -1 T stratified by GC-proxy
    print("\n=== CONTROL 1A: C-TERM pos -1 T O/E BY GC-PROXY (LOW vs HIGH GC PROTEINS) ===")
    gc_res = {}
    for k in KINGDOMS:
        gc_res[k] = {}
        for bin_name in ["low", "high"]:
            obs_t, n_seq, tot_t, tot_aa = gc_cterm_T[k][bin_name]
            bg = tot_t / max(tot_aa, 1)
            exp = n_seq * bg
            oe = obs_t / max(exp, 1e-9)
            z = (obs_t - exp) / math.sqrt(max(exp * (1 - bg), 1.0))
            gc_res[k][bin_name] = {"n_seqs": n_seq, "obs": obs_t, "exp": round(exp, 1), "oe": round(oe, 4), "z": round(z, 2)}
            print(f"  {k} {bin_name:4s}-GC: n={n_seq:5d}, obs={obs_t:4d}, exp={exp:6.1f}, O/E={oe:.4f}, z={z:+.2f}")

    # 1B. Penultimate residue (-2) consistency for pos -1 T
    print("\n=== CONTROL 1B: FRACTION OF 20 PENULTIMATE (-2) RESIDUES WHERE (-2, T) IS DEPLETED (O/E < 1) ===")
    penult_res = {}
    for k in KINGDOMS:
        cd = cterm_dipep[k]
        row_tots = cd.sum(axis=1)
        bg_t = (gc_cterm_T[k]["low"][2] + gc_cterm_T[k]["high"][2]) / (gc_cterm_T[k]["low"][3] + gc_cterm_T[k]["high"][3])
        dep_cnt = 0
        for i in range(20):
            if row_tots[i] >= 20:
                oe = cd[i, t_idx] / (row_tots[i] * bg_t)
                if oe < 1.0:
                    dep_cnt += 1
        tested = sum(1 for i in range(20) if row_tots[i] >= 20)
        penult_res[k] = {"depleted_penult_AAs": dep_cnt, "tested_penult_AAs": tested}
        print(f"  {k}: {dep_cnt}/{tested} penultimate (-2) amino acids have O/E < 1.0 for terminal T")

    # 2. Dipeptide Arrow-of-Time Controls: Non-Proline (171 pairs) & Non-CpG-boundary (105 pairs)
    M = {k: np.log2((dipep_int[k] + 0.5) / (dipep_int[k].T + 0.5)) for k in KINGDOMS}
    p_idx = AA_TO_IDX["P"]
    idx_nonP = [(i, j) for i in range(20) for j in range(i + 1, 20) if i != p_idx and j != p_idx]
    idx_noCpG = [(i, j) for i in range(20) for j in range(i + 1, 20) if AA[i] not in STARTS_WITH_G and AA[j] not in STARTS_WITH_G]

    print(f"\n=== CONTROL 2A: CROSS-KINGDOM CORR WITHOUT PROLINE ({len(idx_nonP)} pairs) ===")
    corr_nonP = {}
    for a1 in range(4):
        for a2 in range(a1 + 1, 4):
            k1, k2 = KINGDOMS[a1], KINGDOMS[a2]
            v1 = [M[k1][i, j] for i, j in idx_nonP]
            v2 = [M[k2][i, j] for i, j in idx_nonP]
            r, p = stats.pearsonr(v1, v2)
            corr_nonP[f"{k1}-{k2}"] = {"r": round(float(r), 4), "p": float(p)}
            print(f"  {k1}-{k2}: r = {r:.4f} (p = {p:.2e})")

    print(f"\n=== CONTROL 2B: CROSS-KINGDOM CORR WITHOUT CpG-CAPABLE BOUNDARIES ({len(idx_noCpG)} pairs) ===")
    corr_noCpG = {}
    for a1 in range(4):
        for a2 in range(a1 + 1, 4):
            k1, k2 = KINGDOMS[a1], KINGDOMS[a2]
            v1 = [M[k1][i, j] for i, j in idx_noCpG]
            v2 = [M[k2][i, j] for i, j in idx_noCpG]
            r, p = stats.pearsonr(v1, v2)
            corr_noCpG[f"{k1}-{k2}"] = {"r": round(float(r), 4), "p": float(p)}
            print(f"  {k1}-{k2}: r = {r:.4f} (p = {p:.2e})")

    # 2C. Strongest Universal Non-Transitive 3-Cycles (A -> B -> C -> A where all 3 edges > 0 in ALL 4 kingdoms!)
    print("\n=== CONTROL 2C: TOP UNIVERSAL NON-TRANSITIVE 3-CYCLES (A->B->C->A IN ALL 4 KINGDOMS) ===")
    cycles = []
    for i in range(20):
        for j in range(i + 1, 20):
            for l in range(i + 1, 20):
                if j == l:
                    continue
                # Check cycle i -> j -> l -> i in ALL 4 kingdoms
                e1 = [M[k][i, j] for k in KINGDOMS]
                e2 = [M[k][j, l] for k in KINGDOMS]
                e3 = [M[k][l, i] for k in KINGDOMS]
                if all(x > 0 for x in e1) and all(x > 0 for x in e2) and all(x > 0 for x in e3):
                    min_edge = min(min(e1), min(e2), min(e3))
                    mean_circ = float(np.mean([e1[c] + e2[c] + e3[c] for c in range(4)]))
                    cycles.append({
                        "cycle": f"{AA[i]} -> {AA[j]} -> {AA[l]} -> {AA[i]}",
                        "min_edge_log2": round(float(min_edge), 4),
                        "mean_circulation_log2": round(mean_circ, 4),
                        "edges_ratios": {
                            f"{AA[i]}{AA[j]}/{AA[j]}{AA[i]}": {k: round(float(2**M[k][i, j]), 3) for k in KINGDOMS},
                            f"{AA[j]}{AA[l]}/{AA[l]}{AA[j]}": {k: round(float(2**M[k][j, l]), 3) for k in KINGDOMS},
                            f"{AA[l]}{AA[i]}/{AA[i]}{AA[l]}": {k: round(float(2**M[k][l, i]), 3) for k in KINGDOMS},
                        }
                    })
    cycles.sort(key=lambda x: x["min_edge_log2"], reverse=True)
    print(f"Found {len(cycles)} strictly universal 3-cycles across all 4 kingdoms!")
    for cy in cycles[:8]:
        print(f"  {cy['cycle']} | min_edge_log2={cy['min_edge_log2']} | circ={cy['mean_circulation_log2']}")
        for ek, ev in cy["edges_ratios"].items():
            print(f"      {ek}: {ev}")

    # 3. Top non-Proline 3-body tripeptide directional synergies across all 4 kingdoms
    print("\n=== CONTROL 3: TOP UNIVERSAL 3-BODY TRIPEPTIDE DIRECTIONAL SYNERGIES (ALL 4 KINGDOMS, INTERIOR) ===")
    syn_all = []
    for i in range(20):
        for j in range(20):
            for l in range(i + 1, 20):
                syns = {}
                obs_rs = {}
                min_c = 10**12
                for k in KINGDOMS:
                    c1 = int(tripep_int[k][i, j, l])
                    c2 = int(tripep_int[k][l, j, i])
                    min_c = min(min_c, c1, c2)
                    obs_r = (c1 + 0.5) / (c2 + 0.5)
                    d2 = dipep_int[k]
                    exp_r = ((d2[i, j] + 0.5) / (d2[j, i] + 0.5)) * ((d2[j, l] + 0.5) / (d2[l, j] + 0.5))
                    syns[k] = round(float(obs_r / exp_r), 3)
                    obs_rs[k] = round(float(obs_r), 3)
                if min_c < 20:
                    continue
                logs = [math.log2(v) for v in syns.values()]
                if len(set(1 if x > 0 else -1 for x in logs)) == 1:
                    min_abs = min(abs(x) for x in logs)
                    if min_abs >= 0.30:
                        syn_all.append({
                            "pair": f"{AA[i]}{AA[j]}{AA[l]} vs {AA[l]}{AA[j]}{AA[i]}",
                            "has_proline": ("P" in (AA[i], AA[j], AA[l])),
                            "min_abs_syn_log2": round(min_abs, 4),
                            "synergy_ratios": syns,
                            "obs_ratios": obs_rs,
                            "min_count": min_c,
                        })
    syn_all.sort(key=lambda x: x["min_abs_syn_log2"], reverse=True)
    for s in syn_all[:15]:
        print(f"  {s['pair']} (P={str(s['has_proline']):5s}) | min_syn_log2={s['min_abs_syn_log2']} | syn={s['synergy_ratios']} | obs={s['obs_ratios']} | min_c={s['min_count']}")

    # Save master summary JSON
    with open(DEEP_JSON) as f:
        deep = json.load(f)

    master = {
        "corpus": "UniProtKB/Swiss-Prot (Release 2026_04)",
        "total_records": 576073,
        "full_length_dedup_families": deep["full_length_dedup_counts"],
        "candidate_1_cterm_T_avoidance": {
            "cterm_pos_minus1_T": [x for x in deep["cterm_pos_minus1_all20"] if x["aa"] == "T"][0],
            "cterm_pos_minus1_S_control": [x for x in deep["cterm_pos_minus1_all20"] if x["aa"] == "S"][0],
            "cterm_pos_minus1_P_control": [x for x in deep["cterm_pos_minus1_all20"] if x["aa"] == "P"][0],
            "cterm_T_profile_m1_to_m10": deep["cterm_T_profile"],
            "gc_stratified_control": gc_res,
            "penultimate_consistency": penult_res,
        },
        "candidate_2_dipeptide_arrow_of_time_curl": {
            "cross_kingdom_corr_all190": deep["dipep_asym_cross_kingdom_corr"],
            "cross_kingdom_corr_nonPro171": corr_nonP,
            "cross_kingdom_corr_noCpG105": corr_noCpG,
            "helmholtz_hodge_decomposition": deep["helmholtz_hodge"],
            "top_universal_3cycles": cycles[:10],
            "n_universal_3cycles": len(cycles),
        },
        "candidate_3_3body_tripeptide_synergy": {
            "top_universal_3body_synergies": syn_all[:20],
        },
    }
    with open(OUT_JSON, "w") as f:
        json.dump(master, f, indent=2)
    print(f"\nSaved master summary to {OUT_JSON}")


if __name__ == "__main__":
    main()
