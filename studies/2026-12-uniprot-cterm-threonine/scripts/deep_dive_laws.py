#!/usr/bin/env python3
"""
Scout 4: Deep-Dive & Confound-Elimination Tests for Top UniProt Swiss-Prot Candidates
1. C-terminal position -1..-5 universal amino acid laws (excluding fragments, checking stop-codon/taxonomic/dipeptide effects)
2. Universal 20x20 Dipeptide Arrow-of-Time (AB vs BA) across all 4 kingdoms:
   - Cross-kingdom correlation of all 190 pairs
   - Helmholtz-Hodge decomposition (gradient/potential vs curl/cyclic component)
   - Interior-only [30:-30], non-fragment, non-repeat control
   - Tripeptide 3-body directional asymmetry beyond dipeptide product
3. X-Y-X Palindromic Tripeptide Markov-1 enrichment: full vs strictly isolated (non-repeat) control
4. Exact Net Charge = 0 & Even/Odd parity check
"""

import gzip
import json
import math
import os
import re
import time
from collections import Counter, defaultdict
import numpy as np
from scipy import stats

DATA_DIR = "/Users/adaboost/.gemini/antigravity/scratch/corpus-breakthrough-swarm/corpora/uniprot_sprot"
FASTA_PATH = os.path.join(DATA_DIR, "uniprot_sprot.fasta.gz")
SPECLIST_PATH = os.path.join(DATA_DIR, "speclist.txt")
OUT_JSON = os.path.join(DATA_DIR, "deep_dive_results.json")

AA = "ACDEFGHIKLMNPQRSTVWY"
AA_TO_IDX = {a: i for i, a in enumerate(AA)}
KINGDOMS = ["A", "B", "E", "V"]


def load_speclist(path):
    code_to_k = {}
    taxid_to_k = {}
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

    charge_lut = np.zeros(21, dtype=np.int8)
    charge_lut[AA_TO_IDX["K"]] = 1
    charge_lut[AA_TO_IDX["R"]] = 1
    charge_lut[AA_TO_IDX["D"]] = -1
    charge_lut[AA_TO_IDX["E"]] = -1

    seen_families = set()
    # We use strictly FULL-LENGTH (starts with M, no "(Fragment)" in header), family-deduplicated proteins
    data = {}
    for k in KINGDOMS:
        data[k] = {
            "n_seqs": 0,
            "aa_all": np.zeros(20, dtype=np.int64),
            "aa_int": np.zeros(20, dtype=np.int64),       # interior [30:-30]
            "dipep_int": np.zeros((20, 20), dtype=np.int64),
            "tripep_int": np.zeros((20, 20, 20), dtype=np.int64),
            "tripep_iso": np.zeros((20, 20, 20), dtype=np.int64),  # strictly isolated non-repeat
            "dipep_iso": np.zeros((20, 20), dtype=np.int64),
            "cterm_pos": np.zeros((10, 20), dtype=np.int64),       # -1 .. -10
            "cterm_dipep": np.zeros((20, 20), dtype=np.int64),     # (-2, -1)
            "nterm_pos": np.zeros((10, 20), dtype=np.int64),       # +1 .. +10
            "net_charge": np.zeros(41, dtype=np.int64),            # -20 .. +20
            "charged_parity": np.zeros(2, dtype=np.int64),         # even vs odd (K+R+D+E)
        }

    # Also track how many distinct families contain EP vs PE, CP vs PC, etc.
    fam_motif_counts = {k: Counter() for k in KINGDOMS}
    target_motifs = ["EP", "PE", "CP", "PC", "HP", "PH", "PW", "WP", "EN", "NE",
                     "EPH", "HPE", "EPN", "NPE", "DPE", "EPD", "ENG", "GNE", "DPP", "PPD"]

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
        if k not in data:
            continue

        fam_key = (k, prefix)
        if fam_key in seen_families:
            continue
        seen_families.add(fam_key)

        arr = lut[np.frombuffer(seq.encode("ascii", errors="ignore"), dtype=np.uint8)]
        n = len(arr)
        b = data[k]
        b["n_seqs"] += 1

        valid = arr < 20
        b["aa_all"] += np.bincount(arr[valid], minlength=20)

        # C-term (-1..-10) and N-term (+1..+10)
        for p in range(10):
            ca = arr[n - 1 - p]
            if ca < 20:
                b["cterm_pos"][p, ca] += 1
            na = arr[p]
            if na < 20:
                b["nterm_pos"][p, na] += 1
        if arr[n - 2] < 20 and arr[n - 1] < 20:
            b["cterm_dipep"][arr[n - 2], arr[n - 1]] += 1

        # Net charge & parity
        ch = charge_lut[arr]
        net_ch = int(ch.sum())
        if -20 <= net_ch <= 20:
            b["net_charge"][net_ch + 20] += 1
        n_charged = int(np.count_nonzero(ch))
        b["charged_parity"][n_charged % 2] += 1

        # Interior [30:-30]
        interior = arr[30:-30]
        ni = len(interior)
        vi = interior < 20
        b["aa_int"] += np.bincount(interior[vi], minlength=20)

        a0, a1 = interior[:-1], interior[1:]
        m2 = (a0 < 20) & (a1 < 20)
        b["dipep_int"] += np.bincount(a0[m2].astype(np.int32) * 20 + a1[m2].astype(np.int32), minlength=400).reshape(20, 20)

        if ni >= 3:
            t0_, t1_, t2_ = interior[:-2], interior[1:-1], interior[2:]
            m3 = (t0_ < 20) & (t1_ < 20) & (t2_ < 20)
            b["tripep_int"] += np.bincount(
                t0_[m3].astype(np.int32) * 400 + t1_[m3].astype(np.int32) * 20 + t2_[m3].astype(np.int32),
                minlength=8000
            ).reshape(20, 20, 20)

        # Strictly non-repetitive interior: exclude any position within 4 aa of a homopolymer (XX) or dipeptide repeat (XYXY)
        if ni >= 10:
            # Mark repetitive positions
            rep = np.zeros(ni, dtype=bool)
            # Same residue at lag 1 or lag 2 repeated (i.e. a[i]==a[i+2] and a[i+1]==a[i+3])
            same1 = interior[:-1] == interior[1:]
            rep[:-1] |= same1
            rep[1:] |= same1
            same2_pair = (interior[:-3] == interior[2:-1]) & (interior[1:-2] == interior[3:])
            rep[:-3] |= same2_pair
            rep[1:-2] |= same2_pair
            rep[2:-1] |= same2_pair
            rep[3:] |= same2_pair
            # Also exclude if 3 of 5 residues in a 5-mer are identical (low complexity)
            # Fast check: check a[i]==a[i+2] and a[i]==a[i+4]
            same22 = (interior[:-4] == interior[2:-2]) & (interior[2:-2] == interior[4:])
            rep[:-4] |= same22
            rep[2:-2] |= same22
            rep[4:] |= same22

            clean = ~rep
            c2 = clean[:-1] & clean[1:] & (interior[:-1] < 20) & (interior[1:] < 20)
            b["dipep_iso"] += np.bincount(
                interior[:-1][c2].astype(np.int32) * 20 + interior[1:][c2].astype(np.int32),
                minlength=400
            ).reshape(20, 20)

            c3 = clean[:-2] & clean[1:-1] & clean[2:] & (interior[:-2] < 20) & (interior[1:-1] < 20) & (interior[2:] < 20)
            b["tripep_iso"] += np.bincount(
                interior[:-2][c3].astype(np.int32) * 400 + interior[1:-1][c3].astype(np.int32) * 20 + interior[2:][c3].astype(np.int32),
                minlength=8000
            ).reshape(20, 20, 20)

        # Family-level presence count for target motifs in interior string
        int_str = seq[30:-30]
        for mot in target_motifs:
            if mot in int_str:
                fam_motif_counts[k][mot] += 1

    print(f"Processed full-length dedup families in {time.time()-t0:.1f}s:")
    for k in KINGDOMS:
        print(f"  {k}: {data[k]['n_seqs']:,} families")

    results = {"full_length_dedup_counts": {k: int(data[k]["n_seqs"]) for k in KINGDOMS}}

    # === 1. C-TERMINAL POSITION -1 FULL TABLE (ALL 20 AAs) ===
    print("\n=== 1. C-TERMINAL POSITION -1 O/E ACROSS ALL 4 KINGDOMS (FULL-LENGTH DEDUP) ===")
    cterm1_table = []
    for i, aa in enumerate(AA):
        oes = {}
        zs = {}
        for k in KINGDOMS:
            bg = data[k]["aa_all"][i] / data[k]["aa_all"].sum()
            tot = data[k]["cterm_pos"][0].sum()
            obs = data[k]["cterm_pos"][0, i]
            exp = tot * bg
            oes[k] = round(float(obs / max(exp, 1e-9)), 4)
            zs[k] = round(float((obs - exp) / math.sqrt(max(exp * (1 - bg), 1.0))), 2)
        mean_oe = float(np.mean(list(oes.values())))
        cterm1_table.append({"aa": aa, "mean_oe": round(mean_oe, 4), "oes": oes, "zs": zs})
    cterm1_table.sort(key=lambda x: x["mean_oe"])
    results["cterm_pos_minus1_all20"] = cterm1_table
    for row in cterm1_table:
        print(f"  {row['aa']}: mean={row['mean_oe']:.3f} | O/E={row['oes']} | z={row['zs']}")

    # Check T across positions -1..-10
    print("\n--- Threonine (T) O/E across C-term positions -1..-10 ---")
    t_idx = AA_TO_IDX["T"]
    t_profile = {}
    for p in range(10):
        oes = {}
        for k in KINGDOMS:
            bg = data[k]["aa_all"][t_idx] / data[k]["aa_all"].sum()
            tot = data[k]["cterm_pos"][p].sum()
            obs = data[k]["cterm_pos"][p, t_idx]
            oes[k] = round(float(obs / max(tot * bg, 1e-9)), 4)
        t_profile[f"-{p+1}"] = oes
        print(f"  pos -{p+1:2d}: {oes}")
    results["cterm_T_profile"] = t_profile

    # === 2. DIPEPTIDE ARROW-OF-TIME (20x20 ANTISYMMETRIC MATRIX, INTERIOR ONLY) ===
    print("\n=== 2. UNIVERSAL DIPEPTIDE ARROW-OF-TIME (INTERIOR [30:-30], FULL-LENGTH DEDUP) ===")
    M = {}
    vec190 = {}
    for k in KINGDOMS:
        d2 = data[k]["dipep_int"].astype(np.float64)
        mk = np.log2((d2 + 0.5) / (d2.T + 0.5))
        M[k] = mk
        vec190[k] = mk[np.triu_indices(20, k=1)]

    # Cross-kingdom Pearson & Spearman correlations across all 190 pairs!
    corrs = {}
    print("Cross-kingdom correlations of all 190 dipeptide log2(AB/BA) asymmetries:")
    for idx1 in range(4):
        for idx2 in range(idx1 + 1, 4):
            k1, k2 = KINGDOMS[idx1], KINGDOMS[idx2]
            r, p = stats.pearsonr(vec190[k1], vec190[k2])
            rho, prho = stats.spearmanr(vec190[k1], vec190[k2])
            corrs[f"{k1}-{k2}"] = {"pearson_r": round(float(r), 4), "pearson_p": float(p), "spearman_rho": round(float(rho), 4), "spearman_p": float(prho)}
            print(f"  {k1} vs {k2}: r = {r:.4f} (p = {p:.2e}), rho = {rho:.4f} (p = {prho:.2e})")
    results["dipep_asym_cross_kingdom_corr"] = corrs

    # Helmholtz-Hodge decomposition of M_k: M_ij = (s_i - s_j) + curl_ij
    # For a complete graph, the least-squares potential is simply s_i = (1/20) * sum_j M_ij!
    hh_summary = {}
    print("\nHelmholtz-Hodge Decomposition (Gradient/Transitive fraction vs Curl/Cyclic fraction):")
    potentials = {}
    for k in KINGDOMS:
        mk = M[k]
        s = mk.mean(axis=1)  # potential s_i
        potentials[k] = s
        grad = s[:, None] - s[None, :]
        curl = mk - grad
        tot_e = float(np.sum(mk * mk))
        grad_e = float(np.sum(grad * grad))
        curl_e = float(np.sum(curl * curl))
        hh_summary[k] = {
            "grad_fraction": round(grad_e / tot_e, 4),
            "curl_fraction": round(curl_e / tot_e, 4),
            "potentials": {AA[i]: round(float(s[i]), 4) for i in range(20)},
        }
        print(f"  {k}: Gradient (1D transitive) = {100*grad_e/tot_e:.1f}%, Curl (non-transitive/specific pairs) = {100*curl_e/tot_e:.1f}%")
    results["helmholtz_hodge"] = hh_summary

    # Print amino acids sorted by mean potential s_i across all 4 kingdoms
    mean_s = np.mean([potentials[k] for k in KINGDOMS], axis=0)
    order = np.argsort(mean_s)[::-1]
    print("\nUniversal N->C Dipeptide Potential s_i (positive = prefers N-side of pairs, negative = prefers C-side):")
    for i in order:
        vals = {k: round(float(potentials[k][i]), 4) for k in KINGDOMS}
        print(f"  {AA[i]}: mean={mean_s[i]:+.4f} | {vals}")

    # Check Proline row specifically (XP vs PX) across all 19 partner AAs!
    print("\nProline Directional Asymmetry log2(XP / PX) across all 19 partners (interior, full-length dedup):")
    p_idx = AA_TO_IDX["P"]
    pro_rows = []
    for i, aa in enumerate(AA):
        if i == p_idx:
            continue
        vals = {k: round(float(M[k][i, p_idx]), 4) for k in KINGDOMS}
        ratios = {k: round(float(2 ** M[k][i, p_idx]), 4) for k in KINGDOMS}
        same_sign = len(set(1 if v > 0 else -1 for v in vals.values())) == 1
        pro_rows.append({"partner": aa, "pair": f"{aa}P/P{aa}", "same_sign": same_sign, "mean_log2": round(float(np.mean(list(vals.values()))), 4), "ratios": ratios})
    pro_rows.sort(key=lambda x: x["mean_log2"])
    results["proline_directional_profile"] = pro_rows
    for row in pro_rows:
        print(f"  {row['pair']}: mean_log2={row['mean_log2']:+.4f} | same_sign={str(row['same_sign']):5s} | ratios={row['ratios']}")

    # Check if top tripeptide asymmetries (EPH/HPE, EPN/NPE, DPE/EPD, ENG/GNE) have TRUE 3-body synergy
    # beyond the product of dipeptide asymmetries: ratio_expected(ABC/CBA) = (AB/BA) * (BC/CB)
    print("\n3-Body Tripeptide Directional Synergy (Observed ABC/CBA vs Expected (AB/BA)*(BC/CB), interior dedup):")
    tri_check_list = [("E","P","H"), ("E","P","N"), ("D","P","E"), ("C","P","E"), ("E","N","G"), ("G","K","T"), ("D","P","H"), ("E","P","K"), ("D","P","P")]
    tri_synergy = []
    for a, b_aa, c in tri_check_list:
        ia, ib, ic = AA_TO_IDX[a], AA_TO_IDX[b_aa], AA_TO_IDX[c]
        row = {"tripep": f"{a}{b_aa}{c}/{c}{b_aa}{a}", "obs_ratio": {}, "exp_dipep_prod": {}, "synergy_ratio": {}, "fam_counts": {}}
        for k in KINGDOMS:
            d3 = data[k]["tripep_int"]
            d2 = data[k]["dipep_int"]
            obs_r = (d3[ia, ib, ic] + 0.5) / (d3[ic, ib, ia] + 0.5)
            exp_r = ((d2[ia, ib] + 0.5) / (d2[ib, ia] + 0.5)) * ((d2[ib, ic] + 0.5) / (d2[ic, ib] + 0.5))
            row["obs_ratio"][k] = round(float(obs_r), 3)
            row["exp_dipep_prod"][k] = round(float(exp_r), 3)
            row["synergy_ratio"][k] = round(float(obs_r / exp_r), 3)
            row["fam_counts"][k] = [int(fam_motif_counts[k][f"{a}{b_aa}{c}"]), int(fam_motif_counts[k][f"{c}{b_aa}{a}"])]
        tri_synergy.append(row)
        print(f"  {row['tripep']}: obs={row['obs_ratio']} | dipep_prod={row['exp_dipep_prod']} | 3body_synergy={row['synergy_ratio']}")
    results["tripep_3body_synergy"] = tri_synergy

    # === 3. X-Y-X PALINDROMIC TRIPEPTIDE EXCESS: FULL INTERIOR vs STRICTLY ISOLATED (NON-REPEAT) ===
    print("\n=== 3. X-Y-X PALINDROMIC TRIPEPTIDE MARKOV-1 O/E: INTERIOR vs STRICTLY NON-REPEAT ===")
    xyx_summary = {}
    for label, tkey, dkey in [("interior_all", "tripep_int", "dipep_int"), ("strictly_isolated_nonrepeat", "tripep_iso", "dipep_iso")]:
        xyx_summary[label] = {}
        print(f"\n  [{label}]")
        for k in KINGDOMS:
            d3 = data[k][tkey].astype(np.float64)
            d2 = data[k][dkey].astype(np.float64)
            # Marginal of middle residue from d2
            d1_mid = d2.sum(axis=1)  # approx
            exp3 = (d2[:, :, None] * d2[None, :, :]) / np.maximum(d1_mid[None, :, None], 1.0)

            xyx_obs, xyx_exp = 0.0, 0.0
            xyz_obs, xyz_exp = 0.0, 0.0
            xyx_oes = []
            for i in range(20):
                for j in range(20):
                    if i == j:
                        continue
                    xyx_obs += d3[i, j, i]
                    xyx_exp += exp3[i, j, i]
                    if exp3[i, j, i] >= 20:
                        xyx_oes.append(d3[i, j, i] / exp3[i, j, i])
                    for l in range(20):
                        if l != i and l != j:
                            xyz_obs += d3[i, j, l]
                            xyz_exp += exp3[i, j, l]
            tot_xyx_oe = xyx_obs / max(xyx_exp, 1.0)
            tot_xyz_oe = xyz_obs / max(xyz_exp, 1.0)
            frac_gt1 = float(np.mean([x > 1.0 for x in xyx_oes])) if xyx_oes else 0.0
            med_xyx = float(np.median(xyx_oes)) if xyx_oes else 0.0
            xyx_summary[label][k] = {
                "total_XYX_OE": round(float(tot_xyx_oe), 4),
                "total_XYZ_OE": round(float(tot_xyz_oe), 4),
                "median_XYX_OE": round(med_xyx, 4),
                "frac_XYX_gt_1": round(frac_gt1, 4),
                "n_XYX_tested": len(xyx_oes),
            }
            print(f"    {k}: total XYX O/E = {tot_xyx_oe:.4f} (XYZ = {tot_xyz_oe:.4f}), median XYX O/E = {med_xyx:.4f}, frac(XYX>1) = {100*frac_gt1:.1f}% ({len(xyx_oes)} motifs)")
    results["xyx_palindrome_control"] = xyx_summary

    # === 4. NET CHARGE = 0 & PARITY CHECK ===
    print("\n=== 4. NET CHARGE = 0 & CHARGED RESIDUE PARITY (FULL-LENGTH DEDUP) ===")
    nc_res = {}
    for k in KINGDOMS:
        h = data[k]["net_charge"]
        even_c, odd_c = int(data[k]["charged_parity"][0]), int(data[k]["charged_parity"][1])
        c_m2, c_m1, c_0, c_p1, c_p2 = int(h[18]), int(h[19]), int(h[20]), int(h[21]), int(h[22])
        r_adj = c_0 / max((c_m1 + c_p1) / 2.0, 1.0)
        r_even = c_0 / max((c_m2 + c_p2) / 2.0, 1.0)
        nc_res[k] = {
            "counts_-2_to_+2": [c_m2, c_m1, c_0, c_p1, c_p2],
            "ratio_0_to_pm1": round(r_adj, 4),
            "ratio_0_to_pm2": round(r_even, 4),
            "charged_even_vs_odd": [even_c, odd_c],
        }
        print(f"  {k}: [-2..+2]={nc_res[k]['counts_-2_to_+2']} | 0/pm1={r_adj:.4f} | 0/pm2={r_even:.4f} | even/odd={even_c}/{odd_c}")
    results["net_charge_control"] = nc_res

    with open(OUT_JSON, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved deep-dive results to {OUT_JSON}")


if __name__ == "__main__":
    main()
