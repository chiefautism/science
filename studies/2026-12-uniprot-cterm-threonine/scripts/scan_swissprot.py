#!/usr/bin/env python3
"""
Scout 4: UniProt Swiss-Prot Universal Sequence Law & Anomaly Scanner
Scans the full curated UniProt Swiss-Prot proteome (~570k+ proteins) across
all 4 domains of life (Archaea, Bacteria, Eukaryota, Viruses) using both
raw counts and ortholog-family-deduplicated counts.
"""

import gzip
import json
import math
import os
import re
import sys
import time
from collections import Counter, defaultdict
import numpy as np
from scipy import stats

DATA_DIR = "/Users/adaboost/.gemini/antigravity/scratch/corpus-breakthrough-swarm/corpora/uniprot_sprot"
FASTA_PATH = os.path.join(DATA_DIR, "uniprot_sprot.fasta.gz")
SPECLIST_PATH = os.path.join(DATA_DIR, "speclist.txt")
OUT_JSON = os.path.join(DATA_DIR, "scan_phase1_results.json")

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
                code, k, taxid = m.group(1), m.group(2), m.group(3)
                code_to_k[code] = k
                taxid_to_k[taxid] = k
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
    print(f"Loaded speclist: {len(code_to_k)} codes, {len(taxid_to_k)} taxids")

    # Lookup table for ASCII -> 0..19 (or 20 for non-standard)
    lut = np.full(256, 20, dtype=np.uint8)
    for i, a in enumerate(AA):
        lut[ord(a)] = i

    # Stats containers per kingdom (raw and family-dedup)
    # Family dedup: keep 1 representative per (kingdom, entry_prefix) where entry_prefix = entry_name.split('_')[0]
    seen_families = set()

    def make_bucket():
        return {
            "n_seqs": 0,
            "n_residues": 0,
            "n_starts_M": 0,
            "aa_counts": np.zeros(20, dtype=np.int64),
            "dipep": np.zeros((20, 20), dtype=np.int64),
            "tripep": np.zeros((20, 20, 20), dtype=np.int64),
            "nterm": np.zeros((30, 20), dtype=np.int64),  # pos 0..29
            "cterm": np.zeros((30, 20), dtype=np.int64),  # pos -1..-30 (idx 0 = -1)
            "lengths": np.zeros(3001, dtype=np.int64),     # 0..3000 (3000 = >=3000)
            "lag_same": np.zeros((20, 25), dtype=np.int64),  # lag 1..25 (idx 0 = lag 1)
            "lag_total": np.zeros(25, dtype=np.int64),
            "charge_asym_sum": 0.0,
            "charge_asym_sq": 0.0,
            "charge_asym_pos": 0,
            "charge_asym_neg": 0,
            "charge_asym_n": 0,
            "nterm_charge_sum": 0.0,
            "cterm_charge_sum": 0.0,
            "net_charge_hist": np.zeros(201, dtype=np.int64),  # net charge -100..+100
        }

    raw_stats = {k: make_bucket() for k in KINGDOMS}
    dedup_stats = {k: make_bucket() for k in KINGDOMS}
    kingdom_counts = Counter()

    ox_pat = re.compile(r"OX=(\d+)")
    total_records = 0

    # Charge array: K, R = +1; D, E = -1; others = 0
    charge_lut = np.zeros(21, dtype=np.int8)
    charge_lut[AA_TO_IDX["K"]] = 1
    charge_lut[AA_TO_IDX["R"]] = 1
    charge_lut[AA_TO_IDX["D"]] = -1
    charge_lut[AA_TO_IDX["E"]] = -1

    def update_bucket(b, arr, seq_len):
        b["n_seqs"] += 1
        b["n_residues"] += seq_len
        if arr[0] == AA_TO_IDX["M"]:
            b["n_starts_M"] += 1
        b["lengths"][min(seq_len, 3000)] += 1

        # Valid mask (0..19)
        valid = arr < 20
        v_arr = arr[valid]
        if len(v_arr) == 0:
            return
        b["aa_counts"] += np.bincount(v_arr, minlength=20)

        # N-term and C-term (only for seqs >= 60 aa to avoid overlap)
        if seq_len >= 60:
            n_slice = arr[:30]
            for p in range(30):
                if n_slice[p] < 20:
                    b["nterm"][p, n_slice[p]] += 1
            c_slice = arr[-30:][::-1]  # idx 0 is -1 (last residue)
            for p in range(30):
                if c_slice[p] < 20:
                    b["cterm"][p, c_slice[p]] += 1

            # Charge asymmetry: first 25 aa vs last 25 aa
            ch = charge_lut[arr]
            n_ch = int(ch[:25].sum())
            c_ch = int(ch[-25:].sum())
            diff = c_ch - n_ch
            b["nterm_charge_sum"] += n_ch
            b["cterm_charge_sum"] += c_ch
            b["charge_asym_sum"] += diff
            b["charge_asym_sq"] += diff * diff
            b["charge_asym_n"] += 1
            if diff > 0:
                b["charge_asym_pos"] += 1
            elif diff < 0:
                b["charge_asym_neg"] += 1

        # Net charge hist
        net_ch = int(charge_lut[arr].sum())
        if -100 <= net_ch <= 100:
            b["net_charge_hist"][net_ch + 100] += 1

        # Dipeptides and Tripeptides (only contiguous standard AA)
        if seq_len >= 2:
            a0 = arr[:-1]
            a1 = arr[1:]
            m2 = (a0 < 20) & (a1 < 20)
            idx2 = a0[m2].astype(np.int32) * 20 + a1[m2].astype(np.int32)
            b["dipep"] += np.bincount(idx2, minlength=400).reshape(20, 20)

        if seq_len >= 3:
            a0 = arr[:-2]
            a1 = arr[1:-1]
            a2 = arr[2:]
            m3 = (a0 < 20) & (a1 < 20) & (a2 < 20)
            idx3 = (
                a0[m3].astype(np.int32) * 400
                + a1[m3].astype(np.int32) * 20
                + a2[m3].astype(np.int32)
            )
            b["tripep"] += np.bincount(idx3, minlength=8000).reshape(20, 20, 20)

        # Lag same-residue autocorrelation for lags 1..25 (only on dedup or all)
        # Fast vectorized check
        max_lag = min(25, seq_len - 1)
        for d in range(1, max_lag + 1):
            left = arr[:-d]
            right = arr[d:]
            same_mask = (left == right) & (left < 20)
            b["lag_total"][d - 1] += seq_len - d
            if np.any(same_mask):
                b["lag_same"][:, d - 1] += np.bincount(left[same_mask], minlength=20)

    for header, seq in parse_fasta_gz(FASTA_PATH):
        total_records += 1
        # Parse entry name: sp|ACC|NAME_SPEC ...
        parts = header.split(" ", 1)[0].split("|")
        entry_name = parts[2] if len(parts) >= 3 else parts[0]
        if "_" in entry_name:
            prefix, spec_code = entry_name.rsplit("_", 1)
        else:
            prefix, spec_code = entry_name, ""

        k = code_to_k.get(spec_code)
        if k is None:
            m = ox_pat.search(header)
            if m:
                k = taxid_to_k.get(m.group(1), "U")
            else:
                k = "U"
        kingdom_counts[k] += 1

        if k not in raw_stats or len(seq) == 0:
            continue

        arr = lut[np.frombuffer(seq.encode("ascii", errors="ignore"), dtype=np.uint8)]
        seq_len = len(arr)

        update_bucket(raw_stats[k], arr, seq_len)

        fam_key = (k, prefix)
        if fam_key not in seen_families:
            seen_families.add(fam_key)
            update_bucket(dedup_stats[k], arr, seq_len)

        if total_records % 100000 == 0:
            print(f"  processed {total_records:,} seqs in {time.time()-t0:.1f}s...")

    print(f"Finished parsing {total_records:,} records in {time.time()-t0:.1f}s")
    print("Kingdom breakdown:", dict(kingdom_counts))

    # --- ANALYZE AND SUMMARIZE TOP ANOMALIES ---
    results = {
        "total_records": total_records,
        "kingdom_counts": dict(kingdom_counts),
        "dedup_counts": {k: int(dedup_stats[k]["n_seqs"]) for k in KINGDOMS},
        "dedup_residues": {k: int(dedup_stats[k]["n_residues"]) for k in KINGDOMS},
    }

    # 1. Dipeptide directional asymmetry (AB vs BA) universal across all 4 kingdoms (dedup)
    dipep_asym = []
    for i in range(20):
        for j in range(i + 1, 20):
            ratios_dedup = {}
            ratios_raw = {}
            min_count = 10**12
            z_scores = []
            for k in KINGDOMS:
                c_ab = int(dedup_stats[k]["dipep"][i, j])
                c_ba = int(dedup_stats[k]["dipep"][j, i])
                min_count = min(min_count, c_ab, c_ba)
                r = (c_ab + 0.5) / (c_ba + 0.5)
                ratios_dedup[k] = round(r, 4)
                # z-score under binomial p=0.5
                n = c_ab + c_ba
                z = (c_ab - 0.5 * n) / math.sqrt(0.25 * n) if n > 0 else 0.0
                z_scores.append(z)
                cr_ab = int(raw_stats[k]["dipep"][i, j])
                cr_ba = int(raw_stats[k]["dipep"][j, i])
                ratios_raw[k] = round((cr_ab + 0.5) / (cr_ba + 0.5), 4)
            # Check if ALL 4 kingdoms have the SAME sign of asymmetry
            signs = [1 if z > 0 else -1 for z in z_scores]
            same_sign = len(set(signs)) == 1
            min_abs_log2 = min(abs(math.log2(r)) for r in ratios_dedup.values())
            mean_log2 = float(np.mean([math.log2(r) for r in ratios_dedup.values()]))
            dipep_asym.append({
                "pair": f"{AA[i]}{AA[j]} vs {AA[j]}{AA[i]}",
                "same_sign_all4": same_sign,
                "min_abs_log2": round(min_abs_log2, 4),
                "mean_log2": round(mean_log2, 4),
                "min_count_dedup": int(min_count),
                "ratios_dedup": ratios_dedup,
                "ratios_raw": ratios_raw,
                "z_scores_dedup": {k: round(z, 2) for k, z in zip(KINGDOMS, z_scores)},
            })
    dipep_asym.sort(key=lambda x: (x["same_sign_all4"], x["min_abs_log2"]), reverse=True)
    results["top_dipep_asymmetry"] = dipep_asym[:25]

    # 2. Tripeptide directional asymmetry (ABC vs CBA, A != C) universal across all 4 kingdoms (dedup)
    tripep_asym = []
    for i in range(20):
        for j in range(20):
            for l in range(i + 1, 20):
                ratios_d = {}
                counts_d = {}
                z_scores = []
                for k in KINGDOMS:
                    c1 = int(dedup_stats[k]["tripep"][i, j, l])
                    c2 = int(dedup_stats[k]["tripep"][l, j, i])
                    counts_d[k] = [c1, c2]
                    r = (c1 + 0.5) / (c2 + 0.5)
                    ratios_d[k] = round(r, 4)
                    n = c1 + c2
                    z = (c1 - 0.5 * n) / math.sqrt(0.25 * n) if n > 0 else 0.0
                    z_scores.append(z)
                signs = [1 if z > 0 else -1 for z in z_scores]
                if len(set(signs)) == 1 and min(abs(z) for z in z_scores) >= 3.0:
                    min_abs_log2 = min(abs(math.log2(r)) for r in ratios_d.values())
                    tripep_asym.append({
                        "pair": f"{AA[i]}{AA[j]}{AA[l]} vs {AA[l]}{AA[j]}{AA[i]}",
                        "min_abs_log2": round(min_abs_log2, 4),
                        "min_abs_z": round(min(abs(z) for z in z_scores), 2),
                        "ratios_dedup": ratios_d,
                        "counts_dedup": counts_d,
                        "z_scores_dedup": {k: round(z, 2) for k, z in zip(KINGDOMS, z_scores)},
                    })
    tripep_asym.sort(key=lambda x: x["min_abs_log2"], reverse=True)
    results["top_tripep_asymmetry"] = tripep_asym[:30]

    # 3. Tripeptide 1st-order Markov Observed/Expected (universal avoidance & enrichment across all 4 kingdoms)
    # E(ABC) = C(AB) * C(BC) / C(B)
    tripep_oe = []
    # Precompute E(ABC) per kingdom (dedup)
    oe_by_k = {}
    for k in KINGDOMS:
        d2 = dedup_stats[k]["dipep"].astype(np.float64)
        d1 = dedup_stats[k]["aa_counts"].astype(np.float64)
        d3 = dedup_stats[k]["tripep"].astype(np.float64)
        # E[i,j,l] = d2[i,j] * d2[j,l] / max(d1[j], 1)
        exp3 = (d2[:, :, None] * d2[None, :, :]) / np.maximum(d1[None, :, None], 1.0)
        oe_by_k[k] = (d3, exp3)

    for i in range(20):
        for j in range(20):
            for l in range(20):
                oes = {}
                obs_c = {}
                exp_c = {}
                min_exp = 1e12
                for k in KINGDOMS:
                    o = oe_by_k[k][0][i, j, l]
                    e = oe_by_k[k][1][i, j, l]
                    min_exp = min(min_exp, e)
                    oes[k] = round((o + 0.5) / (e + 0.5), 4)
                    obs_c[k] = int(o)
                    exp_c[k] = round(float(e), 1)
                if min_exp >= 20.0:
                    max_oe = max(oes.values())
                    min_oe = min(oes.values())
                    if max_oe < 0.85 or min_oe > 1.25:
                        tripep_oe.append({
                            "tripep": f"{AA[i]}{AA[j]}{AA[l]}",
                            "min_oe": round(min_oe, 4),
                            "max_oe": round(max_oe, 4),
                            "oes_dedup": oes,
                            "obs_dedup": obs_c,
                            "exp_dedup": exp_c,
                        })
    avoided = sorted([x for x in tripep_oe if x["max_oe"] < 0.85], key=lambda x: x["max_oe"])
    enriched = sorted([x for x in tripep_oe if x["min_oe"] > 1.25], key=lambda x: x["min_oe"], reverse=True)
    results["universal_tripep_avoided_markov1"] = avoided[:25]
    results["universal_tripep_enriched_markov1"] = enriched[:25]

    # 4. N-term and C-term positional enrichment/depletion (positions 0..29, dedup)
    def analyze_term(key_name):
        anomalies = []
        for pos in range(30):
            for a_idx in range(20):
                oes = {}
                for k in KINGDOMS:
                    bg = dedup_stats[k]["aa_counts"][a_idx] / max(dedup_stats[k]["n_residues"], 1)
                    pos_tot = dedup_stats[k][key_name][pos].sum()
                    obs_f = dedup_stats[k][key_name][pos, a_idx] / max(pos_tot, 1)
                    oes[k] = round(float(obs_f / max(bg, 1e-9)), 4)
                min_oe = min(oes.values())
                max_oe = max(oes.values())
                if min_oe > 1.20 or max_oe < 0.80:
                    anomalies.append({
                        "pos": pos + 1 if key_name == "nterm" else -(pos + 1),
                        "aa": AA[a_idx],
                        "min_oe": round(min_oe, 4),
                        "max_oe": round(max_oe, 4),
                        "oes_dedup": oes,
                    })
        return anomalies

    results["nterm_universal_anomalies"] = analyze_term("nterm")
    results["cterm_universal_anomalies"] = analyze_term("cterm")

    # 5. Same-AA lag autocorrelation (lags 1..25) universal across all 4 kingdoms
    lag_anoms = []
    for a_idx in range(20):
        for d in range(1, 26):
            oes = {}
            for k in KINGDOMS:
                p_a = dedup_stats[k]["aa_counts"][a_idx] / max(dedup_stats[k]["n_residues"], 1)
                obs_p = dedup_stats[k]["lag_same"][a_idx, d - 1] / max(dedup_stats[k]["lag_total"][d - 1], 1)
                oes[k] = round(float(obs_p / max(p_a * p_a, 1e-12)), 4)
            min_oe = min(oes.values())
            max_oe = max(oes.values())
            if min_oe > 1.25 or max_oe < 0.88:
                lag_anoms.append({
                    "aa": AA[a_idx],
                    "lag": d,
                    "min_oe": round(min_oe, 4),
                    "max_oe": round(max_oe, 4),
                    "oes_dedup": oes,
                })
    lag_anoms.sort(key=lambda x: max(x["min_oe"], 1.0 / max(x["max_oe"], 1e-6)), reverse=True)
    results["universal_lag_anomalies"] = lag_anoms[:40]

    # 6. Charge asymmetry (C-term 25aa minus N-term 25aa) across all 4 kingdoms
    charge_asym_summary = {}
    for k in KINGDOMS:
        for label, st in [("raw", raw_stats[k]), ("dedup", dedup_stats[k])]:
            n = st["charge_asym_n"]
            mean = st["charge_asym_sum"] / max(n, 1)
            var = st["charge_asym_sq"] / max(n, 1) - mean * mean
            se = math.sqrt(max(var, 0.0) / max(n, 1))
            z = mean / se if se > 0 else 0.0
            charge_asym_summary[f"{k}_{label}"] = {
                "n": int(n),
                "mean_nterm25_charge": round(st["nterm_charge_sum"] / max(n, 1), 4),
                "mean_cterm25_charge": round(st["cterm_charge_sum"] / max(n, 1), 4),
                "mean_C_minus_N": round(mean, 4),
                "z_score": round(z, 2),
                "frac_C_gt_N": round(st["charge_asym_pos"] / max(n, 1), 4),
                "frac_N_gt_C": round(st["charge_asym_neg"] / max(n, 1), 4),
            }
    results["charge_asymmetry_C_minus_N"] = charge_asym_summary

    # 7. Length distribution peaks & modularity (e.g. length % k or specific sharp peaks)
    length_summary = {}
    for k in KINGDOMS:
        lens = dedup_stats[k]["lengths"][1:1500]  # lengths 1..1499
        # Check mod 2, 3, 4, 5, 7, 10 parity
        mods = {}
        for m in [2, 3, 4, 5, 7]:
            buckets = [int(lens[r::m].sum()) for r in range(m)]
            chi2, pval = stats.chisquare(buckets)
            mods[f"mod{m}"] = {"counts": buckets, "chi2": round(float(chi2), 2), "p": float(pval)}
        # Top local spikes relative to 11-aa moving average
        kernel = np.ones(11) / 11.0
        smooth = np.convolve(lens, kernel, mode="same")
        spikes = []
        for idx in range(20, 1000):
            if smooth[idx] >= 15 and lens[idx] > smooth[idx] * 1.35:
                z = (lens[idx] - smooth[idx]) / math.sqrt(max(smooth[idx], 1.0))
                if z >= 3.5:
                    spikes.append({"length": idx + 1, "count": int(lens[idx]), "expected": round(float(smooth[idx]), 1), "z": round(float(z), 2)})
        spikes.sort(key=lambda x: x["z"], reverse=True)
        length_summary[k] = {
            "median_dedup": int(np.searchsorted(np.cumsum(dedup_stats[k]["lengths"]), dedup_stats[k]["n_seqs"] // 2)),
            "mods": mods,
            "top_spikes": spikes[:10],
        }
    results["length_analysis_dedup"] = length_summary

    # 8. Net charge = 0 anomaly (do proteins avoid or prefer exact 0 net charge?)
    net_charge_summary = {}
    for k in KINGDOMS:
        h = dedup_stats[k]["net_charge_hist"]  # idx 100 = 0
        c0 = int(h[100])
        neighbors = float(h[99] + h[101]) / 2.0
        ratio = c0 / max(neighbors, 1.0)
        z = (c0 - neighbors) / math.sqrt(max(neighbors, 1.0))
        net_charge_summary[k] = {
            "count_minus1": int(h[99]),
            "count_0": c0,
            "count_plus1": int(h[101]),
            "ratio_0_to_neighbors": round(ratio, 4),
            "z": round(z, 2),
        }
    results["net_charge_zero_check_dedup"] = net_charge_summary

    with open(OUT_JSON, "w") as f:
        json.dump(results, f, indent=2)

    print(f"Saved results to {OUT_JSON}")
    print("\n=== TOP 10 DIPEPTIDE DIRECTIONAL ASYMMETRIES (DEDUP, ALL 4 KINGDOMS) ===")
    for x in results["top_dipep_asymmetry"][:10]:
        print(f"  {x['pair']} | same_sign={x['same_sign_all4']} | min_log2={x['min_abs_log2']} | ratios={x['ratios_dedup']} | z={x['z_scores_dedup']}")

    print("\n=== TOP 10 TRIPEPTIDE DIRECTIONAL ASYMMETRIES (DEDUP, ALL 4 KINGDOMS) ===")
    for x in results["top_tripep_asymmetry"][:10]:
        print(f"  {x['pair']} | min_log2={x['min_abs_log2']} | ratios={x['ratios_dedup']} | z={x['z_scores_dedup']}")

    print("\n=== TOP 10 UNIVERSALLY AVOIDED TRIPEPTIDES (1st-order Markov O/E, DEDUP) ===")
    for x in results["universal_tripep_avoided_markov1"][:10]:
        print(f"  {x['tripep']} | max_oe={x['max_oe']} | oes={x['oes_dedup']}")

    print("\n=== TOP 10 UNIVERSALLY ENRICHED TRIPEPTIDES (1st-order Markov O/E, DEDUP) ===")
    for x in results["universal_tripep_enriched_markov1"][:10]:
        print(f"  {x['tripep']} | min_oe={x['min_oe']} | oes={x['oes_dedup']}")

    print("\n=== CHARGE ASYMMETRY (C-term 25aa minus N-term 25aa) ===")
    for k, v in results["charge_asymmetry_C_minus_N"].items():
        if k.endswith("dedup"):
            print(f"  {k}: N={v['mean_nterm25_charge']}, C={v['mean_cterm25_charge']}, C-N={v['mean_C_minus_N']} (z={v['z_score']})")

    print("\n=== NET CHARGE = 0 CHECK (DEDUP) ===")
    for k, v in results["net_charge_zero_check_dedup"].items():
        print(f"  {k}: c(-1)={v['count_minus1']}, c(0)={v['count_0']}, c(+1)={v['count_plus1']}, ratio={v['ratio_0_to_neighbors']} (z={v['z']})")

    print("\n=== TOP 15 UNIVERSAL LAG AUTOCORRELATIONS (DEDUP) ===")
    for x in results["universal_lag_anomalies"][:15]:
        print(f"  {x['aa']} lag={x['lag']:2d} | min_oe={x['min_oe']} max_oe={x['max_oe']} | oes={x['oes_dedup']}")


if __name__ == "__main__":
    main()
