#!/usr/bin/env python3
"""Scout 3: Orbital mechanics, hyperbolic/interstellar audit, and parent-body cross-matching."""
import json
import os
import sys
import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
from orbit_metrics import d_sh, d_drummond

BASE_DIR = os.path.join(os.path.dirname(__file__), "..")
DATA_DIR = os.path.join(BASE_DIR, "data")
RES_DIR = os.path.join(BASE_DIR, "results")

def main():
    print("Loading GMN corpus...", flush=True)
    d = np.load(os.path.join(DATA_DIR, "gmn_corpus.npz"))
    N_tot = len(d["iau_no"])

    # 1. Hyperbolic / Interstellar audit (e > 1.0)
    hyp_raw = (d["e"] > 1.0) & np.isfinite(d["e"])
    # Strict quality: num_stat >= 4, qc >= 25, fit_err < 40, beg/end in FOV, v_hel > 42.12 + 5*sigma
    # Approximate v_hel_err from v_geo_err (conservative)
    v_esc = 42.1219  # km/s at 1 AU
    hyp_strict = (
        hyp_raw
        & d["beg_fov"]
        & d["end_fov"]
        & (d["num_stat"] >= 4)
        & (d["qc"] >= 25.0)
        & (d["fit_err"] < 40.0)
        & (d["v_hel"] > v_esc + 5.0 * np.maximum(d["v_geo_err"], 0.2))
        & (d["e"] > 1.05)
    )
    hyp_idx = np.nonzero(hyp_strict)[0]
    hyp_cands = []
    for i in hyp_idx[:50]:
        hyp_cands.append({
            "jd": float(d["jd"][i]),
            "year": int(d["year"][i]),
            "v_hel": round(float(d["v_hel"][i]), 3),
            "v_geo": round(float(d["v_geo"][i]), 3),
            "v_geo_err": round(float(d["v_geo_err"][i]), 3),
            "e": round(float(d["e"][i]), 4),
            "q": round(float(d["q"][i]), 4),
            "incl": round(float(d["incl"][i]), 2),
            "ht_beg": round(float(d["ht_beg"][i]), 2),
            "ht_end": round(float(d["ht_end"][i]), 2),
            "qc": round(float(d["qc"][i]), 1),
            "fit_err": round(float(d["fit_err"][i]), 1),
            "num_stat": int(d["num_stat"][i]),
            "iau_no": int(d["iau_no"][i]),
        })

    # 2. Mean-motion resonance (MMR) scan in semi-major axis a (0.5 to 5.5 AU)
    hq = (
        (d["qc"] >= 15.0)
        & (d["fit_err"] < 80.0)
        & (d["num_stat"] >= 2)
        & (d["e"] >= 0.0)
        & (d["e"] < 0.99)
        & (d["a"] > 0.5)
        & (d["a"] < 5.5)
        & (d["v_geo_err"] / np.maximum(d["v_geo"], 1.0) < 0.03)
    )
    a_vals = d["a"][hq]
    a_spor = d["a"][hq & (d["iau_no"] == -1)]
    bins = np.linspace(0.5, 5.5, 251)  # 0.02 AU bins
    hist_all, _ = np.histogram(a_vals, bins=bins)
    hist_spor, _ = np.histogram(a_spor, bins=bins)

    # Check major Jupiter MMRs: 4:1 (2.065), 3:1 (2.501), 5:2 (2.825), 2:1 (3.278), 3:2 (3.972), 1:1 (5.203)
    mmrs = [
        ("Venus 1:1", 0.723), ("Earth 1:1", 1.000), ("Mars 1:1", 1.524),
        ("Jup 4:1", 2.065), ("Jup 3:1", 2.501), ("Jup 5:2", 2.825),
        ("Jup 7:3", 2.957), ("Jup 2:1", 3.278), ("Jup 3:2", 3.972), ("Jup 1:1", 5.203)
    ]
    mmr_report = []
    centers = 0.5 * (bins[:-1] + bins[1:])
    for name, a_res in mmrs:
        k = int(np.argmin(np.abs(centers - a_res)))
        loc = hist_spor[k]
        bg = float(np.median(hist_spor[max(0, k-8):min(len(hist_spor), k+9)]))
        ratio = float(loc / max(bg, 1.0))
        mmr_report.append({"name": name, "a_res": a_res, "count_spor": int(loc), "local_bg": round(bg, 1), "ratio": round(ratio, 3)})

    # 3. Cross-match Scout 1 novel shower candidates against ALL 43,416 MPC NEAs & Comets
    mpc_path = os.path.join(DATA_DIR, "mpc_bodies.json")
    s1_path = os.path.join(RES_DIR, "scout1_unlisted_showers.json")
    parent_matches = []
    if os.path.exists(mpc_path) and os.path.exists(s1_path):
        with open(mpc_path) as f:
            bodies = json.load(f)
        with open(s1_path) as f:
            s1 = json.load(f)
        bq = np.array([b["q"] for b in bodies], dtype=np.float64)
        be = np.array([b["e"] for b in bodies], dtype=np.float64)
        bi = np.array([b["incl"] for b in bodies], dtype=np.float64)
        bw = np.array([b["peri"] for b in bodies], dtype=np.float64)
        bom = np.array([b["node"] for b in bodies], dtype=np.float64)

        for idx_c, cand in enumerate(s1.get("novel_candidates", [])):
            dd = d_drummond(cand["q"], cand["e"], cand["incl"], cand["peri"], cand["node"], bq, be, bi, bw, bom)
            dsh = d_sh(cand["q"], cand["e"], cand["incl"], cand["peri"], cand["node"], bq, be, bi, bw, bom)
            top_k = np.argsort(dd)[:5]
            matches = []
            for j in top_k:
                if dd[j] < 0.25 or dsh[j] < 0.30:
                    matches.append({
                        "name": bodies[j]["name"],
                        "kind": bodies[j]["kind"],
                        "dd": round(float(dd[j]), 4),
                        "dsh": round(float(dsh[j]), 4),
                        "q": round(float(bq[j]), 4),
                        "e": round(float(be[j]), 4),
                        "incl": round(float(bi[j]), 2),
                        "peri": round(float(bw[j]), 2),
                        "node": round(float(bom[j]), 2),
                        "a": round(float(bodies[j]["a"]), 3) if bodies[j]["a"] is not None else None,
                    })
            if matches:
                parent_matches.append({
                    "cand_rank": idx_c + 1,
                    "cand_sol": cand["sol_lon"],
                    "cand_ra": cand["ra_geo"],
                    "cand_dec": cand["dec_geo"],
                    "cand_vg": cand["v_geo"],
                    "cand_n_core": cand["n_core"],
                    "cand_enrich": cand["enrichment"],
                    "matches": matches,
                })

    out = {
        "n_total_corpus": N_tot,
        "hyperbolic_raw_count": int(np.sum(hyp_raw)),
        "hyperbolic_strict_5sigma_count": int(len(hyp_idx)),
        "hyperbolic_strict_candidates": hyp_cands,
        "mmr_sporadic_report": mmr_report,
        "parent_body_matches": parent_matches,
    }
    os.makedirs(RES_DIR, exist_ok=True)
    out_path = os.path.join(RES_DIR, "scout3_orbital_anomalies.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Hyperbolic raw={int(np.sum(hyp_raw)):,}, strict 5-sigma={len(hyp_idx):,}", flush=True)
    print(f"Parent-body matches found for {len(parent_matches)} novel shower candidates -> {out_path}", flush=True)

if __name__ == "__main__":
    main()
