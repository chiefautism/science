#!/usr/bin/env python3
"""Scout 2: Full-corpus atmospheric entry, ablation & perihelion thermal-processing physics scan."""
import json
import os
import numpy as np
from scipy.stats import spearmanr, ks_2samp

BASE_DIR = os.path.join(os.path.dirname(__file__), "..")
DATA_DIR = os.path.join(BASE_DIR, "data")
RES_DIR = os.path.join(BASE_DIR, "results")

# US Standard Atmosphere 1976 log10(rho [g/cm^3]) interpolation table (60..150 km)
ALT_KM = np.array([60, 65, 70, 75, 80, 85, 90, 95, 100, 105, 110, 115, 120, 125, 130, 140, 150], dtype=np.float64)
LOG10_RHO_CGS = np.array([
    -6.509, -6.787, -7.082, -7.399, -7.734, -8.085, -8.466, -8.856,
    -9.251, -9.633, -10.013, -10.368, -10.653, -10.893, -11.091, -11.417, -11.683
], dtype=np.float64)

def log10_rho(h_km):
    return np.interp(h_km, ALT_KM, LOG10_RHO_CGS)

def main():
    print("Loading GMN corpus...", flush=True)
    d = np.load(os.path.join(DATA_DIR, "gmn_corpus.npz"))
    N_tot = len(d["iau_no"])

    # Gold-standard complete atmospheric trajectories
    mask = (
        d["beg_fov"]
        & d["end_fov"]
        & (d["qc"] >= 20.0)
        & (d["num_stat"] >= 3)
        & (d["fit_err"] < 60.0)
        & (d["v_init"] >= 11.0)
        & (d["v_init"] <= 73.0)
        & (d["ht_beg"] >= 60.0)
        & (d["ht_beg"] <= 150.0)
        & (d["ht_end"] >= 30.0)
        & (d["ht_end"] <= 120.0)
        & (d["ht_beg"] > d["ht_end"] + 2.0)
        & (d["elev"] >= 15.0)
        & (d["mass_kg"] > 1e-9)
        & (d["q"] > 0.005)
        & (d["q"] <= 1.05)
        & (d["e"] >= 0.0)
        & (d["e"] <= 1.05)
        & np.isfinite(d["f_param"])
        & (d["f_param"] >= 0.0)
        & (d["f_param"] <= 1.0)
        & np.isfinite(d["tj"])
    )
    idx = np.nonzero(mask)[0]
    N = len(idx)
    print(f"Gold-standard complete trajectories: {N:,} / {N_tot:,} ({100*N/N_tot:.1f}%)", flush=True)

    vi = d["v_init"][idx].astype(np.float64)
    vavg = d["v_avg"][idx].astype(np.float64)
    hb = d["ht_beg"][idx].astype(np.float64)
    he = d["ht_end"][idx].astype(np.float64)
    hp = d["peak_ht"][idx].astype(np.float64)
    f_par = d["f_param"][idx].astype(np.float64)
    mass = d["mass_kg"][idx].astype(np.float64)
    logm = np.log10(mass)
    cos_zr = np.sin(np.radians(d["elev"][idx].astype(np.float64)))
    q = d["q"][idx].astype(np.float64)
    e = d["e"][idx].astype(np.float64)
    incl = d["incl"][idx].astype(np.float64)
    tj = d["tj"][idx].astype(np.float64)
    iau = d["iau_no"][idx]

    # Ceplecha K_B parameter (cgs): log10(rho_b) + 2.5*log10(v_i [cm/s]) - 0.5*log10(cos z_R)
    kb = log10_rho(hb) + 2.5 * np.log10(vi * 1e5) - 0.5 * np.log10(cos_zr)
    # End-height density parameter K_E
    ke = log10_rho(he) + 2.5 * np.log10(vi * 1e5) - 0.5 * np.log10(cos_zr)

    # Fit smooth baseline model for K_B, H_b, H_e, F as a function of (log10(vi), logm, log10(cos_zr))
    # Using polynomial features so we can inspect pure orbital-dependent residuals!
    lvi = np.log10(vi)
    lcz = np.log10(cos_zr)
    X_ctrl = np.column_stack([
        np.ones(N), lvi, lvi**2, logm, logm**2, lcz, lvi * logm, lvi * lcz
    ])
    coef_kb, _, _, _ = np.linalg.lstsq(X_ctrl, kb, rcond=None)
    res_kb = kb - X_ctrl @ coef_kb

    coef_hb, _, _, _ = np.linalg.lstsq(X_ctrl, hb, rcond=None)
    res_hb = hb - X_ctrl @ coef_hb

    coef_f, _, _, _ = np.linalg.lstsq(X_ctrl, f_par, rcond=None)
    res_f = f_par - X_ctrl @ coef_f

    # 1. Perihelion q-profile across ALL sporadics (iau == -1) to avoid single-shower domination (e.g. Geminids at q=0.14)
    spor = (iau == -1)
    q_edges = [0.02, 0.06, 0.10, 0.14, 0.18, 0.22, 0.26, 0.30, 0.35, 0.40, 0.50, 0.60, 0.70, 0.80, 0.90, 1.02]
    q_profile_spor = []
    for lo, hi in zip(q_edges[:-1], q_edges[1:]):
        m = spor & (q >= lo) & (q < hi)
        cnt = int(np.sum(m))
        if cnt < 20:
            continue
        q_profile_spor.append({
            "q_lo": lo, "q_hi": hi, "n": cnt,
            "med_kb": round(float(np.median(kb[m])), 4),
            "med_res_kb": round(float(np.median(res_kb[m])), 4),
            "med_hb": round(float(np.median(hb[m])), 2),
            "med_res_hb": round(float(np.median(res_hb[m])), 2),
            "med_f": round(float(np.median(f_par[m])), 4),
            "med_res_f": round(float(np.median(res_f[m])), 4),
            "med_vi": round(float(np.median(vi[m])), 2),
            "med_tj": round(float(np.median(tj[m])), 2),
            "frac_iron_like_kb8": round(float(np.mean(kb[m] > 8.0)), 4),
            "frac_fragile_kb71": round(float(np.mean(kb[m] < 7.1)), 4),
        })

    # 2. Same q-profile stratified by orbital class (Halley-type T_J < 2 vs JFC 2<=T_J<3 vs Asteroidal T_J>=3)
    q_by_class = {}
    classes = {
        "HTC_TJ_lt_2": spor & (tj < 2.0),
        "JFC_TJ_2_to_3": spor & (tj >= 2.0) & (tj < 3.0),
        "AST_TJ_ge_3": spor & (tj >= 3.0),
        "RETRO_i_gt_90": spor & (incl > 90.0),
    }
    coarse_q = [0.02, 0.10, 0.20, 0.30, 0.45, 0.65, 0.85, 1.02]
    for cname, cmask in classes.items():
        rows = []
        for lo, hi in zip(coarse_q[:-1], coarse_q[1:]):
            m = cmask & (q >= lo) & (q < hi)
            cnt = int(np.sum(m))
            if cnt < 20:
                continue
            rows.append({
                "q_lo": lo, "q_hi": hi, "n": cnt,
                "med_kb": round(float(np.median(kb[m])), 4),
                "med_res_kb": round(float(np.median(res_kb[m])), 4),
                "med_res_hb": round(float(np.median(res_hb[m])), 2),
                "med_f": round(float(np.median(f_par[m])), 4),
                "med_res_f": round(float(np.median(res_f[m])), 4),
                "med_vi": round(float(np.median(vi[m])), 2),
            })
        q_by_class[cname] = rows

    # 3. High-altitude onset anomaly (H_b > 115 km)
    hi_alt = hb > 115.0
    hi_alt_summary = {
        "n_total": int(np.sum(hi_alt)),
        "frac_total": round(float(np.mean(hi_alt)), 5),
        "med_vi": round(float(np.median(vi[hi_alt])), 2) if np.any(hi_alt) else None,
        "med_q": round(float(np.median(q[hi_alt])), 3) if np.any(hi_alt) else None,
        "med_tj": round(float(np.median(tj[hi_alt])), 3) if np.any(hi_alt) else None,
        "med_f": round(float(np.median(f_par[hi_alt])), 3) if np.any(hi_alt) else None,
        "by_vi_bin": [],
    }
    for vlo, vhi in [(15, 25), (25, 35), (35, 45), (45, 55), (55, 65), (65, 73)]:
        m = spor & (vi >= vlo) & (vi < vhi)
        if np.sum(m) < 100:
            continue
        hi_alt_summary["by_vi_bin"].append({
            "v_lo": vlo, "v_hi": vhi, "n": int(np.sum(m)),
            "frac_hb_gt_115": round(float(np.mean(hb[m] > 115.0)), 5),
            "p95_hb": round(float(np.percentile(hb[m], 95)), 2),
            "med_hb": round(float(np.median(hb[m])), 2),
            "med_kb": round(float(np.median(kb[m])), 3),
        })

    # 4. Shower physical anomalies (showers with >= 100 gold-standard meteors)
    u_iau, c_iau = np.unique(iau, return_counts=True)
    shower_phys = []
    for code_no, cnt in zip(u_iau, c_iau):
        if code_no <= 0 or cnt < 100:
            continue
        m = (iau == code_no)
        shower_phys.append({
            "iau_no": int(code_no), "n": int(cnt),
            "med_q": round(float(np.median(q[m])), 4),
            "med_vi": round(float(np.median(vi[m])), 2),
            "med_kb": round(float(np.median(kb[m])), 4),
            "med_res_kb": round(float(np.median(res_kb[m])), 4),
            "med_res_hb": round(float(np.median(res_hb[m])), 2),
            "med_f": round(float(np.median(f_par[m])), 4),
            "med_res_f": round(float(np.median(res_f[m])), 4),
        })
    shower_phys.sort(key=lambda x: -abs(x["med_res_kb"]))

    out = {
        "n_total_corpus": N_tot,
        "n_gold_trajectories": N,
        "n_gold_sporadics": int(np.sum(spor)),
        "q_profile_sporadics": q_profile_spor,
        "q_profile_by_orbital_class": q_by_class,
        "high_altitude_onset": hi_alt_summary,
        "top_anomalous_showers": shower_phys[:25],
    }
    os.makedirs(RES_DIR, exist_ok=True)
    out_path = os.path.join(RES_DIR, "scout2_ablation_physics.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved ablation physics scan to {out_path}", flush=True)

    print("\n--- Sporadic Perihelion q-Profile (controlled for v_i, mass, cos z_R) ---")
    for r in q_profile_spor:
        print(f"q=[{r['q_lo']:.2f},{r['q_hi']:.2f}) N={r['n']:6d} | K_B={r['med_kb']:.3f} (res={r['med_res_kb']:+.3f}) | res_Hb={r['med_res_hb']:+5.2f}km | F={r['med_f']:.3f} (res={r['med_res_f']:+.3f}) | iron>8={r['frac_iron_like_kb8']:.3f}")

if __name__ == "__main__":
    main()
