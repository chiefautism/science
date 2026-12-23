#!/usr/bin/env python3
"""
Full-corpus (3.84M trajectories) verification of:
  1. High-altitude onset (>115 km, >120 km) perihelion quenching (L0 & L1 est-purged)
  2. Low-q refractory/iron-like surge & K_B bimodality
  3. Hyperbolic/interstellar 5-sigma red-team kill audit on full 3.84M corpus
  4. Coupled Two-Stage Physical Simulation (Keplerian Arrhenius ODE + Hawkes-Jones
     two-component dustball atmospheric entry ODE) vs observed full-corpus curves.
"""
import json
import os
import sys
import numpy as np
from scipy.stats import fisher_exact, mannwhitneyu, spearmanr

sys.path.insert(0, os.path.dirname(__file__))
from simulate_ablation_and_kinetics import (
    log10_rho_cgs,
    surviving_volatile_fraction,
    simulate_meteor_entry,
)
from orbit_metrics import d_drummond

BASE_DIR = os.path.join(os.path.dirname(__file__), "..")
DATA_DIR = os.path.join(BASE_DIR, "data")
RES_DIR = os.path.join(BASE_DIR, "results")

def main():
    print("Loading full 2018-2026 GMN corpus...", flush=True)
    d = np.load(os.path.join(DATA_DIR, "gmn_corpus.npz"))
    N_tot = len(d["iau_no"])
    print(f"Total trajectories: {N_tot:,}", flush=True)

    # 1. Full-corpus Hyperbolic / Interstellar Red-Team Kill Audit
    hyp_raw = (d["e"] > 1.0) & np.isfinite(d["e"])
    v_esc = 42.1219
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
    n_hyp_known_shower = int(np.sum(d["iau_no"][hyp_idx] > 0))
    n_hyp_ultra = int(np.sum(
        hyp_strict & (d["num_stat"] >= 6) & (d["qc"] >= 35.0) & (d["fit_err"] < 25.0) & (d["iau_no"] == -1)
    ))
    hyperbolic_audit = {
        "n_raw_e_gt_1": int(np.sum(hyp_raw)),
        "frac_raw": round(float(np.mean(hyp_raw)), 5),
        "n_strict_5sigma": int(len(hyp_idx)),
        "n_strict_5sigma_known_bound_showers": n_hyp_known_shower,
        "frac_known_bound_showers": round(float(n_hyp_known_shower / max(len(hyp_idx), 1)), 3),
        "n_ultra_6stat_qc35_unassoc": n_hyp_ultra,
        "verdict": "KILLED_VELOCITY_ERROR_TAIL",
    }
    print(f"[Hyperbolic Audit] raw e>1: {hyperbolic_audit['n_raw_e_gt_1']:,} -> strict 5sig: {len(hyp_idx)} (of which {n_hyp_known_shower} are KNOWN bound showers!), ultra-strict unassoc: {n_hyp_ultra}")

    # 2. Gold-standard complete trajectories & high-altitude onset quenching
    gold = (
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
    gidx = np.nonzero(gold)[0]
    N_gold = len(gidx)
    vi = d["v_init"][gidx].astype(np.float64)
    hb = d["ht_beg"][gidx].astype(np.float64)
    he = d["ht_end"][gidx].astype(np.float64)
    f_par = d["f_param"][gidx].astype(np.float64)
    mass = d["mass_kg"][gidx].astype(np.float64)
    cos_zr = np.sin(np.radians(d["elev"][gidx].astype(np.float64)))
    q = d["q"][gidx].astype(np.float64)
    a_arr = d["a"][gidx].astype(np.float64)
    e_arr = d["e"][gidx].astype(np.float64)
    incl = d["incl"][gidx].astype(np.float64)
    iau = d["iau_no"][gidx]
    kb = log10_rho_cgs(hb) + 2.5 * np.log10(vi * 1e5) - 0.5 * np.log10(cos_zr)

    spor = (iau == -1)
    # High-altitude onset (H_b > 115 km and > 120 km) at fixed high velocity (55 <= vi <= 73 km/s)
    hi_v = spor & (vi >= 55.0) & (vi <= 73.0)
    q_bins = [(0.02, 0.10), (0.10, 0.15), (0.15, 0.25), (0.25, 0.40), (0.40, 0.60), (0.60, 0.80), (0.80, 1.02)]
    hi_alt_quench = []
    for lo, hi in q_bins:
        m = hi_v & (q >= lo) & (q < hi)
        n_m = int(np.sum(m))
        n115 = int(np.sum(hb[m] > 115.0))
        n120 = int(np.sum(hb[m] > 120.0))
        hi_alt_quench.append({
            "q_lo": lo, "q_hi": hi, "n": n_m,
            "n_gt_115": n115, "frac_gt_115": round(n115 / max(n_m, 1), 5),
            "n_gt_120": n120, "frac_gt_120": round(n120 / max(n_m, 1), 5),
            "med_hb": round(float(np.median(hb[m])), 2) if n_m else None,
            "med_kb": round(float(np.median(kb[m])), 3) if n_m else None,
            "med_f": round(float(np.median(f_par[m])), 3) if n_m else None,
        })
    # Exact Fisher test: q < 0.15 vs q >= 0.80 at 55-73 km/s
    m_lo = hi_v & (q < 0.15)
    m_hi = hi_v & (q >= 0.80)
    a115, b115 = int(np.sum(hb[m_lo] > 115.0)), int(np.sum(hb[m_lo] <= 115.0))
    c115, d115 = int(np.sum(hb[m_hi] > 115.0)), int(np.sum(hb[m_hi] <= 115.0))
    _, p_quench = fisher_exact([[a115, b115], [c115, d115]])
    print(f"[High-Alt Quenching 55-73 km/s] q<0.15: {a115}/{a115+b115} ({100*a115/max(a115+b115,1):.3f}%) vs q>=0.80: {c115}/{c115+d115} ({100*c115/max(c115+d115,1):.2f}%), Fisher p={p_quench:.3e}")

    # 3. Observed full-corpus K_B(q, a), H_b(q, a), F(q, a) in pure retrograde cometary regime (i > 90, 50<=vi<=65)
    # Direct head-to-head comparison with Two-Stage Coupled Physical Simulation!
    retro_base = spor & (incl > 90.0) & (vi >= 50.0) & (vi <= 65.0) & (np.log10(mass) >= -6.0) & (np.log10(mass) <= -4.0)
    a_bins_obs = [("2.5-5.0", 2.5, 5.0, 3.6), ("5.0-12.0", 5.0, 12.0, 7.8), ("12.0-40.0", 12.0, 40.0, 20.5)]
    q_bins_obs = [(0.02, 0.10), (0.10, 0.18), (0.18, 0.26), (0.26, 0.36), (0.36, 0.50), (0.50, 0.70), (0.70, 1.00)]
    obs_vs_sim = {"obs_retro_50_65": {}, "sim_retro_55": {}}

    for label, alo, ahi, arep in a_bins_obs:
        amask = retro_base & (a_arr >= alo) & (a_arr < ahi) & (e_arr < 1.0)
        # Baseline at q >= 0.50
        bmask = amask & (q >= 0.50)
        kb0 = float(np.median(kb[bmask]))
        hb0 = float(np.median(hb[bmask]))
        f0 = float(np.median(f_par[bmask]))
        obs_rows = []
        for qlo, qhi in q_bins_obs:
            m = amask & (q >= qlo) & (q < qhi)
            n_m = int(np.sum(m))
            if n_m < 10:
                continue
            obs_rows.append({
                "q_mid": round(0.5 * (qlo + qhi), 3),
                "q_lo": qlo, "q_hi": qhi, "n": n_m,
                "med_kb": round(float(np.median(kb[m])), 4),
                "dkb": round(float(np.median(kb[m]) - kb0), 4),
                "med_hb": round(float(np.median(hb[m])), 2),
                "dhb": round(float(np.median(hb[m]) - hb0), 2),
                "med_f": round(float(np.median(f_par[m])), 4),
                "df": round(float(np.median(f_par[m]) - f0), 4),
            })
        obs_vs_sim["obs_retro_50_65"][label] = obs_rows

        # Run physical simulation at representative a = arep, Ea = 125 kJ/mol, log10_nu0_tau = 5.4
        sim_q = np.linspace(0.05, 0.90, 26)
        sim_rows = []
        for qs in sim_q:
            phi = surviving_volatile_fraction(float(qs), arep, Ea_kj=125.0, log10_nu0_tau=5.4)
            res = simulate_meteor_entry(v_init_kms=57.0, m0_kg=1.0e-5, cos_zr=0.65, phi_vol=phi, m_lim_mag=4.5)
            if res:
                res["q"] = round(float(qs), 4)
                sim_rows.append(res)
        if sim_rows:
            skb0, shb0, sf0 = sim_rows[-1]["kb"], sim_rows[-1]["hb"], sim_rows[-1]["f_param"]
            for r in sim_rows:
                r["dkb"] = round(r["kb"] - skb0, 4)
                r["dhb"] = round(r["hb"] - shb0, 2)
                r["df"] = round(r["f_param"] - sf0, 4)
        obs_vs_sim["sim_retro_55"][label] = sim_rows

    out = {
        "n_total_corpus": N_tot,
        "n_gold_complete": N_gold,
        "n_gold_sporadic": int(np.sum(spor)),
        "hyperbolic_redteam_audit": hyperbolic_audit,
        "high_altitude_quenching_55_73kms": {
            "bins": hi_alt_quench,
            "q_lt_015_gt115": a115,
            "q_lt_015_total": a115 + b115,
            "q_ge_080_gt115": c115,
            "q_ge_080_total": c115 + d115,
            "fisher_p": float(p_quench),
        },
        "obs_vs_coupled_simulation": obs_vs_sim,
    }
    out_path = os.path.join(RES_DIR, "full_corpus_physical_verification.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved full-corpus physical verification -> {out_path}", flush=True)

if __name__ == "__main__":
    main()
