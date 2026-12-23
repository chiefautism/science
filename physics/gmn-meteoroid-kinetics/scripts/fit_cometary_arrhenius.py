#!/usr/bin/env python3
"""
Focused follow-up:
1. Fit smooth exponential-cliff model Delta_KB(q) = A * exp(-(q/q_scale)^p) in the homogeneous cometary regime (a >= 2.5 AU)
   and in pure retrograde cometary orbits (i > 90, a >= 2.5 AU) to measure q_015(a) and q_025(a) without hinge saturation.
2. Fit exact Keplerian-orbit Arrhenius thermal devolatilization/sintering ODE to cometary q_015(a) & q_025(a) -> E_a (kJ/mol, eV).
3. Test ultra-strict quality (num_stat >= 4, qc >= 30, fit_err < 30") in matched velocity/mass windows.
Updates results/ablation_redteam_and_law.json.
"""
import json
import os
import sys
import numpy as np
from scipy.optimize import minimize, brentq
from scipy.stats import mannwhitneyu, spearmanr

sys.path.insert(0, os.path.dirname(__file__))
from test_perihelion_kinetic_law import (
    DATA_DIR, RES_DIR, log10_rho, load_iau_mdc, compute_min_dd_and_rad,
    fit_high_q_baseline, kepler_arrhenius_log_dose_per_yr, predict_q_crit_arrhenius,
    fit_arrhenius_model
)

def fit_exp_cliff(q_vals, y_vals):
    """
    Robust Huber fit of smooth exponential thermal-hardening curve:
      y(q) = y0 + A * exp(-q / q_s)
    where y0 is the median at q >= 0.60.
    Returns q_015 (q where A*exp(-q/q_s) == 0.15) and q_025 (where it equals 0.25).
    """
    ref = q_vals >= 0.60
    if np.sum(ref) < 20:
        return None
    y0 = float(np.median(y_vals[ref]))
    dy = y_vals - y0
    if np.sum(q_vals < 0.25) < 20:
        return None

    def obj(params):
        A, qs = params
        if A < 0.15 or A > 3.0 or qs < 0.02 or qs > 0.50:
            return 1e9
        pred = A * np.exp(-q_vals / qs)
        r = dy - pred
        ar = np.abs(r)
        return float(np.mean(np.where(ar < 0.25, 0.5 * r**2, 0.25 * (ar - 0.125))))

    best = (1e9, None)
    for A0 in [0.6, 1.0, 1.5]:
        for qs0 in [0.06, 0.12, 0.20]:
            res = minimize(obj, [A0, qs0], method="Nelder-Mead", options={"xatol": 1e-4, "fatol": 1e-6})
            if res.fun < best[0]:
                best = (res.fun, res.x)
    A_opt, qs_opt = float(best[1][0]), float(best[1][1])
    q_015 = max(0.015, qs_opt * np.log(A_opt / 0.15)) if A_opt > 0.15 else 0.015
    q_025 = max(0.015, qs_opt * np.log(A_opt / 0.25)) if A_opt > 0.25 else 0.015
    return {"A": A_opt, "q_scale": qs_opt, "y0": y0, "q_015": float(q_015), "q_025": float(q_025)}

def boot_exp_cliff(q_vals, y_vals, n_boot=200, seed=123):
    rng = np.random.default_rng(seed)
    base = fit_exp_cliff(q_vals, y_vals)
    if base is None:
        return None
    q15s, q25s, qss = [], [], []
    n = len(q_vals)
    for _ in range(n_boot):
        idx = rng.integers(0, n, size=n)
        r = fit_exp_cliff(q_vals[idx], y_vals[idx])
        if r is not None:
            q15s.append(r["q_015"])
            q25s.append(r["q_025"])
            qss.append(r["q_scale"])
    return {
        "A": round(base["A"], 3),
        "q_scale": round(base["q_scale"], 4),
        "q_scale_ci95": [round(float(np.percentile(qss, 2.5)), 4), round(float(np.percentile(qss, 97.5)), 4)],
        "q_015": round(base["q_015"], 4),
        "q_015_ci95": [round(float(np.percentile(q15s, 2.5)), 4), round(float(np.percentile(q15s, 97.5)), 4)],
        "q_025": round(base["q_025"], 4),
        "q_025_ci95": [round(float(np.percentile(q25s, 2.5)), 4), round(float(np.percentile(q25s, 97.5)), 4)],
        "y0": round(base["y0"], 4),
        "n_total": int(n),
        "n_low_q_lt_025": int(np.sum(q_vals < 0.25)),
    }

def main():
    d = np.load(os.path.join(DATA_DIR, "gmn_corpus.npz"))
    orb_est, rad_est = load_iau_mdc(established_only=True)

    gold = (
        d["beg_fov"] & d["end_fov"]
        & (d["qc"] >= 20.0) & (d["num_stat"] >= 3) & (d["fit_err"] < 60.0)
        & (d["v_init"] >= 11.0) & (d["v_init"] <= 73.0)
        & (d["ht_beg"] >= 60.0) & (d["ht_beg"] <= 150.0)
        & (d["ht_end"] >= 30.0) & (d["ht_end"] <= 120.0)
        & (d["ht_beg"] > d["ht_end"] + 2.0)
        & (d["elev"] >= 15.0)
        & (d["mass_kg"] > 1e-9)
        & (d["q"] > 0.005) & (d["q"] <= 1.05)
        & (d["e"] >= 0.0) & (d["e"] <= 1.05)
        & np.isfinite(d["f_param"]) & (d["f_param"] >= 0.0) & (d["f_param"] <= 1.0)
        & np.isfinite(d["tj"])
    )
    spor = gold & (d["iau_no"] == -1)
    idx = np.nonzero(spor)[0]
    N = len(idx)

    vi = d["v_init"][idx].astype(np.float64)
    vg = d["v_geo"][idx].astype(np.float64)
    hb = d["ht_beg"][idx].astype(np.float64)
    f_par = d["f_param"][idx].astype(np.float64)
    logm = np.log10(d["mass_kg"][idx].astype(np.float64))
    cos_zr = np.sin(np.radians(d["elev"][idx].astype(np.float64)))
    q = d["q"][idx].astype(np.float64)
    e = d["e"][idx].astype(np.float64)
    a = d["a"][idx].astype(np.float64)
    incl = d["incl"][idx].astype(np.float64)
    peri = d["peri"][idx].astype(np.float64)
    node = d["node"][idx].astype(np.float64)
    ra = d["ra_geo"][idx].astype(np.float64)
    dec = d["dec_geo"][idx].astype(np.float64)
    sl = d["sol_lon"][idx].astype(np.float64)
    tj = d["tj"][idx].astype(np.float64)
    num_stat = d["num_stat"][idx]
    qc = d["qc"][idx].astype(np.float64)
    fit_err = d["fit_err"][idx].astype(np.float64)

    a_eff = np.where((a > 0) & np.isfinite(a), a, 200.0)
    kb = log10_rho(hb) + 2.5 * np.log10(vi * 1e5) - 0.5 * np.log10(cos_zr)
    res_kb = fit_high_q_baseline(vi, logm, cos_zr, kb, q, q_ref=0.50)
    res_hb = fit_high_q_baseline(vi, logm, cos_zr, hb, q, q_ref=0.50)

    dd_est, rad_est_flag = compute_min_dd_and_rad(q, e, incl, peri, node, ra, dec, vg, sl, orb_est, rad_est, rad_deg=15.0, dv_max=6.0, dsl_max=20.0)
    m_est_purged = (dd_est >= 0.15) & (~rad_est_flag)
    m_ultra_clean = m_est_purged & (num_stat >= 4) & (qc >= 30.0) & (fit_err < 30.0)
    m_ultra_spor = (num_stat >= 4) & (qc >= 30.0) & (fit_err < 30.0)
    print(f"Ultra-strict (num_stat>=4, qc>=30, fit_err<30\"): spor={np.sum(m_ultra_spor):,}, est-purged={np.sum(m_ultra_clean):,}", flush=True)

    # 1. Cometary regime (a >= 2.5 AU) exponential-cliff fit + Arrhenius-Kepler ODE fit
    com_bins = [
        ("2.5-4.0", 2.5, 4.0),
        ("4.0-7.0", 4.0, 7.0),
        ("7.0-15.0", 7.0, 15.0),
        ("15.0-40.0", 15.0, 40.0),
        (">=40/hyp", 40.0, 500.0),
    ]
    cometary_results = {}
    for dname, dmask in [
        ("cometary_L0_sporadics", np.ones(N, dtype=bool)),
        ("cometary_L1_est_purged", m_est_purged),
        ("cometary_retrograde_L0", incl > 90.0),
        ("cometary_retrograde_L1_purged", m_est_purged & (incl > 90.0)),
        ("cometary_ultra_strict_L0", m_ultra_spor),
    ]:
        print(f"\n=== {dname} (N={np.sum(dmask & (a_eff >= 2.5)):,}) ===")
        rows = []
        a_meds, q15s, q15_errs, q25s, q25_errs = [], [], [], [], []
        for label, alo, ahi in com_bins:
            m = dmask & (a_eff >= alo) & (a_eff < ahi)
            b = boot_exp_cliff(q[m], res_kb[m], n_boot=200, seed=123)
            if b is None:
                continue
            med_a = float(np.median(a_eff[m & (q < 0.30)]))
            row = {"a_bin": label, "med_a_lowq": round(med_a, 2), **b}
            rows.append(row)
            print(f"  a={label:9s} (med={med_a:5.1f} AU, N<0.25={b['n_low_q_lt_025']:4d}): q_015={b['q_015']:.3f} [{b['q_015_ci95'][0]:.3f},{b['q_015_ci95'][1]:.3f}] | q_025={b['q_025']:.3f} [{b['q_025_ci95'][0]:.3f},{b['q_025_ci95'][1]:.3f}] | q_scale={b['q_scale']:.3f}")
            a_meds.append(med_a)
            q15s.append(b["q_015"])
            q15_errs.append(max(0.005, (b["q_015_ci95"][1] - b["q_015_ci95"][0]) / 3.92))
            q25s.append(b["q_025"])
            q25_errs.append(max(0.005, (b["q_025_ci95"][1] - b["q_025_ci95"][0]) / 3.92))
        fit15 = fit_arrhenius_model(np.array(a_meds), np.array(q15s), np.array(q15_errs)) if len(a_meds) >= 4 else None
        fit25 = fit_arrhenius_model(np.array(a_meds), np.array(q25s), np.array(q25_errs)) if len(a_meds) >= 4 else None
        if fit15:
            print(f"  -> Arrhenius fit q_015(a): Ea = {fit15['Ea_kJ_mol']} kJ/mol ({fit15['Ea_eV']} eV, 1s={fit15['Ea_1sigma_kJ_mol']}), chi2={fit15['chi2_arrhenius']} vs null={fit15['chi2_constant_q_null']} | pred={fit15['q_pred_arrhenius']} vs obs={fit15['q_obs']}")
        if fit25:
            print(f"  -> Arrhenius fit q_025(a): Ea = {fit25['Ea_kJ_mol']} kJ/mol ({fit25['Ea_eV']} eV, 1s={fit25['Ea_1sigma_kJ_mol']}), chi2={fit25['chi2_arrhenius']} vs null={fit25['chi2_constant_q_null']} | pred={fit25['q_pred_arrhenius']} vs obs={fit25['q_obs']}")
        cometary_results[dname] = {"bins": rows, "arrhenius_q015": fit15, "arrhenius_q025": fit25}

    # 2. Ultra-strict head-to-head matched tests (num_stat>=4, qc>=30, fit_err<30")
    print("\n=== ULTRA-STRICT (num_stat>=4, qc>=30, fit_err<30\") MATCHED TESTS (q=[0.10, 0.20)) ===")
    ultra_tests = {}
    for tname, base_m, a_s, a_l in [
        ("ultra_est_purged_35_50", m_ultra_clean & (vi >= 35) & (vi <= 50) & (logm >= -6) & (logm <= -4), 4.0, 10.0),
        ("ultra_est_purged_retro_50_65", m_ultra_clean & (incl > 90) & (vi >= 50) & (vi <= 65) & (logm >= -6) & (logm <= -4), 4.0, 10.0),
        ("ultra_spor_retro_50_65", m_ultra_spor & (incl > 90) & (vi >= 50) & (vi <= 65) & (logm >= -6) & (logm <= -4), 4.0, 10.0),
        ("ultra_spor_35_50", m_ultra_spor & (vi >= 35) & (vi <= 50) & (logm >= -6) & (logm <= -4), 2.5, 10.0),
    ]:
        bi = np.nonzero(base_m)[0]
        if len(bi) < 80 or np.sum(q[bi] >= 0.45) < 30:
            print(f"  {tname}: too few ({len(bi)})")
            continue
        rkb_loc = np.full(N, np.nan)
        rhb_loc = np.full(N, np.nan)
        rkb_loc[bi] = fit_high_q_baseline(vi[bi], logm[bi], cos_zr[bi], kb[bi], q[bi], q_ref=0.45)
        rhb_loc[bi] = fit_high_q_baseline(vi[bi], logm[bi], cos_zr[bi], hb[bi], q[bi], q_ref=0.45)
        mq = base_m & (q >= 0.10) & (q < 0.20)
        ms = mq & (a_eff < a_s)
        ml = mq & (a_eff >= a_l)
        if np.sum(ms) < 8 or np.sum(ml) < 8:
            print(f"  {tname}: too few in q=[0.10,0.20) ({np.sum(ms)} vs {np.sum(ml)})")
            continue
        _, p_kb = mannwhitneyu(rkb_loc[ms], rkb_loc[ml], alternative="greater")
        _, p_hb = mannwhitneyu(rhb_loc[ms], rhb_loc[ml], alternative="less")
        _, p_f = mannwhitneyu(f_par[ms], f_par[ml], alternative="less")
        rho, p_rho = spearmanr(a_eff[mq], rkb_loc[mq])
        ultra_tests[tname] = {
            "n_short": int(np.sum(ms)), "n_long": int(np.sum(ml)),
            "short_res_kb": round(float(np.median(rkb_loc[ms])), 4), "long_res_kb": round(float(np.median(rkb_loc[ml])), 4),
            "diff_res_kb": round(float(np.median(rkb_loc[ms]) - np.median(rkb_loc[ml])), 4),
            "short_res_hb": round(float(np.median(rhb_loc[ms])), 2), "long_res_hb": round(float(np.median(rhb_loc[ml])), 2),
            "short_f": round(float(np.median(f_par[ms])), 4), "long_f": round(float(np.median(f_par[ml])), 4),
            "p_res_kb": float(f"{p_kb:.3e}"), "p_res_hb": float(f"{p_hb:.3e}"), "p_f": float(f"{p_f:.3e}"),
            "spearman_rho": round(float(rho), 4), "spearman_p": float(f"{p_rho:.3e}"),
        }
        print(f"  {tname:30s}: N=({np.sum(ms):3d} vs {np.sum(ml):3d}) | d_res_KB={ultra_tests[tname]['diff_res_kb']:+.3f} (p={p_kb:.2e}) | res_Hb=({ultra_tests[tname]['short_res_hb']:+.1f} vs {ultra_tests[tname]['long_res_hb']:+.1f}, p={p_hb:.2e}) | F=({ultra_tests[tname]['short_f']:.3f} vs {ultra_tests[tname]['long_f']:.3f}, p={p_f:.2e}) | rho={rho:+.3f} (p={p_rho:.2e})")

    # Merge into results/ablation_redteam_and_law.json
    out_path = os.path.join(RES_DIR, "ablation_redteam_and_law.json")
    with open(out_path) as f:
        data = json.load(f)
    data["cometary_exponential_cliff_and_arrhenius"] = cometary_results
    data["ultra_strict_matched_tests"] = ultra_tests
    with open(out_path, "w") as f:
        json.dump(data, f, indent=2)
    print(f"\nUpdated {out_path}", flush=True)

if __name__ == "__main__":
    main()
