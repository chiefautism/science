#!/usr/bin/env python3
"""Calibrated Red-Team Attacks 1 & 2: Established-shower D_D<0.25 purge, ALL-MDC D_D<0.12 purge,
low-q solar-longitude window exclusion, exact velocity/mass matching, and ultra-strict error control."""
import json
import os
import sys
import numpy as np
from scipy.stats import mannwhitneyu, spearmanr

sys.path.insert(0, os.path.dirname(__file__))
from orbit_metrics import d_drummond

BASE_DIR = os.path.join(os.path.dirname(__file__), "..")
DATA_DIR = os.path.join(BASE_DIR, "data")

ALT_KM = np.array([60, 65, 70, 75, 80, 85, 90, 95, 100, 105, 110, 115, 120, 125, 130, 140, 150], dtype=np.float64)
LOG10_RHO_CGS = np.array([
    -6.509, -6.787, -7.082, -7.399, -7.734, -8.085, -8.466, -8.856,
    -9.251, -9.633, -10.013, -10.368, -10.653, -10.893, -11.091, -11.417, -11.683
], dtype=np.float64)

def log10_rho(h_km):
    return np.interp(h_km, ALT_KM, LOG10_RHO_CGS)

def ang_sep_deg(ra1, dec1, ra2, dec2):
    r1, d1 = np.radians(ra1), np.radians(dec1)
    r2, d2 = np.radians(ra2), np.radians(dec2)
    c = np.sin(d1) * np.sin(d2) + np.cos(d1) * np.cos(d2) * np.cos(r1 - r2)
    return np.degrees(np.arccos(np.clip(c, -1.0, 1.0)))

def circ_diff_deg(a, b):
    d = np.abs(a - b) % 360.0
    return np.minimum(d, 360.0 - d)

def load_iau_mdc(established_only=False):
    with open(os.path.join(DATA_DIR, "iau_mdc_2026.json")) as f:
        rows = json.load(f)
    orb_list, rad_list = [], []
    seen_orb = set()
    for r in rows:
        if established_only and str(r.get("status", "")) != "1":
            continue
        q = r.get("q", np.nan)
        e = r.get("e", np.nan)
        a = r.get("a", np.nan)
        inc = r.get("incl", np.nan)
        peri = r.get("peri", np.nan)
        node = r.get("node", np.nan)
        if (not np.isfinite(e)) and np.isfinite(q) and np.isfinite(a) and a > 0:
            e = 1.0 - q / a
        if np.all(np.isfinite([q, e, inc, peri, node])) and 0 < q < 1.2 and 0 <= e <= 1.2:
            key = (round(q, 2), round(e, 2), round(inc, 1), round(peri, 1), round(node, 1))
            if key not in seen_orb:
                seen_orb.add(key)
                orb_list.append((q, e, inc, peri, node))
        ra = r.get("ra", np.nan)
        dec = r.get("dec", np.nan)
        vg = r.get("vg", np.nan)
        sl = r.get("sol_lon", np.nan)
        if np.all(np.isfinite([ra, dec, vg, sl])) and vg > 0:
            rad_list.append((ra, dec, vg, sl))
    return np.array(orb_list, dtype=np.float64), np.array(rad_list, dtype=np.float64)

def compute_min_dd_and_rad(q, e, incl, peri, node, ra, dec, vg, sl, orb_mdc, rad_mdc, rad_deg=15.0, dv_max=6.0, dsl_max=20.0):
    N = len(q)
    min_dd = np.full(N, 99.0, dtype=np.float32)
    near_rad = np.zeros(N, dtype=np.bool_)
    chunk = 2500
    oq, oe, oi, ow, oom = orb_mdc[:, 0], orb_mdc[:, 1], orb_mdc[:, 2], orb_mdc[:, 3], orb_mdc[:, 4]
    rra, rdec, rvg, rsl = rad_mdc[:, 0], rad_mdc[:, 1], rad_mdc[:, 2], rad_mdc[:, 3]
    for s in range(0, N, chunk):
        t = min(N, s + chunk)
        dd_mat = d_drummond(
            q[s:t, None], e[s:t, None], incl[s:t, None], peri[s:t, None], node[s:t, None],
            oq[None, :], oe[None, :], oi[None, :], ow[None, :], oom[None, :]
        )
        min_dd[s:t] = np.min(dd_mat, axis=1).astype(np.float32)
        dsl = circ_diff_deg(sl[s:t, None], rsl[None, :])
        dvg = np.abs(vg[s:t, None] - rvg[None, :])
        cand = (dsl < dsl_max) & (dvg < dv_max)
        if np.any(cand):
            sep = ang_sep_deg(ra[s:t, None], dec[s:t, None], rra[None, :], rdec[None, :])
            near_rad[s:t] = np.any(cand & (sep < rad_deg), axis=1)
    return min_dd, near_rad

def fit_high_q_baseline(vi, logm, cos_zr, y, q, q_ref=0.50):
    ref = (q >= q_ref)
    lvi = np.log10(vi)
    lcz = np.log10(cos_zr)
    def feat(lv, lm, lc):
        return np.column_stack([
            np.ones(len(lv)), lv, lv**2, lv**3, lm, lm**2, lc, lc**2,
            lv * lm, lv * lc, lm * lc, (lv**2) * lm,
        ])
    coef, _, _, _ = np.linalg.lstsq(feat(lvi[ref], logm[ref], lcz[ref]), y[ref], rcond=None)
    return y - feat(lvi, logm, lcz) @ coef

def main():
    d = np.load(os.path.join(DATA_DIR, "gmn_corpus.npz"))
    orb_est, rad_est = load_iau_mdc(established_only=True)
    orb_all, rad_all = load_iau_mdc(established_only=False)
    print(f"Established MDC: {len(orb_est)} unique orbits, {len(rad_est)} radiants")
    print(f"All MDC:         {len(orb_all)} unique orbits, {len(rad_all)} radiants", flush=True)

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
    vg_err = d["v_geo_err"][idx].astype(np.float64)
    hb = d["ht_beg"][idx].astype(np.float64)
    he = d["ht_end"][idx].astype(np.float64)
    f_par = d["f_param"][idx].astype(np.float64)
    mass = d["mass_kg"][idx].astype(np.float64)
    logm = np.log10(mass)
    elev = d["elev"][idx].astype(np.float64)
    cos_zr = np.sin(np.radians(elev))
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

    # Effective a: if a <= 0 (e >= 1 slightly hyperbolic due to v_err), map to 200 AU (long-period)
    a_eff = np.where((a > 0) & np.isfinite(a), a, 200.0)
    kb = log10_rho(hb) + 2.5 * np.log10(vi * 1e5) - 0.5 * np.log10(cos_zr)
    ke = log10_rho(he) + 2.5 * np.log10(vi * 1e5) - 0.5 * np.log10(cos_zr)

    res_kb = fit_high_q_baseline(vi, logm, cos_zr, kb, q, q_ref=0.50)
    res_hb = fit_high_q_baseline(vi, logm, cos_zr, hb, q, q_ref=0.50)
    res_f = fit_high_q_baseline(vi, logm, cos_zr, f_par, q, q_ref=0.50)

    print("Computing established-shower D_D & radiant proximity...", flush=True)
    dd_est, rad_est_flag = compute_min_dd_and_rad(q, e, incl, peri, node, ra, dec, vg, sl, orb_est, rad_est, rad_deg=15.0, dv_max=6.0, dsl_max=20.0)
    print("Computing ALL-MDC D_D & tight radiant proximity...", flush=True)
    dd_all, rad_all_flag = compute_min_dd_and_rad(q, e, incl, peri, node, ra, dec, vg, sl, orb_all, rad_all, rad_deg=10.0, dv_max=4.0, dsl_max=15.0)

    in_lowq_win = (
        ((sl >= 250) & (sl <= 270)) |
        ((sl >= 110) & (sl <= 145)) |
        ((sl >= 65) & (sl <= 95)) |
        ((sl >= 190) & (sl <= 255)) |
        ((sl >= 278) & (sl <= 288))
    )

    # Define clean masks
    m_est_dd25 = (dd_est >= 0.25) & (~rad_est_flag)
    m_est_dd15 = (dd_est >= 0.15) & (~rad_est_flag)
    m_all_dd12 = (dd_all >= 0.12) & (~rad_all_flag)
    m_clean = m_est_dd15 & m_all_dd12  # No established shower within 0.15/15deg, no working shower within 0.12/10deg
    m_clean_nowin = m_clean & (~in_lowq_win)
    m_ultra = m_clean & (num_stat >= 4) & (qc >= 30.0) & (fit_err < 30.0) & (vg_err < 0.5)

    print(f"\nSample sizes:")
    print(f"  L0 GMN sporadics (iau=-1):                       {N:7,d}")
    print(f"  L1 Est-MDC D_D>=0.25 & !rad(15d,6km/s):          {np.sum(m_est_dd25):7,d} ({100*np.mean(m_est_dd25):.1f}%)")
    print(f"  L2 Est-MDC D_D>=0.15 & All-MDC D_D>=0.12:        {np.sum(m_clean):7,d} ({100*np.mean(m_clean):.1f}%)")
    print(f"  L3 L2 + exclude all major low-q sol_lon windows: {np.sum(m_clean_nowin):7,d} ({100*np.mean(m_clean_nowin):.1f}%)")
    print(f"  L4 L2 + ultra-strict (nstat>=4,qc>=30,err<30,vg_err<0.5): {np.sum(m_ultra):7,d} ({100*np.mean(m_ultra):.1f}%)")

    # Test 1: q-profiles by semi-major axis a under L2 (m_clean)
    a_bins = [(0.5, 1.5), (1.5, 2.5), (2.5, 4.0), (4.0, 10.0), (10.0, 50.0), (50.0, 500.0)]
    q_edges = [0.02, 0.08, 0.12, 0.16, 0.20, 0.26, 0.35, 0.50, 0.75, 1.02]

    print("\n================ TEST 1: FULL q-PROFILE BY SEMI-MAJOR AXIS a (L2 CLEAN PURGED) ================")
    for alo, ahi in a_bins:
        cm = m_clean & (a_eff >= alo) & (a_eff < ahi)
        lbl = f"[{alo},{ahi})" if ahi < 500 else "[>=50/hyp]"
        print(f"\n  a in {lbl} AU (N={np.sum(cm):,}, med_vi={np.median(vi[cm]):.1f})")
        for lo, hi in zip(q_edges[:-1], q_edges[1:]):
            m = cm & (q >= lo) & (q < hi)
            n = int(np.sum(m))
            if n < 15:
                continue
            print(f"    q=[{lo:.2f},{hi:.2f}) N={n:5d} | K_B={np.median(kb[m]):.3f} (res={np.median(res_kb[m]):+.3f}) | res_Hb={np.median(res_hb[m]):+5.2f}km | F={np.median(f_par[m]):.3f} (res={np.median(res_f[m]):+.3f}) | vi={np.median(vi[m]):4.1f} | iron>8={np.mean(kb[m]>8.0):.3f}")

    # Test 2: EXACT VELOCITY & MASS MATCHED OVERLAP (35<=v<=50, -6<=logm<=-4) across ALL purge levels!
    for wname, vlo, vhi in [("35-50 km/s", 35.0, 50.0), ("40-55 km/s", 40.0, 55.0), ("50-65 km/s", 50.0, 65.0)]:
        print(f"\n================ TEST 2: EXACT MATCHED WINDOW v=[{wname}], -6<=logm<=-4 (L2 CLEAN) ================")
        wmask = m_clean & (vi >= vlo) & (vi <= vhi) & (logm >= -6.0) & (logm <= -4.0)
        # Local baseline inside this exact window at q >= 0.40
        wi = np.nonzero(wmask)[0]
        if len(wi) < 200 or np.sum(q[wi] >= 0.40) < 50:
            print("  Too few meteors")
            continue
        r_kb_w = np.full(N, np.nan)
        r_hb_w = np.full(N, np.nan)
        r_f_w = np.full(N, np.nan)
        r_kb_w[wi] = fit_high_q_baseline(vi[wi], logm[wi], cos_zr[wi], kb[wi], q[wi], q_ref=0.40)
        r_hb_w[wi] = fit_high_q_baseline(vi[wi], logm[wi], cos_zr[wi], hb[wi], q[wi], q_ref=0.40)
        r_f_w[wi] = fit_high_q_baseline(vi[wi], logm[wi], cos_zr[wi], f_par[wi], q[wi], q_ref=0.40)

        for qlo, qhi in [(0.02, 0.10), (0.10, 0.20), (0.20, 0.30), (0.30, 0.50), (0.50, 1.00)]:
            print(f"  -- q=[{qlo:.2f}, {qhi:.2f}) --")
            for alo, ahi in [(0.5, 1.5), (1.5, 2.5), (2.5, 4.0), (4.0, 10.0), (10.0, 500.0)]:
                m = wmask & (q >= qlo) & (q < qhi) & (a_eff >= alo) & (a_eff < ahi)
                n = int(np.sum(m))
                if n < 10:
                    continue
                lbl = f"[{alo:4.1f},{ahi:5.1f})" if ahi < 500 else "[>=10 AU]  "
                print(f"    a={lbl} N={n:4d} | raw_KB={np.median(kb[m]):.3f} (res={np.median(r_kb_w[m]):+.3f}) | raw_Hb={np.median(hb[m]):5.2f} (res={np.median(r_hb_w[m]):+5.2f}) | F={np.median(f_par[m]):.3f} | vi={np.median(vi[m]):4.1f} | lm={np.median(logm[m]):5.2f} | i={np.median(incl[m]):4.1f}")

    # Test 3: Robustness across L1, L2, L3 (no low-q windows), L4 (ultra-strict) at q=[0.10, 0.20) & v=[35, 50]
    print("\n================ TEST 3: ROBUSTNESS ACROSS PURGE & QUALITY LEVELS (q=[0.10, 0.20), 35<=v<=50, -6<=logm<=-4) ================")
    for lname, lmask in [
        ("L0_GMN_spor", np.ones(N, dtype=bool)),
        ("L1_Est_DD25", m_est_dd25),
        ("L2_Clean_All", m_clean),
        ("L3_NoLowQWin", m_clean_nowin),
        ("L4_UltraStrict", m_ultra),
    ]:
        base = lmask & (q >= 0.10) & (q < 0.20) & (vi >= 35.0) & (vi <= 50.0) & (logm >= -6.0) & (logm <= -4.0)
        s_a = base & (a_eff < 2.5)
        m_a = base & (a_eff >= 2.5) & (a_eff < 6.0)
        l_a = base & (a_eff >= 6.0)
        if np.sum(s_a) >= 5 and np.sum(l_a) >= 5:
            _, p_raw = mannwhitneyu(kb[s_a], kb[l_a], alternative="greater")
            _, p_res = mannwhitneyu(res_kb[s_a], res_kb[l_a], alternative="greater")
            _, p_hb = mannwhitneyu(hb[s_a], hb[l_a], alternative="less")
            print(f"  {lname:15s}: short(a<2.5, N={np.sum(s_a):4d}) KB={np.median(kb[s_a]):.3f}(res={np.median(res_kb[s_a]):+.3f}, Hb={np.median(hb[s_a]):5.2f}, vi={np.median(vi[s_a]):4.1f}) "
                  f"| mid(2.5-6, N={np.sum(m_a):4d}) KB={np.median(kb[m_a]):.3f} "
                  f"| long(a>=6, N={np.sum(l_a):4d}) KB={np.median(kb[l_a]):.3f}(res={np.median(res_kb[l_a]):+.3f}, Hb={np.median(hb[l_a]):5.2f}, vi={np.median(vi[l_a]):4.1f}) "
                  f"| p_KB={p_raw:.2e}, p_res={p_res:.2e}, p_Hb={p_hb:.2e}")
        else:
            print(f"  {lname:15s}: too few (short={np.sum(s_a)}, long={np.sum(l_a)})")

    # Test 4: ALSO check q=[0.02, 0.10) at v=[40, 60] for a < 4 vs a >= 10!
    print("\n================ TEST 4: EXTREME LOW-q (q=[0.02, 0.10)) BY SEMI-MAJOR AXIS (40<=v<=60, L2 CLEAN vs L4 ULTRA) ================")
    for lname, lmask in [("L2_Clean_All", m_clean), ("L4_UltraStrict", m_ultra)]:
        print(f"  [{lname}]")
        base = lmask & (q >= 0.02) & (q < 0.10) & (vi >= 40.0) & (vi <= 60.0)
        for alo, ahi in [(0.5, 2.0), (2.0, 4.0), (4.0, 10.0), (10.0, 50.0), (50.0, 500.0)]:
            m = base & (a_eff >= alo) & (a_eff < ahi)
            n = int(np.sum(m))
            if n < 5:
                continue
            lbl = f"[{alo:4.1f},{ahi:5.1f})" if ahi < 500 else "[>=50/hyp]"
            print(f"    a={lbl} N={n:4d} | raw_KB={np.median(kb[m]):.3f} (res={np.median(res_kb[m]):+.3f}) | raw_Hb={np.median(hb[m]):5.2f} (res={np.median(res_hb[m]):+5.2f}) | F={np.median(f_par[m]):.3f} | vi={np.median(vi[m]):4.1f} | i={np.median(incl[m]):4.1f}")

if __name__ == "__main__":
    main()
