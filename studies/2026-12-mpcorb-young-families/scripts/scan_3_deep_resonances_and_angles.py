#!/usr/bin/env python3
"""Scan 3: Multi-scale resonance scan (2-body & 3-body) + deep dive into a=2.41875 spike & a=[3.10,3.20) 2*peri anomaly."""
import os
import json
import numpy as np
from scipy.ndimage import median_filter
from scan_1_mmr_and_angles import identify_resonance, a_to_n, n_to_a

DATA_DIR = "/Users/adaboost/.gemini/antigravity/scratch/corpus-breakthrough-swarm/corpora/mpcorb"
NPZ_PATH = os.path.join(DATA_DIR, "mpcorb_parsed.npz")

def multiscale_resonance_scan(data):
    a = data["a"]
    e = data["e"]
    incl = data["incl"]
    H = data["H"]
    sec = data["section"]

    # Scan Main Belt at da = 0.001 AU with wide background window (0.06 AU = 61 bins)
    # Exclude major well-known Kirkwood gaps by annotating them, and look for BOTH sharp voids and sharp spikes
    # in All MB, High-e MB (e > 0.18), High-i MB (i > 12), and Bright MB (H < 16)
    subsets = [
        ("Main Belt ALL", (a >= 2.05) & (a <= 3.45) & (sec <= 1), 0.001, 61),
        ("Main Belt FINE", (a >= 2.05) & (a <= 3.45) & (sec <= 1), 0.00025, 121),
        ("Main Belt High-e (e>0.20)", (a >= 2.05) & (a <= 3.45) & (e > 0.20) & (sec <= 1), 0.001, 61),
        ("Main Belt High-i (i>15)", (a >= 2.05) & (a <= 3.45) & (incl > 15.0) & (sec <= 1), 0.002, 51),
        ("Hungaria (1.78-2.02)", (a >= 1.78) & (a <= 2.02) & (sec <= 1), 0.0005, 51),
        ("Cybele+Outer (3.25-3.85)", (a >= 3.25) & (a <= 3.85) & (sec <= 1), 0.002, 51),
    ]
    results = {}
    for name, mask, da, bg_w in subsets:
        a_sub = a[mask]
        H_sub = H[mask]
        sec_sub = sec[mask]
        a_min, a_max = float(np.min(a_sub)), float(np.max(a_sub))
        bins = np.arange(a_min, a_max + da, da)
        centers = 0.5 * (bins[:-1] + bins[1:])
        cnt, _ = np.histogram(a_sub, bins=bins)
        cnt_num, _ = np.histogram(a_sub[sec_sub == 0], bins=bins)
        cnt_b, _ = np.histogram(a_sub[(~np.isnan(H_sub)) & (H_sub < 16.0)], bins=bins)

        bg = median_filter(cnt.astype(float), size=bg_w, mode="nearest")
        bg_num = median_filter(cnt_num.astype(float), size=bg_w, mode="nearest")
        bg_b = median_filter(cnt_b.astype(float), size=bg_w, mode="nearest")

        z = (cnt - bg) / np.sqrt(np.maximum(bg, 1.0))
        z_num = (cnt_num - bg_num) / np.sqrt(np.maximum(bg_num, 1.0))
        z_b = (cnt_b - bg_b) / np.sqrt(np.maximum(bg_b, 1.0))

        # Find sharp local voids AND spikes (comparing to local median AND checking narrowness)
        feats = []
        used = np.zeros(len(z), dtype=bool)
        for idx in np.argsort(-np.abs(z)):
            if abs(z[idx]) < 8.0 or bg[idx] < 25:
                continue
            if used[idx]:
                continue
            lo, hi = max(0, idx - 4), min(len(z), idx + 5)
            used[lo:hi] = True
            a_c = float(centers[idx])
            # Skip the 5 giant Kirkwood gaps (4:1=2.065, 3:1=2.501, 5:2=2.824, 7:3=2.957, 2:1=3.277)
            if any(abs(a_c - kg) < 0.015 for kg in [2.065, 2.501, 2.824, 2.957, 3.277]):
                continue
            matches = identify_resonance(a_c, tol_a=max(0.0012, 2.5 * da))
            feats.append({
                "a": round(a_c, 6),
                "type": "SPIKE" if z[idx] > 0 else "VOID",
                "cnt": int(cnt[idx]),
                "bg": round(float(bg[idx]), 1),
                "ratio": round(float(cnt[idx] / max(bg[idx], 1.0)), 3),
                "z": round(float(z[idx]), 2),
                "z_num": round(float(z_num[idx]), 2),
                "z_H16": round(float(z_b[idx]), 2),
                "matches": matches[:3],
            })
            if len(feats) >= 25:
                break

        print(f"\n=== MULTISCALE RESONANCE SCAN: {name} (da={da}, bg_w={bg_w}, N={len(a_sub):,}) ===")
        for f in feats[:20]:
            print(f"  a={f['a']:.5f} {f['type']:5s} cnt={f['cnt']:5d} bg={f['bg']:6.1f} rat={f['ratio']:.2f} "
                  f"z={f['z']:+7.2f} z_num={f['z_num']:+6.2f} z_H16={f['z_H16']:+6.2f} | {', '.join(f['matches'][:2])}")
        results[name] = feats
    return results

def inspect_two_early_signals(data):
    a, e, incl = data["a"], data["e"], data["incl"]
    node, peri, H = data["node"], data["peri"], data["H"]
    readable, desig, sec = data["readable"], data["desig"], data["section"]

    # 1. Inspect a = 2.41875 spike!
    print("\n=== DEEP DIVE 1: a = 2.41875 SPIKE ===")
    m_sp = (a >= 2.4180) & (a <= 2.4195)
    print(f"Total in [2.4180, 2.4195]: {np.sum(m_sp):,}")
    # Check if concentrated in (e, i) — i.e., is it a family/cluster or a resonance across all (e, i)?
    e_sp, i_sp = e[m_sp], incl[m_sp]
    H_sp = H[m_sp]
    # Histogram of inclination in 1-deg bins
    ic, ib = np.histogram(i_sp, bins=np.arange(0, 30, 1.0))
    top_i = np.argsort(-ic)[:5]
    print("  Top inclination bins (1-deg) inside a=[2.4180, 2.4195]:")
    for k in top_i:
        print(f"    i=[{ib[k]:.0f},{ib[k+1]:.0f}) deg: {ic[k]} asteroids")
    # Compare with adjacent control bins [2.415, 2.4165] and [2.421, 2.4225]
    m_ctrl = ((a >= 2.4150) & (a <= 2.4165)) | ((a >= 2.4210) & (a <= 2.4225))
    ic_ctrl, _ = np.histogram(incl[m_ctrl], bins=np.arange(0, 30, 1.0))
    excess_i = ic - 0.5 * ic_ctrl
    kmax = np.argmax(excess_i)
    print(f"  Max excess inclination bin: i=[{ib[kmax]:.0f},{ib[kmax+1]:.0f}) deg: {ic[kmax]} vs ctrl {0.5*ic_ctrl[kmax]:.1f} (excess={excess_i[kmax]:+.1f})")
    # Print brightest members in that excess (a, i) box
    m_box = m_sp & (incl >= ib[kmax]) & (incl < ib[kmax+1])
    h_box = H[m_box]
    ord_b = np.argsort(np.where(np.isnan(h_box), 99, h_box))
    idx_box = np.where(m_box)[0][ord_b[:10]]
    print("  Brightest 10 objects in excess (a, i) box:")
    for j in idx_box:
        print(f"    {str(readable[j] or desig[j]):24s} H={H[j]:.2f} a={a[j]:.5f} e={e[j]:.4f} i={incl[j]:.3f} node={node[j]:.1f} peri={peri[j]:.1f}")

    # 2. Inspect a = [3.10, 3.20) 2*peri alignment in H < 15!
    print("\n=== DEEP DIVE 2: a = [3.10, 3.20) 2*peri ALIGNMENT (H < 15) ===")
    m_p = (data["epoch"] == "K2669") & (~np.isnan(H)) & (H < 15.0) & (a >= 3.05) & (a <= 3.25)
    # Break down by inclination and eccentricity to see WHERE the 2*peri signal lives!
    for i0, i1 in [(0, 4), (4, 8), (8, 12), (12, 16), (16, 22), (22, 35)]:
        m_sub = m_p & (incl >= i0) & (incl < i1)
        cnt = int(np.sum(m_sub))
        if cnt < 30:
            continue
        p_rad = np.deg2rad(peri[m_sub])
        c2 = np.mean(np.exp(2j * p_rad))
        R2 = np.abs(c2)
        Z2 = cnt * R2**2
        ang2 = (0.5 * np.rad2deg(np.angle(c2))) % 180
        print(f"  i=[{i0:2d},{i1:2d}) N={cnt:5d} | R_2peri={R2:.4f} Z_2peri={Z2:6.2f} peak_peri={ang2:5.1f}d (and {ang2+180:5.1f}d)")

    # Also check ALL Main Belt (H < 15) in 2D (a, i) grid for 2*peri!
    print("\n  2D (a, i) scan for 2*peri (Kozai) in H < 15 across entire Main Belt:")
    m_h15 = (data["epoch"] == "K2669") & (~np.isnan(H)) & (H < 15.0)
    for a0 in np.arange(2.1, 3.4, 0.1):
        for i0, i1 in [(0, 5), (5, 10), (10, 15), (15, 22), (22, 35)]:
            ms = m_h15 & (a >= a0) & (a < a0 + 0.1) & (incl >= i0) & (incl < i1)
            cnt = int(np.sum(ms))
            if cnt < 50:
                continue
            p_rad = np.deg2rad(peri[ms])
            c2 = np.mean(np.exp(2j * p_rad))
            Z2 = cnt * np.abs(c2)**2
            if Z2 > 10.0:
                ang2 = (0.5 * np.rad2deg(np.angle(c2))) % 180
                print(f"    a=[{a0:.1f},{a0+0.1:.1f}) i=[{i0:2d},{i1:2d}) N={cnt:4d} | Z_2peri={Z2:6.1f} peak_peri={ang2:5.1f}d")

def main():
    data = np.load(NPZ_PATH)
    res = multiscale_resonance_scan(data)
    inspect_two_early_signals(data)
    with open(os.path.join(DATA_DIR, "scan3_resonances.json"), "w") as f:
        json.dump(res, f, indent=2)

if __name__ == "__main__":
    main()
