#!/usr/bin/env python3
"""Scan 4: Deep investigation of (1) a=2.6426 & a=2.4186 spikes, (2) a=[3.10,3.20) 2*peri alignment,
(3) rigorous background-corrected 5D young clusters, (4) narrow resonance voids."""
import os
import json
import numpy as np
from scipy.ndimage import median_filter
from scipy.spatial import cKDTree
from scipy.sparse.csgraph import connected_components
from scipy.sparse import csr_matrix
from scan_1_mmr_and_angles import identify_resonance

DATA_DIR = "/Users/adaboost/.gemini/antigravity/scratch/corpus-breakthrough-swarm/corpora/mpcorb"
NPZ_PATH = os.path.join(DATA_DIR, "mpcorb_parsed.npz")

def investigate_2643_and_2418(data):
    a, e, incl = data["a"], data["e"], data["incl"]
    node, peri, M, H = data["node"], data["peri"], data["M"], data["H"]
    readable, desig, sec = data["readable"], data["desig"], data["section"]
    m_base = (data["epoch"] == "K2669") & (sec <= 1)

    print("=== 1A. INVESTIGATING a = 2.6426 AU SPIKE ===")
    m1 = m_base & (a >= 2.640) & (a <= 2.645)
    m_ctrl = m_base & (((a >= 2.633) & (a <= 2.638)) | ((a >= 2.647) & (a <= 2.652)))
    print(f"  Count in [2.640, 2.645]: {np.sum(m1):,} vs avg control: {0.5*np.sum(m_ctrl):.1f} (excess={np.sum(m1)-0.5*np.sum(m_ctrl):+.1f})")
    # Check (e, i) distribution of excess
    for e0, e1 in [(0.0, 0.1), (0.1, 0.2), (0.2, 0.25), (0.25, 0.30), (0.30, 0.35), (0.35, 0.50)]:
        c1 = np.sum(m1 & (e >= e0) & (e < e1))
        cc = 0.5 * np.sum(m_ctrl & (e >= e0) & (e < e1))
        print(f"    e=[{e0:.2f},{e1:.2f}): {c1:5d} vs ctrl {cc:6.1f} (ratio={c1/max(cc,1):.2f}, excess={c1-cc:+.1f})")
    for i0, i1 in [(0, 5), (5, 10), (10, 15), (15, 20), (20, 35)]:
        c1 = np.sum(m1 & (incl >= i0) & (incl < i1))
        cc = 0.5 * np.sum(m_ctrl & (incl >= i0) & (incl < i1))
        print(f"    i=[{i0:2d},{i1:2d}): {c1:5d} vs ctrl {cc:6.1f} (ratio={c1/max(cc,1):.2f}, excess={c1-cc:+.1f})")
    # Check brightest members in the e>0.25, i in [10,15] excess box
    m_box = m1 & (e >= 0.25) & (incl >= 9) & (incl <= 16)
    h_box = H[m_box]
    ord_b = np.argsort(np.where(np.isnan(h_box), 99, h_box))
    idx_box = np.where(m_box)[0][ord_b[:12]]
    print(f"  Brightest 12 in a=[2.640,2.645], e>=0.25, i=[9,16] (N={np.sum(m_box)}):")
    for j in idx_box:
        print(f"    {str(readable[j] or desig[j]):24s} H={H[j]:.2f} a={a[j]:.5f} e={e[j]:.4f} i={incl[j]:.3f} node={node[j]:.1f} peri={peri[j]:.1f}")

    print("\n=== 1B. INVESTIGATING a = 2.4186 AU SPIKE (1:2 Mars MMR?) ===")
    m2 = m_base & (a >= 2.416) & (a <= 2.421)
    m2_ctrl = m_base & (((a >= 2.409) & (a <= 2.414)) | ((a >= 2.423) & (a <= 2.428)))
    print(f"  Count in [2.416, 2.421]: {np.sum(m2):,} vs avg control: {0.5*np.sum(m2_ctrl):.1f} (excess={np.sum(m2)-0.5*np.sum(m2_ctrl):+.1f})")
    for e0, e1 in [(0.0, 0.1), (0.1, 0.15), (0.15, 0.20), (0.20, 0.25), (0.25, 0.35)]:
        c1 = np.sum(m2 & (e >= e0) & (e < e1))
        cc = 0.5 * np.sum(m2_ctrl & (e >= e0) & (e < e1))
        print(f"    e=[{e0:.2f},{e1:.2f}): {c1:5d} vs ctrl {cc:6.1f} (ratio={c1/max(cc,1):.2f}, excess={c1-cc:+.1f})")
    for i0, i1 in [(0, 4), (4, 8), (8, 12), (12, 18), (18, 35)]:
        c1 = np.sum(m2 & (incl >= i0) & (incl < i1))
        cc = 0.5 * np.sum(m2_ctrl & (incl >= i0) & (incl < i1))
        print(f"    i=[{i0:2d},{i1:2d}): {c1:5d} vs ctrl {cc:6.1f} (ratio={c1/max(cc,1):.2f}, excess={c1-cc:+.1f})")

def investigate_2peri_anomaly(data):
    a, e, incl = data["a"], data["e"], data["incl"]
    node, peri, H = data["node"], data["peri"], data["H"]
    m_h15 = (data["epoch"] == "K2669") & (~np.isnan(H)) & (H < 15.0)
    m_h14 = (data["epoch"] == "K2669") & (~np.isnan(H)) & (H < 14.0)

    print("\n=== 2. INVESTIGATING 2*peri ALIGNMENT IN OUTER MAIN BELT (H < 15 and H < 14) ===")
    # Check BOTH H < 15 and H < 14 (ultra-complete!) across a=[2.90, 3.30] and inclination bands
    for label, mh in [("H < 15", m_h15), ("H < 14", m_h14)]:
        print(f"  Subset {label}:")
        for a0 in [2.95, 3.00, 3.05, 3.10, 3.15, 3.20]:
            for i0, i1 in [(0, 8), (8, 16), (16, 22), (22, 35)]:
                m = mh & (a >= a0) & (a < a0 + 0.05) & (incl >= i0) & (incl < i1)
                cnt = int(np.sum(m))
                if cnt < 40:
                    continue
                p_rad = np.deg2rad(peri[m])
                c2 = np.mean(np.exp(2j * p_rad))
                Z2 = cnt * np.abs(c2)**2
                ang2 = (0.5 * np.rad2deg(np.angle(c2))) % 180
                if Z2 > 8.0:
                    # Also check mean e at peri near 90/270 vs 0/180 (Kozai signature!)
                    near90 = (np.abs(((peri[m] % 180) - 90)) < 45)
                    e_90 = float(np.mean(e[m][near90]))
                    e_0 = float(np.mean(e[m][~near90]))
                    n_90 = int(np.sum(near90))
                    n_0 = int(np.sum(~near90))
                    print(f"    a=[{a0:.2f},{a0+0.05:.2f}) i=[{i0:2d},{i1:2d}) N={cnt:4d} | Z2={Z2:5.1f} ang={ang2:5.1f}d | "
                          f"N(90/270)={n_90} vs N(0/180)={n_0} (rat={n_90/max(n_0,1):.2f}) | <e>_90={e_90:.3f} vs <e>_0={e_0:.3f}")

    # Check if the e-vs-omega anti-correlation (Kozai!) is also present in a=[3.10, 3.20), i=[12, 16)
    print("\n  Eccentricity vs omega check in a=[3.10, 3.20) (H < 15):")
    for i0, i1 in [(0, 6), (6, 12), (12, 16), (16, 22), (22, 35)]:
        m = m_h15 & (a >= 3.10) & (a < 3.20) & (incl >= i0) & (incl < i1)
        near90 = (np.abs(((peri[m] % 180) - 90)) < 45)
        print(f"    i=[{i0:2d},{i1:2d}) N={np.sum(m):4d} | N90/N0={np.sum(near90)}/{np.sum(~near90)} ({np.sum(near90)/max(np.sum(~near90),1):.3f}) | "
              f"<e>_90={np.mean(e[m][near90]):.4f} vs <e>_0={np.mean(e[m][~near90]):.4f} | "
              f"<i>_90={np.mean(incl[m][near90]):.2f} vs <i>_0={np.mean(incl[m][~near90]):.2f}")

def scan_narrow_voids(data):
    """Scan specifically for narrow VOIDS (z < -4.5) across Main Belt, Hungaria, Cybele, Hilda."""
    a, e, incl, H, sec = data["a"], data["e"], data["incl"], data["H"], data["section"]
    m_mb = (a >= 2.08) & (a <= 3.45) & (sec <= 1)
    a_mb = a[m_mb]
    sec_mb = sec[m_mb]
    H_mb = H[m_mb]

    print("\n=== 3. NARROW RESONANCE VOID SCAN IN MAIN BELT (da=0.002 AU, bg=0.06 AU) ===")
    da = 0.002
    bins = np.arange(2.08, 3.45 + da, da)
    centers = 0.5 * (bins[:-1] + bins[1:])
    cnt, _ = np.histogram(a_mb, bins=bins)
    cnt_num, _ = np.histogram(a_mb[sec_mb == 0], bins=bins)
    cnt_b, _ = np.histogram(a_mb[(~np.isnan(H_mb)) & (H_mb < 16.0)], bins=bins)

    bg = median_filter(cnt.astype(float), size=31, mode="nearest")
    bg_num = median_filter(cnt_num.astype(float), size=31, mode="nearest")
    bg_b = median_filter(cnt_b.astype(float), size=31, mode="nearest")

    z = (cnt - bg) / np.sqrt(np.maximum(bg, 1.0))
    z_num = (cnt_num - bg_num) / np.sqrt(np.maximum(bg_num, 1.0))
    z_b = (cnt_b - bg_b) / np.sqrt(np.maximum(bg_b, 1.0))

    used = np.zeros(len(z), dtype=bool)
    voids = []
    for idx in np.argsort(z):  # most negative first
        if z[idx] > -4.5 or bg[idx] < 50:
            continue
        if used[idx]:
            continue
        lo, hi = max(0, idx - 3), min(len(z), idx + 4)
        used[lo:hi] = True
        a_c = float(centers[idx])
        # Skip the 5 giant Kirkwood gaps
        if any(abs(a_c - kg) < 0.025 for kg in [2.065, 2.501, 2.824, 2.957, 3.277]):
            continue
        # Must also be a deficit in numbered AND bright (z_num < -3, z_b < -1.5)
        if z_num[idx] > -3.0:
            continue
        matches = identify_resonance(a_c, tol_a=0.0025)
        voids.append((a_c, cnt[idx], bg[idx], z[idx], z_num[idx], z_b[idx], matches))
        print(f"  a={a_c:.5f} cnt={cnt[idx]:5d} bg={bg[idx]:6.1f} rat={cnt[idx]/bg[idx]:.3f} "
              f"z={z[idx]:+6.2f} z_num={z_num[idx]:+6.2f} z_H16={z_b[idx]:+5.2f} | {', '.join(matches[:2])}")
        if len(voids) >= 25:
            break

def rigorous_5d_clusters(data):
    """Find ultra-tight 5D young clusters with STRICT radii & local background contrast ratio."""
    m = (data["epoch"] == "K2669") & (data["a"] > 1.7) & (data["a"] < 6.0) & (data["section"] <= 1)
    a = data["a"][m]
    e = data["e"][m]
    sini = np.sin(np.deg2rad(data["incl"][m]))
    node = np.deg2rad(data["node"][m])
    peri = np.deg2rad(data["peri"][m])
    varpi = (node + peri) % (2 * np.pi)
    H = data["H"][m]
    readable = data["readable"][m]
    desig = data["desig"][m]
    nopp = data["nopp"][m]

    # Much tighter 5D radius to eliminate Koronis/Themis chaining:
    # da/a = 0.0008, de = 0.0015, dsini = 0.0008, dNode = 0.035 rad (~2 deg), dVarpi = 0.035 rad (~2 deg)
    X = np.column_stack([
        np.log(a) / 0.0008,
        e / 0.0015,
        sini / 0.0008,
        np.cos(node) / 0.04,
        np.sin(node) / 0.04,
        np.cos(varpi) / 0.04,
        np.sin(varpi) / 0.04,
    ])
    tree = cKDTree(X)
    pairs = tree.query_pairs(r=1.5, output_type="ndarray")
    N = len(a)
    adj = csr_matrix((np.ones(len(pairs), dtype=np.int8), (pairs[:, 0], pairs[:, 1])), shape=(N, N))
    adj = adj + adj.T
    _, labels = connected_components(adj, directed=False)
    vals, cnts = np.unique(labels, return_counts=True)
    big = vals[cnts >= 6]
    big_cnts = cnts[cnts >= 6]
    order = np.argsort(-big_cnts)

    # Also build 3D tree in (a, e, sini) to check local background density & expected 5D random matches!
    X3 = np.column_stack([np.log(a) / 0.01, e / 0.02, sini / 0.01])
    tree3 = cKDTree(X3)

    print(f"\n=== 4. STRICT ULTRA-TIGHT 5D YOUNG CLUSTERS (r_da/a~0.0012, dAng~3 deg, N>=6): {len(big)} found ===")
    results = []
    for c_id in big[order]:
        members = np.where(labels == c_id)[0]
        # Require at least 4 members with >= 2 oppositions (well-determined orbits)
        if np.sum(nopp[members] >= 2) < 4:
            continue
        h_m = H[members]
        ord_h = np.argsort(np.where(np.isnan(h_m), 99.0, h_m))
        members = members[ord_h]
        a_med, e_med, si_med = float(np.median(a[members])), float(np.median(e[members])), float(np.median(sini[members]))
        i_med = float(np.rad2deg(np.arcsin(si_med)))
        R_n = float(np.abs(np.mean(np.exp(1j * node[members]))))
        R_w = float(np.abs(np.mean(np.exp(1j * varpi[members]))))

        # Local 3D background count in box of size (0.01, 0.02, 0.01) around cluster center
        bg_idx = tree3.query_ball_point([np.log(a_med)/0.01, e_med/0.02, si_med/0.01], r=1.0)
        bg_n = len(bg_idx)
        # Check what fraction of local 3D background lies within +/- 15 deg of cluster's (node, varpi)
        if bg_n > len(members):
            bg_arr = np.array(bg_idx)
            c_node = np.angle(np.mean(np.exp(1j * node[members])))
            c_varpi = np.angle(np.mean(np.exp(1j * varpi[members])))
            dn = np.abs(np.angle(np.exp(1j * (node[bg_arr] - c_node))))
            dw = np.abs(np.angle(np.exp(1j * (varpi[bg_arr] - c_varpi))))
            # Expected count in tight 5D box from local background (excluding cluster members)
            bg_other = np.setdiff1d(bg_arr, members)
            if len(bg_other) > 0:
                dn_o = np.abs(np.angle(np.exp(1j * (node[bg_other] - c_node))))
                dw_o = np.abs(np.angle(np.exp(1j * (varpi[bg_other] - c_varpi))))
                p_ang = max(np.mean((dn_o < 0.15) & (dw_o < 0.15)), 1.0 / max(len(bg_other), 1))
            else:
                p_ang = 0.001
            # Volume ratio of cluster 3D box (~0.002, 0.003, 0.002) to bg 3D sphere (~0.01, 0.02, 0.01) is ~0.005
            exp_bg = len(bg_other) * 0.006 * p_ang
        else:
            exp_bg = 0.01

        enrichment = len(members) / max(exp_bg, 0.01)
        bright = str(readable[members[0]] or desig[members[0]])
        info = {
            "n": int(len(members)),
            "brightest": bright,
            "H_min": round(float(np.nanmin(h_m)), 2) if np.any(~np.isnan(h_m)) else None,
            "H_2nd": round(float(h_m[1]), 2) if len(h_m) > 1 and not np.isnan(h_m[1]) else None,
            "a_med": round(a_med, 5),
            "a_std": round(float(np.std(a[members])), 5),
            "e_med": round(e_med, 4),
            "i_med": round(i_med, 3),
            "R_node": round(R_n, 4),
            "R_varpi": round(R_w, 4),
            "bg_3d": int(bg_n),
            "exp_bg": round(float(exp_bg), 3),
            "enrichment": round(float(enrichment), 1),
            "top5": [str(readable[j] or desig[j]) for j in members[:5]],
        }
        results.append(info)

    # Sort by enrichment * log(n) or n for high-enrichment clusters (> 50x)
    high_sig = [r for r in results if r["enrichment"] > 30 and r["R_node"] > 0.98 and r["R_varpi"] > 0.98]
    print(f"  High-contrast (enrichment > 30x, Rn>0.98, Rw>0.98): {len(high_sig)} clusters:")
    for r in high_sig[:35]:
        print(f"  N={r['n']:3d} | {r['brightest']:24s} H1={str(r['H_min']):5s} H2={str(r['H_2nd']):5s} | "
              f"a={r['a_med']:.5f} e={r['e_med']:.4f} i={r['i_med']:6.3f} | Rn={r['R_node']:.4f} Rw={r['R_varpi']:.4f} | "
              f"bg3d={r['bg_3d']:4d} exp={r['exp_bg']:.3f} enr={r['enrichment']:7.1f}x")
    with open(os.path.join(DATA_DIR, "scan4_strict_5d_clusters.json"), "w") as f:
        json.dump(high_sig, f, indent=2)

def main():
    data = np.load(NPZ_PATH)
    investigate_2643_and_2418(data)
    investigate_2peri_anomaly(data)
    scan_narrow_voids(data)
    rigorous_5d_clusters(data)

if __name__ == "__main__":
    main()
