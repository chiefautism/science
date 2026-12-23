#!/usr/bin/env python3
"""Scan 1, 3, 4: High-resolution MMR/TBR scan in semi-major axis, complete-subset angle anomalies, and H-distribution anomalies."""
import os
import json
import time
import numpy as np
from scipy import stats
from scipy.ndimage import uniform_filter1d, median_filter

DATA_DIR = "/Users/adaboost/.gemini/antigravity/scratch/corpus-breakthrough-swarm/corpora/mpcorb"
NPZ_PATH = os.path.join(DATA_DIR, "mpcorb_parsed.npz")

# Mean motions of planets (deg/day) - J2000 / standard osculating mean values
PLANET_N = {
    "V": 1.60213034,  # Venus
    "E": 0.98560767,  # Earth
    "M": 0.52403295,  # Mars
    "J": 0.08309121,  # Jupiter
    "S": 0.03345965,  # Saturn
    "U": 0.01173129,  # Uranus
    "N": 0.00598106,  # Neptune
}
# Gaussian gravitational constant k in deg/day: k = 0.9856076686
K_DEG = 0.9856076686

def a_to_n(a):
    return K_DEG * (a ** -1.5)

def n_to_a(n):
    return (K_DEG / n) ** (2.0 / 3.0)

def identify_resonance(a_val, tol_a=0.0015):
    """Match a_val to 2-body and 3-body resonances."""
    n_val = a_to_n(a_val)
    matches = []
    # 2-body resonances: p*n_P - q*n = 0 => n/n_P = p/q
    for pname, nP in [("J", PLANET_N["J"]), ("M", PLANET_N["M"]), ("S", PLANET_N["S"]), ("E", PLANET_N["E"]), ("N", PLANET_N["N"]), ("U", PLANET_N["U"])]:
        for q in range(1, 16):
            p = round(q * n_val / nP)
            if p <= 0 or np.gcd(p, q) != 1:
                continue
            n_res = (p / q) * nP
            a_res = n_to_a(n_res)
            da = a_val - a_res
            if abs(da) < tol_a:
                order = abs(p - q)
                if order <= 12:
                    matches.append((order, abs(da), f"{p}:{q}{pname} (ord {order}, da={da:+.5f})"))
    # 3-body resonances: j1*n1 + j2*n2 + j3*n = 0
    for (p1, p2) in [("J", "S"), ("M", "J"), ("E", "J"), ("J", "U")]:
        n1, n2 = PLANET_N[p1], PLANET_N[p2]
        for j3 in range(1, 7):
            for j1 in range(-10, 11):
                if j1 == 0:
                    continue
                for j2 in range(-10, 11):
                    if j2 == 0:
                        continue
                    if np.gcd(np.gcd(abs(j1), abs(j2)), j3) != 1:
                        continue
                    n_res = -(j1 * n1 + j2 * n2) / j3
                    if n_res <= 0:
                        continue
                    a_res = n_to_a(n_res)
                    da = a_val - a_res
                    if abs(da) < tol_a:
                        order = abs(j1 + j2 + j3)
                        complexity = abs(j1) + abs(j2) + abs(j3)
                        if order <= 6 and complexity <= 14:
                            matches.append((order + 0.3 * complexity, abs(da), f"{j1:+d}{p1}{j2:+d}{p2}{j3:+d}A (ord {order}, da={da:+.5f})"))
    matches.sort(key=lambda x: (x[0], x[1]))
    return [m[2] for m in matches[:4]]

def scan_a_spectrum(a_arr, H_arr, sec_arr, a_min, a_max, da, name, bg_bins=41):
    """High-res scan for sharp spikes and voids in semi-major axis a."""
    bins = np.arange(a_min, a_max + da, da)
    centers = 0.5 * (bins[:-1] + bins[1:])
    counts, _ = np.histogram(a_arr, bins=bins)

    # Numbered & bright subsets for robustness check
    m_num = (sec_arr == 0)
    m_bright = (~np.isnan(H_arr)) & (H_arr < 16.0)
    counts_num, _ = np.histogram(a_arr[m_num], bins=bins)
    counts_bright, _ = np.histogram(a_arr[m_bright], bins=bins)

    # Smooth local background using median filter (resistant to sharp spikes/voids)
    bg = median_filter(counts.astype(float), size=bg_bins, mode="nearest")
    bg_num = median_filter(counts_num.astype(float), size=bg_bins, mode="nearest")
    bg_bright = median_filter(counts_bright.astype(float), size=bg_bins, mode="nearest")

    # Poisson z-score (Anscombe / standard)
    z = (counts - bg) / np.sqrt(np.maximum(bg, 1.0))
    z_num = (counts_num - bg_num) / np.sqrt(np.maximum(bg_num, 1.0))
    z_bright = (counts_bright - bg_bright) / np.sqrt(np.maximum(bg_bright, 1.0))

    # Find local extrema (peaks and dips) with |z| > 6 and bg >= 20
    features = []
    used = np.zeros(len(z), dtype=bool)
    order = np.argsort(-np.abs(z))
    for idx in order:
        if abs(z[idx]) < 6.0 or bg[idx] < 20:
            continue
        if used[idx]:
            continue
        # Mark neighborhood +/- 5 bins as used to get distinct features
        lo = max(0, idx - 5)
        hi = min(len(z), idx + 6)
        used[lo:hi] = True
        a_c = float(centers[idx])
        res_matches = identify_resonance(a_c, tol_a=max(0.0012, 3 * da))
        features.append({
            "a": round(a_c, 6),
            "type": "SPIKE" if z[idx] > 0 else "VOID",
            "count": int(counts[idx]),
            "bg": round(float(bg[idx]), 1),
            "ratio": round(float(counts[idx] / max(bg[idx], 1.0)), 3),
            "z_all": round(float(z[idx]), 2),
            "z_num": round(float(z_num[idx]), 2),
            "z_bright": round(float(z_bright[idx]), 2),
            "matches": res_matches,
        })
        if len(features) >= 40:
            break

    print(f"\n=== A-SPECTRUM SCAN: {name} [{a_min}, {a_max}] da={da} (N={np.sum((a_arr>=a_min)&(a_arr<=a_max)):,}) ===")
    for f in features[:30]:
        print(f"  a={f['a']:.5f} {f['type']:5s} cnt={f['count']:5d} bg={f['bg']:6.1f} ratio={f['ratio']:.2f} "
              f"z={f['z_all']:+7.2f} z_num={f['z_num']:+6.2f} z_H16={f['z_bright']:+6.2f} | {', '.join(f['matches'][:2])}")
    return features

def scan_angles_complete(data):
    """Scan for orbital angle anomalies in bright complete Main Belt (H < 15) and numbered subsets."""
    a = data["a"]
    e = data["e"]
    incl = data["incl"]
    node = data["node"]
    peri = data["peri"]
    M = data["M"]
    H = data["H"]
    sec = data["section"]

    varpi = (node + peri) % 360.0
    lam = (node + peri + M) % 360.0

    # Test bright complete subset (H < 15, epoch K2669)
    m_base = (data["epoch"] == "K2669") & (~np.isnan(H)) & (H < 15.0)
    print(f"\n=== ANGLE ANOMALY SCAN (H < 15, epoch K2669, N={np.sum(m_base):,}) ===")

    # Check fine bins of a (width 0.05 AU) for anomalous argument of perihelion (peri) or 2*peri (Kozai) or node or varpi
    print("  Scanning 2*peri (Kozai-like) and peri harmonics across semi-major axis bins (H < 15):")
    for a0 in np.arange(1.80, 3.50, 0.05):
        m = m_base & (a >= a0) & (a < a0 + 0.05)
        cnt = int(np.sum(m))
        if cnt < 100:
            continue
        p_rad = np.deg2rad(peri[m])
        n_rad = np.deg2rad(node[m])
        w_rad = np.deg2rad(varpi[m])
        # Rayleigh test for peri (m=1, m=2) and node (m=1, m=2) and varpi (m=2)
        R_p1 = np.abs(np.mean(np.exp(1j * p_rad)))
        R_p2 = np.abs(np.mean(np.exp(2j * p_rad)))
        R_n2 = np.abs(np.mean(np.exp(2j * n_rad)))
        R_w2 = np.abs(np.mean(np.exp(2j * w_rad)))
        Z_p1 = cnt * R_p1**2
        Z_p2 = cnt * R_p2**2
        Z_n2 = cnt * R_n2**2
        Z_w2 = cnt * R_w2**2
        if max(Z_p1, Z_p2, Z_n2, Z_w2) > 12.0:
            ang_p1 = np.rad2deg(np.angle(np.mean(np.exp(1j * p_rad)))) % 360
            ang_p2 = (0.5 * np.rad2deg(np.angle(np.mean(np.exp(2j * p_rad))))) % 180
            ang_w2 = (0.5 * np.rad2deg(np.angle(np.mean(np.exp(2j * w_rad))))) % 180
            print(f"    a=[{a0:.2f},{a0+0.05:.2f}) N={cnt:5d} | Z_peri1={Z_p1:5.1f}({ang_p1:5.1f}d) "
                  f"Z_peri2={Z_p2:5.1f}({ang_p2:5.1f}d) Z_node2={Z_n2:5.1f} Z_varpi2={Z_w2:5.1f}({ang_w2:5.1f}d)")

    # Check secular forced varpi phase vs a in bright H<15 (looking for sudden flips or anomalies!)
    print("\n  Forced varpi mean direction & amplitude vs a (H < 15, step 0.05 AU):")
    for a0 in np.arange(1.80, 3.50, 0.05):
        m = m_base & (a >= a0) & (a < a0 + 0.05)
        cnt = int(np.sum(m))
        if cnt < 50:
            continue
        w_rad = np.deg2rad(varpi[m])
        n_rad = np.deg2rad(node[m])
        c_w = np.mean(np.exp(1j * w_rad))
        c_n = np.mean(np.exp(1j * n_rad))
        R_w, ang_w = np.abs(c_w), np.rad2deg(np.angle(c_w)) % 360
        R_n, ang_n = np.abs(c_n), np.rad2deg(np.angle(c_n)) % 360
        # Flag if ang_w is far from Jupiter's perihelion (~15 deg) with significant R_w
        diff_J = ((ang_w - 15.0 + 180) % 360) - 180
        if (abs(diff_J) > 35 and cnt * R_w**2 > 10) or a0 < 2.05 or a0 > 3.25:
            print(f"    a=[{a0:.2f},{a0+0.05:.2f}) N={cnt:5d} | varpi: R={R_w:.3f} ang={ang_w:5.1f}d (Z={cnt*R_w**2:6.1f}) "
                  f"| node: R={R_n:.3f} ang={ang_n:5.1f}d (Z={cnt*R_n**2:6.1f})")

def scan_H_anomalies(data):
    """Scan H distribution for quantization, localized slope breaks, or zone anomalies."""
    H = data["H"]
    a = data["a"]
    sec = data["section"]
    valid = ~np.isnan(H)

    print("\n=== H DISTRIBUTION ANOMALY SCAN ===")
    # Check fractional part of H (catalog rounding/binning artifacts)
    for label, mask in [("Numbered", valid & (sec == 0)), ("Unnumbered", valid & (sec == 1)), ("H < 15", valid & (H < 15))]:
        frac = np.round((H[mask] - np.floor(H[mask])) * 100).astype(int) % 100
        cnts = np.bincount(frac, minlength=100)
        mean_c = cnts.mean()
        max_i = np.argmax(cnts)
        min_i = np.argmin(cnts)
        chi2 = np.sum((cnts - mean_c)**2 / mean_c)
        # Check multiples of 0.1 vs non-multiples
        m10 = cnts[::10].mean()
        non10 = np.delete(cnts, np.arange(0, 100, 10)).mean()
        print(f"  {label:12s} (N={np.sum(mask):7,}): frac(H) chi2={chi2:10.1f} | "
              f".x0 mean={m10:8.1f} vs other={non10:8.1f} (ratio={m10/max(non10,1):.2f}) | "
              f"max=.{max_i:02d} ({cnts[max_i]}), min=.{min_i:02d} ({cnts[min_i]})")

    # Check H-slope (alpha in log10 N(<H) ~ alpha * H) in complete range H in [12.0, 14.8] across a-zones
    print("\n  H-slope (H in [12.0, 14.8], complete Main Belt) vs semi-major axis a:")
    for a0 in np.arange(2.10, 3.30, 0.10):
        m = valid & (a >= a0) & (a < a0 + 0.10) & (H >= 12.0) & (H <= 14.8)
        h_sub = H[m]
        if len(h_sub) < 200:
            continue
        # MLE for exponential slope on [H0, H1]: fit histogram log10 counts in 0.2 mag bins
        bins = np.arange(12.0, 14.81, 0.2)
        c, _ = np.histogram(h_sub, bins=bins)
        xc = 0.5 * (bins[:-1] + bins[1:])
        good = c > 5
        if np.sum(good) >= 5:
            slope, intercept, r, p, se = stats.linregress(xc[good], np.log10(c[good]))
            print(f"    a=[{a0:.2f},{a0+0.10:.2f}) N={len(h_sub):5d} slope={slope:.4f} +/- {se:.4f} R2={r**2:.4f}")

def main():
    t0 = time.time()
    data = np.load(NPZ_PATH)
    a = data["a"]
    H = data["H"]
    sec = data["section"]

    res = {}
    res["main_belt_inner"] = scan_a_spectrum(a, H, sec, 2.05, 2.55, 0.0005, "Inner MB", bg_bins=41)
    res["main_belt_mid"] = scan_a_spectrum(a, H, sec, 2.55, 2.95, 0.0005, "Middle MB", bg_bins=41)
    res["main_belt_outer"] = scan_a_spectrum(a, H, sec, 2.95, 3.45, 0.0005, "Outer MB + Cybele", bg_bins=41)
    res["hungaria"] = scan_a_spectrum(a, H, sec, 1.78, 2.02, 0.0005, "Hungaria", bg_bins=31)
    res["hilda"] = scan_a_spectrum(a, H, sec, 3.85, 4.08, 0.0005, "Hilda", bg_bins=31)
    res["trojan"] = scan_a_spectrum(a, H, sec, 5.05, 5.35, 0.001, "Jupiter Trojans", bg_bins=31)
    res["tno"] = scan_a_spectrum(a, H, sec, 35.0, 55.0, 0.05, "TNOs", bg_bins=31)

    scan_angles_complete(data)
    scan_H_anomalies(data)

    with open(os.path.join(DATA_DIR, "scan1_results.json"), "w") as f:
        json.dump(res, f, indent=2)
    print(f"\nDone in {time.time() - t0:.2f}s")

if __name__ == "__main__":
    main()
