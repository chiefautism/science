#!/usr/bin/env python3
"""Scan 2: Ultra-tight 5D young clusters across all 1.6M asteroids + 3D clusters in exotic zones."""
import os
import json
import time
import numpy as np
from scipy.spatial import cKDTree
from scipy.sparse.csgraph import connected_components
from scipy.sparse import csr_matrix

DATA_DIR = "/Users/adaboost/.gemini/antigravity/scratch/corpus-breakthrough-swarm/corpora/mpcorb"
NPZ_PATH = os.path.join(DATA_DIR, "mpcorb_parsed.npz")

def find_5d_young_clusters(data):
    """Find ultra-tight 5D clusters in (a, e, sin(i), Node, Peri) at common epoch K2669."""
    m = (data["epoch"] == "K2669") & (data["a"] > 1.7) & (data["a"] < 6.0) & (data["section"] <= 1)
    idx_map = np.where(m)[0]
    a = data["a"][m]
    e = data["e"][m]
    sini = np.sin(np.deg2rad(data["incl"][m]))
    node = np.deg2rad(data["node"][m])
    peri = np.deg2rad(data["peri"][m])
    varpi = (node + peri) % (2 * np.pi)
    H = data["H"][m]
    readable = data["readable"][m]
    desig = data["desig"][m]

    # Build normalized 7D embedding for periodic angles:
    # Target cluster scale: da/a ~ 0.001, de ~ 0.002, dsini ~ 0.001, dNode ~ 3 deg (0.05 rad), dVarpi ~ 3 deg (0.05 rad)
    # Using Zappala-like scaling + angular scaling:
    # Unit distance = 1.0 corresponds to da/a = 0.001, de = 0.002, dsini = 0.001, dNode = 0.06 rad (~3.4 deg), dVarpi = 0.06 rad (~3.4 deg)
    X = np.column_stack([
        np.log(a) / 0.0015,
        e / 0.003,
        sini / 0.0015,
        np.cos(node) / 0.08,
        np.sin(node) / 0.08,
        np.cos(varpi) / 0.08,
        np.sin(varpi) / 0.08,
    ])

    t0 = time.time()
    tree = cKDTree(X)
    # Query pairs within radius 1.5 (tight 5D clusters!)
    pairs = tree.query_pairs(r=1.5, output_type="ndarray")
    print(f"5D young-cluster scan on {len(a):,} asteroids: found {len(pairs):,} tight pairs in {time.time()-t0:.2f}s")

    if len(pairs) == 0:
        return []

    N = len(a)
    adj = csr_matrix((np.ones(len(pairs), dtype=np.int8), (pairs[:, 0], pairs[:, 1])), shape=(N, N))
    adj = adj + adj.T
    n_comp, labels = connected_components(adj, directed=False)
    vals, cnts = np.unique(labels, return_counts=True)
    big = vals[cnts >= 5]
    big_cnts = cnts[cnts >= 5]
    order = np.argsort(-big_cnts)

    print(f"Found {len(big)} 5D young clusters with >= 5 members:")
    clusters = []
    for c_id in big[order][:40]:
        members = np.where(labels == c_id)[0]
        # Sort members by H (brightest first)
        h_m = H[members]
        ord_h = np.argsort(np.where(np.isnan(h_m), 99.0, h_m))
        members = members[ord_h]
        bright_name = str(readable[members[0]] or desig[members[0]])
        a_m, e_m, i_m = a[members], e[members], np.rad2deg(np.arcsin(sini[members]))
        node_m = np.rad2deg(node[members]) % 360
        varpi_m = np.rad2deg(varpi[members]) % 360
        # Circular dispersion of node and varpi
        R_n = float(np.abs(np.mean(np.exp(1j * node[members]))))
        R_w = float(np.abs(np.mean(np.exp(1j * varpi[members]))))
        cinfo = {
            "n": int(len(members)),
            "brightest": bright_name,
            "H_min": round(float(np.nanmin(h_m)), 2) if np.any(~np.isnan(h_m)) else None,
            "H_med": round(float(np.nanmedian(h_m)), 2) if np.any(~np.isnan(h_m)) else None,
            "a_med": round(float(np.median(a_m)), 5),
            "a_std": round(float(np.std(a_m)), 5),
            "e_med": round(float(np.median(e_m)), 5),
            "e_std": round(float(np.std(e_m)), 5),
            "i_med": round(float(np.median(i_m)), 3),
            "i_std": round(float(np.std(i_m)), 4),
            "R_node": round(R_n, 4),
            "R_varpi": round(R_w, 4),
            "top3": [str(readable[j] or desig[j]) for j in members[:3]],
        }
        clusters.append(cinfo)
        print(f"  N={cinfo['n']:4d} | {cinfo['brightest']:26s} Hmin={str(cinfo['H_min']):5s} | "
              f"a={cinfo['a_med']:.5f}±{cinfo['a_std']:.5f} e={cinfo['e_med']:.4f}±{cinfo['e_std']:.4f} "
              f"i={cinfo['i_med']:6.3f}±{cinfo['i_std']:.4f} | Rn={cinfo['R_node']:.3f} Rw={cinfo['R_varpi']:.3f}")
    return clusters

def find_exotic_3d_clusters(data):
    """Search for tight 3D clusters in (a, e, sin(i)) in exotic/high-i zones: Hungaria, High-i MB, Hilda, Trojans, TNOs."""
    zones = [
        ("High-i MB (i>20)", (data["a"] > 2.05) & (data["a"] < 3.5) & (data["incl"] > 20.0) & (data["section"] <= 1), 0.004, 0.008, 0.004, 15),
        ("Cybele (3.27-3.7)", (data["a"] >= 3.27) & (data["a"] <= 3.70) & (data["section"] <= 1), 0.005, 0.010, 0.005, 10),
        ("Hilda (3.85-4.1)", (data["a"] >= 3.85) & (data["a"] <= 4.10) & (data["section"] <= 1), 0.006, 0.010, 0.005, 10),
        ("Jupiter Trojans", (data["a"] >= 5.00) & (data["a"] <= 5.40) & (data["section"] <= 1), 0.008, 0.010, 0.005, 12),
        ("TNOs (a>30)", (data["a"] >= 30.0) & (data["a"] <= 100.0) & (data["section"] <= 1), 0.015, 0.020, 0.010, 8),
    ]
    out = {}
    for zname, mask, sa, se, si, min_n in zones:
        a = data["a"][mask]
        e = data["e"][mask]
        sini = np.sin(np.deg2rad(data["incl"][mask]))
        H = data["H"][mask]
        readable = data["readable"][mask]
        desig = data["desig"][mask]
        node = np.deg2rad(data["node"][mask])
        peri = np.deg2rad(data["peri"][mask])
        varpi = (node + peri) % (2 * np.pi)

        X = np.column_stack([np.log(a) / sa, e / se, sini / si])
        tree = cKDTree(X)
        pairs = tree.query_pairs(r=1.0, output_type="ndarray")
        N = len(a)
        if len(pairs) == 0:
            print(f"\n=== 3D ZONE {zname} (N={N:,}): 0 tight pairs ===")
            out[zname] = []
            continue
        adj = csr_matrix((np.ones(len(pairs), dtype=np.int8), (pairs[:, 0], pairs[:, 1])), shape=(N, N))
        adj = adj + adj.T
        _, labels = connected_components(adj, directed=False)
        vals, cnts = np.unique(labels, return_counts=True)
        big = vals[cnts >= min_n]
        big_cnts = cnts[cnts >= min_n]
        order = np.argsort(-big_cnts)
        print(f"\n=== 3D ZONE {zname} (N={N:,}): {len(big)} clusters >= {min_n} members ===")
        zlist = []
        for c_id in big[order][:15]:
            members = np.where(labels == c_id)[0]
            h_m = H[members]
            ord_h = np.argsort(np.where(np.isnan(h_m), 99.0, h_m))
            members = members[ord_h]
            bright_name = str(readable[members[0]] or desig[members[0]])
            R_n = float(np.abs(np.mean(np.exp(1j * node[members]))))
            R_w = float(np.abs(np.mean(np.exp(1j * varpi[members]))))
            info = {
                "n": int(len(members)),
                "brightest": bright_name,
                "H_min": round(float(np.nanmin(h_m)), 2) if np.any(~np.isnan(h_m)) else None,
                "a_med": round(float(np.median(a[members])), 4),
                "e_med": round(float(np.median(e[members])), 4),
                "i_med": round(float(np.median(np.rad2deg(np.arcsin(sini[members])))), 2),
                "R_node": round(R_n, 3),
                "R_varpi": round(R_w, 3),
            }
            zlist.append(info)
            print(f"  N={info['n']:4d} | {info['brightest']:26s} Hmin={str(info['H_min']):5s} | "
                  f"a={info['a_med']:.4f} e={info['e_med']:.4f} i={info['i_med']:5.2f} | Rn={info['R_node']:.3f} Rw={info['R_varpi']:.3f}")
        out[zname] = zlist
    return out

def main():
    data = np.load(NPZ_PATH)
    c5 = find_5d_young_clusters(data)
    c3 = find_exotic_3d_clusters(data)
    with open(os.path.join(DATA_DIR, "scan2_clusters.json"), "w") as f:
        json.dump({"young_5d": c5, "exotic_3d": c3}, f, indent=2)

if __name__ == "__main__":
    main()
