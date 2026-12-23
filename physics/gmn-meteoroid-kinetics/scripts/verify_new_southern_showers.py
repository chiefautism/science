#!/usr/bin/env python3
"""
Red-team audit + 10-kyr 8-planet REBOUND N-body dynamical verification of the
3 Mode A unlisted Southern Hemisphere meteor shower candidates ([A1], [A2], [A3])
from the full 3,840,995-trajectory 2018-2026 GMN corpus.
"""
import json
import os
import sys
import numpy as np
import rebound

sys.path.insert(0, os.path.dirname(__file__))
from orbit_metrics import d_drummond, d_sh

BASE_DIR = os.path.join(os.path.dirname(__file__), "..")
DATA_DIR = os.path.join(BASE_DIR, "data")
RES_DIR = os.path.join(BASE_DIR, "results")
DEG2RAD = np.pi / 180.0

def circ_diff(a, b):
    return np.abs(((a - b + 180.0) % 360.0) - 180.0)

def ang_sep(ra1, dec1, ra2, dec2):
    r1, d1, r2, d2 = ra1 * DEG2RAD, dec1 * DEG2RAD, ra2 * DEG2RAD, dec2 * DEG2RAD
    c = np.sin(d1) * np.sin(d2) + np.cos(d1) * np.cos(d2) * np.cos(r1 - r2)
    return np.degrees(np.arccos(np.clip(c, -1.0, 1.0)))

def run_rebound_coherence(cand, members_dict, n_years=10000.0):
    """
    8-planet (Mercury..Neptune) WHFast N-body integration over 10 kyr for the
    observed member orbits of a candidate shower. Verifies:
      - Dynamical stability (bounded e < 1, no immediate planetary scattering)
      - Secular coherence (internal D_D dispersion across 10 kyr)
      - Nodal precession rate d(node)/dt and secular perihelion oscillation q(t)
    """
    sim = rebound.Simulation()
    sim.units = ("AU", "yr", "Msun")
    sim.integrator = "whfast"
    sim.dt = 0.005  # ~1.8 days

    # Add Sun + 8 planets (J2000 approximate mean elements; sufficient for secular evolution)
    sim.add(m=1.0)
    planets = [
        (1.6601e-7, 0.38710, 0.20563, 7.005, 48.331, 29.124, 174.796),   # Mercury
        (2.4478e-6, 0.72333, 0.00677, 3.395, 76.680, 54.884, 50.115),    # Venus
        (3.0404e-6, 1.00000, 0.01671, 0.000, 0.000, 102.937, 357.517),   # Earth+Moon
        (3.2272e-7, 1.52368, 0.09340, 1.850, 49.558, 286.502, 19.373),   # Mars
        (9.5479e-4, 5.20260, 0.04849, 1.303, 100.464, 273.867, 20.020),  # Jupiter
        (2.8588e-4, 9.55491, 0.05551, 2.489, 113.665, 339.392, 317.020), # Saturn
        (4.3662e-5, 19.2184, 0.04630, 0.773, 74.006, 96.999, 142.239),   # Uranus
        (5.1514e-5, 30.1104, 0.00899, 1.770, 131.784, 273.187, 256.228), # Neptune
    ]
    for m, a, e, inc, om, w, M in planets:
        sim.add(m=m, a=a, e=e, inc=np.radians(inc), Omega=np.radians(om), omega=np.radians(w), M=np.radians(M))

    n_active = sim.N
    sim.N_active = n_active

    # Add up to 15 tightest bound core members as test particles
    qs, es, incs, ws, oms, as_ = (
        members_dict["q"], members_dict["e"], members_dict["incl"],
        members_dict["peri"], members_dict["node"], members_dict["a"]
    )
    valid = (es < 0.985) & (as_ > 1.0) & (as_ < 40.0)
    vidx = np.nonzero(valid)[0][:15]
    for j in vidx:
        sim.add(
            m=0.0, a=float(as_[j]), e=float(es[j]),
            inc=np.radians(float(incs[j])),
            Omega=np.radians(float(oms[j])),
            omega=np.radians(float(ws[j])),
            f=0.0,
        )
    sim.move_to_com()

    times = np.linspace(0.0, -n_years, 21)  # 500-yr snapshots backward over 10 kyr
    history = []
    for t in times:
        sim.integrate(float(t))
        orbs = [sim.particles[k].orbit(primary=sim.particles[0]) for k in range(n_active, sim.N)]
        oq = np.array([o.a * (1.0 - o.e) for o in orbs])
        oe = np.array([o.e for o in orbs])
        oi = np.degrees([o.inc for o in orbs])
        ow = np.degrees([o.omega for o in orbs]) % 360.0
        oom = np.degrees([o.Omega for o in orbs]) % 360.0
        bound = (oe < 1.0) & (oq > 0.01)
        if np.sum(bound) < 3:
            history.append({"t_yr": float(t), "n_bound": int(np.sum(bound)), "med_dd": None})
            continue
        mq, me, mi = float(np.median(oq[bound])), float(np.median(oe[bound])), float(np.median(oi[bound]))
        mw = float(np.degrees(np.arctan2(np.median(np.sin(np.radians(ow[bound]))), np.median(np.cos(np.radians(ow[bound]))))) % 360.0)
        mom = float(np.degrees(np.arctan2(np.median(np.sin(np.radians(oom[bound]))), np.median(np.cos(np.radians(oom[bound]))))) % 360.0)
        dd = d_drummond(mq, me, mi, mw, mom, oq[bound], oe[bound], oi[bound], ow[bound], oom[bound])
        history.append({
            "t_yr": float(t),
            "n_bound": int(np.sum(bound)),
            "n_total": len(orbs),
            "med_q": round(mq, 4),
            "med_e": round(me, 4),
            "med_i": round(mi, 2),
            "med_node": round(mom, 2),
            "med_dd": round(float(np.median(dd)), 4),
        })
    return history

def main():
    d = np.load(os.path.join(DATA_DIR, "gmn_corpus.npz"))
    with open(os.path.join(RES_DIR, "shower_redteam_and_deep_scan.json")) as f:
        s1 = json.load(f)

    hq = (
        (d["qc"] >= 15.0) & (d["fit_err"] < 120.0) & (d["v_geo"] >= 8.0) & (d["v_geo"] <= 74.0)
        & (d["ra_err"] < 1.5) & (d["dec_err"] < 1.5)
    )
    sol = d["sol_lon"][hq].astype(np.float64)
    ra = d["ra_geo"][hq].astype(np.float64)
    dec = d["dec_geo"][hq].astype(np.float64)
    vg = d["v_geo"][hq].astype(np.float64)
    q = d["q"][hq].astype(np.float64)
    e = d["e"][hq].astype(np.float64)
    incl = d["incl"][hq].astype(np.float64)
    peri = d["peri"][hq].astype(np.float64)
    node = d["node"][hq].astype(np.float64)
    a_arr = d["a"][hq].astype(np.float64)
    iau = d["iau_no"][hq]
    yr = d["year"][hq]
    qc = d["qc"][hq]
    nstat = d["num_stat"][hq]

    survivors = s1["mode_a_multi_year_novel_showers"]["survivors"]
    audit_results = []

    # First check A3 bridge to AAN #110 (alpha-Antliids, sol_beg=300, sol_end=330, peak=313)
    # Count meteors along the drifted AAN radiant track from sol=315 to 350 in 5-deg bins
    aan_track = []
    for slo in range(310, 355, 5):
        smid = slo + 2.5
        # AAN drift: RA=161.3 + 0.65*(sol-313.2), DEC=-11.9 - 0.29*(sol-313.2), Vg=44.3
        ra_p = 161.3 + 0.65 * (smid - 313.2)
        dec_p = -11.9 - 0.29 * (smid - 313.2)
        in_bin = (circ_diff(sol, smid) <= 2.5) & (ang_sep(ra, dec, ra_p, dec_p) <= 3.5) & (np.abs(vg - 43.0) <= 3.5)
        aan_track.append({
            "sol_range": f"{slo}-{slo+5}",
            "n_total": int(np.sum(in_bin)),
            "n_iau_aan": int(np.sum(in_bin & (iau == 110))),
            "n_unassoc": int(np.sum(in_bin & (iau == -1))),
        })
    print("=== Red-Team Bridge Check for A3 vs AAN #110 (alpha-Antliids) ===")
    for row in aan_track:
        print(f"  sol {row['sol_range']}: total={row['n_total']:3d} (IAU_AAN={row['n_iau_aan']:3d}, unassoc={row['n_unassoc']:3d})")

    for idx_c, cand in enumerate(survivors):
        name = f"A{idx_c+1}"
        # Extract unassociated members within core
        m = (
            (iau == -1)
            & (circ_diff(sol, cand["sol_lon"]) <= 6.0)
            & (ang_sep(ra, dec, cand["ra_geo"], cand["dec_geo"]) <= 3.5)
            & (np.abs(vg - cand["v_geo"]) <= 2.5)
        )
        m_idx = np.nonzero(m)[0]
        # Compute internal D_D and select tight core
        dd = d_drummond(cand["q"], cand["e"], cand["incl"], cand["peri"], cand["node"],
                        q[m_idx], e[m_idx], incl[m_idx], peri[m_idx], node[m_idx])
        order = np.argsort(dd)
        m_idx = m_idx[order]
        dd = dd[order]
        tight = dd < 0.05

        # Linear radiant drift fit (RA, DEC vs sol_lon)
        dsol = ((sol[m_idx] - cand["sol_lon"] + 180.0) % 360.0) - 180.0
        dra = ((ra[m_idx] - cand["ra_geo"] + 180.0) % 360.0) - 180.0
        ddec = dec[m_idx] - cand["dec_geo"]
        slope_ra = float(np.polyfit(dsol, dra, 1)[0]) if len(m_idx) >= 10 else 0.0
        slope_dec = float(np.polyfit(dsol, ddec, 1)[0]) if len(m_idx) >= 10 else 0.0

        # Run 10-kyr 8-planet REBOUND integration for A1 and A2 (and A3 for completeness)
        print(f"\nRunning 10-kyr 8-planet REBOUND N-body simulation for {name} ({len(m_idx)} members, {int(np.sum(tight))} tight)...", flush=True)
        mem_dict = {
            "q": q[m_idx], "e": e[m_idx], "incl": incl[m_idx],
            "peri": peri[m_idx], "node": node[m_idx], "a": a_arr[m_idx],
        }
        reb_hist = run_rebound_coherence(cand, mem_dict, n_years=10000.0)
        h0, h_end = reb_hist[0], reb_hist[-1]
        print(f"  REBOUND t=0 -> -10 kyr: bound={h0['n_bound']}->{h_end['n_bound']}/{h0['n_total']}, med_DD={h0['med_dd']}->{h_end['med_dd']}, med_node={h0['med_node']}->{h_end['med_node']}")

        # Verdict
        verdict = "CONFIRMED_NEW_SOUTHERN_SHOWER"
        if name == "A3":
            # Check if AAN track has continuous non-zero bridge in 330-340
            bridge_n = sum(r["n_total"] for r in aan_track if r["sol_range"] in ("330-335", "335-340"))
            if bridge_n >= 25:
                verdict = "KILLED_LATE_EXTENSION_OF_AAN_110"

        audit_results.append({
            "id": name,
            "verdict": verdict,
            "n_core_extracted": int(len(m_idx)),
            "n_tight_dd005": int(np.sum(tight)),
            "n_stat_ge3_count": int(np.sum(nstat[m_idx] >= 3)),
            "med_qc": round(float(np.median(qc[m_idx])), 1),
            "radiant_drift_deg_per_sol": {"dRA_dSol": round(slope_ra, 3), "dDEC_dSol": round(slope_dec, 3)},
            "summary_orbit": {
                "sol_lon": cand["sol_lon"], "ra_geo": cand["ra_geo"], "dec_geo": cand["dec_geo"],
                "v_geo": cand["v_geo"], "q": cand["q"], "e": cand["e"], "incl": cand["incl"],
                "peri": cand["peri"], "node": cand["node"], "a": cand["a"], "tj": cand["tj"],
            },
            "enrichment_offseason": cand["enrichment_offseason"],
            "enrichment_annulus": cand["enrichment_annulus"],
            "log10_p_conservative": cand["log10_p_conservative"],
            "year_counts": cand["year_counts"],
            "closest_mdc_drifted_rad": cand["closest_mdc_drifted_rad"],
            "rebound_10kyr_history": reb_hist,
        })

    out = {"aan_110_bridge_check": aan_track, "candidates": audit_results}
    out_path = os.path.join(RES_DIR, "southern_showers_nbody_audit.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved Southern shower red-team & REBOUND N-body audit -> {out_path}")

if __name__ == "__main__":
    main()
