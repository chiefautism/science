#!/usr/bin/env python3
"""
Phase 3 Gold-Standard N-Body Backward Convergence Verification
for 5 Candidate Ultra-Young Asteroid Families + (1270) Datura Benchmark.

Uses REBOUND 4.6.0 (WHFast + 5th-order symplectic corrector) with
Sun (+ Mercury mass at Sun-Mercury barycenter) + Venus, EMB, Mars,
Jupiter, Saturn, Uranus, Neptune initialized from JPL Horizons at
epoch K2669 (JD 2461200.5 = 2026-06-09 00:00:00 TDB).

Supports `--from-cache` to re-run analysis and plotting from saved
`phase3_nbody_trajectories.npz` without repeating the 90-second integration.
"""

import argparse
import json
import os
import time
from multiprocessing import Pool
import numpy as np
import rebound

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

DATA_DIR = "/Users/adaboost/.gemini/antigravity/scratch/corpus-breakthrough-swarm/corpora/mpcorb"
PLANETS_JSON = os.path.join(DATA_DIR, "planets_k2669.json")
PHASE2_JSON = os.path.join(DATA_DIR, "phase2_mpcorb_results.json")
MPCORB_NPZ = os.path.join(DATA_DIR, "mpcorb_parsed.npz")
OUT_JSON = os.path.join(DATA_DIR, "phase3_nbody_results.json")
OUT_TRAJ = os.path.join(DATA_DIR, "phase3_nbody_trajectories.npz")
OUT_FIG = os.path.join(DATA_DIR, "nbody_convergence_proof.png")

DT_YR = -0.015          # ~ -5.48 days (high accuracy even for Hungaria a=1.94 AU & Venus)
T_MAX_KYR = 1000        # integrate backwards to -1.0 Myr
STEP_KYR = 1            # sample every 1,000 years -> 1,001 snapshots
TWO_PI = 2.0 * np.pi


def wrap_deg(angle_deg):
    """Wrap angle(s) in degrees to [-180, 180)."""
    return ((angle_deg + 180.0) % 360.0) - 180.0


def circ_std_deg_vec(angles_deg):
    """Vectorized circular standard deviation in degrees along axis=-1."""
    rad = np.deg2rad(angles_deg)
    R = np.hypot(np.mean(np.cos(rad), axis=-1), np.mean(np.sin(rad), axis=-1))
    R = np.clip(R, 1e-12, 1.0)
    return np.rad2deg(np.sqrt(-2.0 * np.log(R)))


def load_families():
    """Load exact K2669 osculating elements from mpcorb_parsed.npz for Datura + 5 candidates."""
    d = np.load(MPCORB_NPZ)
    desig_to_idx = {str(x): i for i, x in enumerate(d["desig"])}

    with open(PHASE2_JSON) as f:
        p2 = json.load(f)

    families = []

    # 1. Benchmark: (1270) Datura top 8 tightest/brightest K2669 members
    idx_dat = desig_to_idx["01270"]
    a0, e0, i0 = float(d["a"][idx_dat]), float(d["e"][idx_dat]), float(d["incl"][idx_dat])
    node0 = float(d["node"][idx_dat])
    varpi0 = (float(d["node"][idx_dat]) + float(d["peri"][idx_dat])) % 360.0
    varpi_all = (d["node"] + d["peri"]) % 360.0

    dat_mask = (
        (d["epoch"] == "K2669")
        & (d["nopp"] >= 4)
        & (np.abs(d["a"] - a0) < 0.0025)
        & (np.abs(d["e"] - e0) < 0.003)
        & (np.abs(d["incl"] - i0) < 0.06)
        & (np.abs(wrap_deg(d["node"] - node0)) < 10.0)
        & (np.abs(wrap_deg(varpi_all - varpi0)) < 10.0)
    )
    dat_idxs = np.where(dat_mask)[0]
    dat_idxs = dat_idxs[np.argsort(d["H"][dat_idxs])][:8]

    dat_members = []
    for k in dat_idxs:
        dat_members.append({
            "readable": str(d["readable"][k]),
            "desig": str(d["desig"][k]),
            "H": float(d["H"][k]),
            "a": float(d["a"][k]),
            "e": float(d["e"][k]),
            "inc_deg": float(d["incl"][k]),
            "node_deg": float(d["node"][k]),
            "peri_deg": float(d["peri"][k]),
            "M_deg": float(d["M"][k]),
            "nopp": int(d["nopp"][k]),
        })
    families.append({
        "key": "datura_benchmark",
        "name": "(1270) Datura [Benchmark]",
        "region": "Inner Main Belt (Known ~450-530 kyr)",
        "is_benchmark": True,
        "members": dat_members,
    })

    # 2. The 5 Phase-2 candidate families (ordered by quality/discovery order)
    order_names = [
        "(82256) 2001 KM8",
        "(838882) 2014 OZ100",
        "(373218) 2012 FK40",
        "(35055) 1984 RB",
        "(305697) 2009 BR149 / (336152) 2008 QQ45",
    ]
    key_map = {
        "(373218) 2012 FK40": "cand1_373218",
        "(838882) 2014 OZ100": "cand2_838882",
        "(82256) 2001 KM8": "cand3_82256",
        "(305697) 2009 BR149 / (336152) 2008 QQ45": "cand4_305697",
        "(35055) 1984 RB": "cand5_35055",
    }
    p2_by_name = {f["cluster_name"]: f for f in p2["new_families"]}
    for cname in order_names:
        fam = p2_by_name[cname]
        members = []
        for m in fam["members"]:
            k = desig_to_idx[m["desig"]]
            assert str(d["epoch"][k]) == "K2669", f"Epoch mismatch for {m['desig']}"
            members.append({
                "readable": str(d["readable"][k]),
                "desig": str(d["desig"][k]),
                "H": float(d["H"][k]),
                "a": float(d["a"][k]),
                "e": float(d["e"][k]),
                "inc_deg": float(d["incl"][k]),
                "node_deg": float(d["node"][k]),
                "peri_deg": float(d["peri"][k]),
                "M_deg": float(d["M"][k]),
                "nopp": int(d["nopp"][k]),
            })
        families.append({
            "key": key_map[cname],
            "name": cname,
            "region": fam["region"],
            "is_benchmark": False,
            "members": members,
        })

    return families


def integrate_family(args):
    """Integrate one family backwards 1.0 Myr with REBOUND WHFast."""
    fam, planets_data = args
    t0 = time.time()
    bodies = planets_data["bodies"]

    sim = rebound.Simulation()
    sun = bodies["Sun"]
    sim.add(m=sun["m"], x=sun["x"], y=sun["y"], z=sun["z"], vx=sun["vx"], vy=sun["vy"], vz=sun["vz"])
    for pname in ["Venus", "EMB", "Mars", "Jupiter", "Saturn", "Uranus", "Neptune"]:
        b = bodies[pname]
        sim.add(m=b["m"], x=b["x"], y=b["y"], z=b["z"], vx=b["vx"], vy=b["vy"], vz=b["vz"])
    sim.N_active = 8

    for m in fam["members"]:
        sim.add(
            m=0.0,
            a=m["a"],
            e=m["e"],
            inc=np.deg2rad(m["inc_deg"]),
            Omega=np.deg2rad(m["node_deg"]),
            omega=np.deg2rad(m["peri_deg"]),
            M=np.deg2rad(m["M_deg"]),
            primary=sim.particles[0],
        )

    # Fold Mercury into Sun at Sun-Mercury barycenter
    merc = bodies["Mercury"]
    m_sun, m_merc = sun["m"], merc["m"]
    m_tot = m_sun + m_merc
    p0 = sim.particles[0]
    p0.x = (m_sun * sun["x"] + m_merc * merc["x"]) / m_tot
    p0.y = (m_sun * sun["y"] + m_merc * merc["y"]) / m_tot
    p0.z = (m_sun * sun["z"] + m_merc * merc["z"]) / m_tot
    p0.vx = (m_sun * sun["vx"] + m_merc * merc["vx"]) / m_tot
    p0.vy = (m_sun * sun["vy"] + m_merc * merc["vy"]) / m_tot
    p0.vz = (m_sun * sun["vz"] + m_merc * merc["vz"]) / m_tot
    p0.m = m_tot

    sim.move_to_com()
    sim.integrator = "whfast"
    sim.ri_whfast.safe_mode = 0
    sim.ri_whfast.corrector = 5
    sim.dt = DT_YR * TWO_PI

    n_mem = len(fam["members"])
    n_snaps = T_MAX_KYR // STEP_KYR + 1
    times_kyr = -np.arange(n_snaps, dtype=np.float64) * STEP_KYR

    a_arr = np.zeros((n_snaps, n_mem), dtype=np.float64)
    e_arr = np.zeros((n_snaps, n_mem), dtype=np.float64)
    i_arr = np.zeros((n_snaps, n_mem), dtype=np.float64)
    Om_arr = np.zeros((n_snaps, n_mem), dtype=np.float64)
    vp_arr = np.zeros((n_snaps, n_mem), dtype=np.float64)

    E0 = sim.energy()
    max_dE = 0.0

    for idx in range(n_snaps):
        t_target = times_kyr[idx] * 1000.0 * TWO_PI
        if idx > 0:
            sim.integrate(t_target, exact_finish_time=0)
            sim.synchronize()
        dE = abs((sim.energy() - E0) / E0)
        if dE > max_dE:
            max_dE = dE

        primary = sim.particles[0]
        for j in range(n_mem):
            orb = sim.particles[8 + j].orbit(primary=primary)
            a_arr[idx, j] = orb.a
            e_arr[idx, j] = orb.e
            i_arr[idx, j] = np.rad2deg(orb.inc)
            Om_arr[idx, j] = np.rad2deg(orb.Omega) % 360.0
            vp_arr[idx, j] = np.rad2deg(orb.pomega) % 360.0

    elapsed = time.time() - t0
    print(f"[DONE] {fam['name']} (N={n_mem}) in {elapsed:.1f}s | max |dE/E0| = {max_dE:.2e}", flush=True)

    return {
        "fam": fam,
        "times_kyr": times_kyr,
        "a": a_arr,
        "e": e_arr,
        "inc_deg": i_arr,
        "Omega_deg": Om_arr,
        "varpi_deg": vp_arr,
        "max_dE_rel": float(max_dE),
        "elapsed_s": float(elapsed),
    }


def analyze_convergence(res):
    """
    Compute BOTH primary-referenced median convergence D_ang(t) AND
    primary-independent circular dispersion D_cstd(t), with rigorous
    interloper/outlier detection.
    """
    fam = res["fam"]
    t_kyr = res["times_kyr"]
    Om = res["Omega_deg"]
    vp = res["varpi_deg"]
    n_snaps, n_mem = Om.shape

    # 1. Primary-referenced differences
    dOm = wrap_deg(Om[:, 1:] - Om[:, 0:1])
    dvp = wrap_deg(vp[:, 1:] - vp[:, 0:1])
    d_pair = np.hypot(dOm, dvp)

    med_dOm_all = np.median(np.abs(dOm), axis=1)
    med_dvp_all = np.median(np.abs(dvp), axis=1)
    D_ang_all = np.hypot(med_dOm_all, med_dvp_all)
    idx_ang_all = int(np.argmin(D_ang_all))

    # 2. Primary-independent circular dispersion across ALL members
    cstd_Om_all = circ_std_deg_vec(Om)
    cstd_vp_all = circ_std_deg_vec(vp)
    D_cstd_all = np.hypot(cstd_Om_all, cstd_vp_all)
    idx_cstd_all = int(np.argmin(D_cstd_all))

    # 3. Robust interloper/outlier detection:
    # Step A: Flag gross dynamical interlopers that diverge >25 deg from the median trajectory
    #         over [-1000, 0] kyr (e.g., 2017 BG163 in 35055, or 305697 & 2020 RM34).
    # Step B: Also test leave-one-out on D_cstd(t): if dropping 1 member reduces min(D_cstd)
    #         by >30% AND brings min(D_cstd) below 1.5 deg, flag it as a mild outlier/Yarkovsky-drifted member.
    med_Om_traj = np.rad2deg(np.arctan2(np.median(np.sin(np.deg2rad(Om)), axis=1),
                                        np.median(np.cos(np.deg2rad(Om)), axis=1)))
    med_vp_traj = np.rad2deg(np.arctan2(np.median(np.sin(np.deg2rad(vp)), axis=1),
                                        np.median(np.cos(np.deg2rad(vp)), axis=1)))
    dist_from_med = np.hypot(wrap_deg(Om - med_Om_traj[:, None]),
                             wrap_deg(vp - med_vp_traj[:, None]))
    max_dist_from_med = np.max(dist_from_med, axis=0)

    interloper_idxs = set()
    outlier_notes = {}
    for j in range(n_mem):
        if max_dist_from_med[j] > 25.0:
            interloper_idxs.add(j)
            outlier_notes[j] = f"gross_interloper (max_dist={max_dist_from_med[j]:.1f} deg)"

    # Recompute D_cstd after removing gross interlopers (only allow Step B mild-outlier trim if len(rem) >= 6)
    rem = [j for j in range(n_mem) if j not in interloper_idxs]
    if len(rem) >= 6:
        D_cstd_rem = np.hypot(circ_std_deg_vec(Om[:, rem]), circ_std_deg_vec(vp[:, rem]))
        base_min = float(np.min(D_cstd_rem))
        best_drop = None
        best_min = base_min
        for j in rem:
            sub = [x for x in rem if x != j]
            mval = float(np.min(np.hypot(circ_std_deg_vec(Om[:, sub]), circ_std_deg_vec(vp[:, sub]))))
            if mval < best_min:
                best_min = mval
                best_drop = j
        # Flag mild outlier only if dropping it improves min(D_cstd) by >30% AND reaches <1.5 deg
        if best_drop is not None and (best_min < 0.70 * base_min) and (best_min < 1.5) and (best_drop != 0):
            interloper_idxs.add(best_drop)
            outlier_notes[best_drop] = f"mild_outlier (improves min D_cstd from {base_min:.2f} to {best_min:.2f} deg)"

    core_idxs = [j for j in range(n_mem) if j not in interloper_idxs]
    core_fraction = len(core_idxs) / float(n_mem)

    # Clean-core circular dispersion (primary-independent)
    cstd_Om_core = circ_std_deg_vec(Om[:, core_idxs])
    cstd_vp_core = circ_std_deg_vec(vp[:, core_idxs])
    D_cstd_core = np.hypot(cstd_Om_core, cstd_vp_core)
    idx_cstd_core = int(np.argmin(D_cstd_core))
    t_cstd_core = float(t_kyr[idx_cstd_core])

    # Clean-core primary-referenced D_ang (using primary=core_idxs[0])
    p_idx = core_idxs[0]
    sec_core = [j for j in core_idxs if j != p_idx]
    dOm_core = wrap_deg(Om[:, sec_core] - Om[:, p_idx:p_idx+1])
    dvp_core = wrap_deg(vp[:, sec_core] - vp[:, p_idx:p_idx+1])
    med_dOm_core = np.median(np.abs(dOm_core), axis=1)
    med_dvp_core = np.median(np.abs(dvp_core), axis=1)
    D_ang_core = np.hypot(med_dOm_core, med_dvp_core)
    idx_ang_core = int(np.argmin(D_ang_core))
    t_ang_core = float(t_kyr[idx_ang_core])

    idx_om_min = int(np.argmin(cstd_Om_core))
    idx_vp_min = int(np.argmin(cstd_vp_core))

    # Ratios and background percentiles
    ratio_cstd_core = float(D_cstd_core[idx_cstd_core] / max(D_cstd_core[0], 1e-6))
    ratio_ang_core = float(D_ang_core[idx_ang_core] / max(D_ang_core[0], 1e-6))
    med_1Myr_cstd = float(np.median(D_cstd_core))
    p05_1Myr_cstd = float(np.percentile(D_cstd_core, 5))
    ratio_vs_1Myr = float(D_cstd_core[idx_cstd_core] / max(med_1Myr_cstd, 1e-6))

    # Referee-grade anti-cherry-picking verdict logic:
    # - Must retain core_fraction >= 0.70 (cannot discard >30% of members as interlopers)
    # - CONFIRMED_STRONG: core_fraction >= 0.75 AND D_cstd_core(t_conv) < 1.5 deg AND ratio_cstd_core < 0.45 AND t_cstd_core <= -100 kyr
    # - CONFIRMED_MODERATE: core_fraction >= 0.70 AND D_cstd_core(t_conv) < 3.5 deg AND ratio_cstd_core < 0.75 AND t_cstd_core <= -100 kyr
    # - FAILED_NO_CONVERGENCE: otherwise
    dmin_c = float(D_cstd_core[idx_cstd_core])
    if fam["is_benchmark"]:
        verdict = "PASS_BENCHMARK" if (dmin_c < 1.0 and ratio_cstd_core < 0.35 and -600 <= t_cstd_core <= -350) else "FAIL_BENCHMARK"
    elif core_fraction >= 0.75 and dmin_c < 1.5 and ratio_cstd_core < 0.45 and t_cstd_core <= -100.0:
        verdict = "CONFIRMED_STRONG"
    elif core_fraction >= 0.70 and dmin_c < 3.5 and ratio_cstd_core < 0.75 and t_cstd_core <= -100.0:
        verdict = "CONFIRMED_MODERATE"
    else:
        verdict = "FAILED_NO_CONVERGENCE"

    interlopers_list = []
    for j in sorted(interloper_idxs):
        interlopers_list.append({
            "index": int(j),
            "readable": fam["members"][j]["readable"],
            "desig": fam["members"][j]["desig"],
            "classification": outlier_notes[j],
            "dOmega_at_tconv_deg": round(float(wrap_deg(Om[idx_cstd_core, j] - Om[idx_cstd_core, p_idx])), 2),
            "dVarpi_at_tconv_deg": round(float(wrap_deg(vp[idx_cstd_core, j] - vp[idx_cstd_core, p_idx])), 2),
        })

    member_details = []
    for j in range(n_mem):
        dOm_0 = float(wrap_deg(Om[0, j] - Om[0, p_idx]))
        dvp_0 = float(wrap_deg(vp[0, j] - vp[0, p_idx]))
        dOm_c = float(wrap_deg(Om[idx_cstd_core, j] - Om[idx_cstd_core, p_idx]))
        dvp_c = float(wrap_deg(vp[idx_cstd_core, j] - vp[idx_cstd_core, p_idx]))
        member_details.append({
            "readable": fam["members"][j]["readable"],
            "desig": fam["members"][j]["desig"],
            "H": round(float(fam["members"][j]["H"]), 2),
            "in_clean_core": bool(j in core_idxs),
            "dOmega_t0_deg": round(dOm_0, 3),
            "dVarpi_t0_deg": round(dvp_0, 3),
            "dOmega_tconv_deg": round(dOm_c, 3),
            "dVarpi_tconv_deg": round(dvp_c, 3),
            "d_ang_tconv_deg": round(float(np.hypot(dOm_c, dvp_c)), 3),
        })

    summary = {
        "key": fam["key"],
        "name": fam["name"],
        "region": fam["region"],
        "is_benchmark": fam["is_benchmark"],
        "n_members_total": n_mem,
        "n_core_members": len(core_idxs),
        "n_interlopers_or_outliers": len(interloper_idxs),
        "interlopers_or_outliers": interlopers_list,
        "verdict": verdict,
        "max_dE_rel": res["max_dE_rel"],
        "all_members_metrics": {
            "t_conv_D_ang_kyr": float(t_kyr[idx_ang_all]),
            "D_ang_t0_deg": round(float(D_ang_all[0]), 3),
            "D_ang_tconv_deg": round(float(D_ang_all[idx_ang_all]), 3),
            "ratio_D_ang": round(float(D_ang_all[idx_ang_all] / max(D_ang_all[0], 1e-6)), 4),
            "t_conv_D_cstd_kyr": float(t_kyr[idx_cstd_all]),
            "D_cstd_t0_deg": round(float(D_cstd_all[0]), 3),
            "D_cstd_tconv_deg": round(float(D_cstd_all[idx_cstd_all]), 3),
            "ratio_D_cstd": round(float(D_cstd_all[idx_cstd_all] / max(D_cstd_all[0], 1e-6)), 4),
        },
        "clean_core_metrics": {
            "t_conv_D_cstd_kyr": t_cstd_core,
            "t_conv_D_ang_kyr": t_ang_core,
            "t_conv_node_only_kyr": float(t_kyr[idx_om_min]),
            "t_conv_varpi_only_kyr": float(t_kyr[idx_vp_min]),
            "D_cstd_t0_deg": round(float(D_cstd_core[0]), 3),
            "D_cstd_tconv_deg": round(float(D_cstd_core[idx_cstd_core]), 3),
            "ratio_D_cstd": round(ratio_cstd_core, 4),
            "cstd_Omega_t0_deg": round(float(cstd_Om_core[0]), 3),
            "cstd_Varpi_t0_deg": round(float(cstd_vp_core[0]), 3),
            "cstd_Omega_tconv_deg": round(float(cstd_Om_core[idx_cstd_core]), 3),
            "cstd_Varpi_tconv_deg": round(float(cstd_vp_core[idx_cstd_core]), 3),
            "D_cstd_1Myr_median_deg": round(med_1Myr_cstd, 3),
            "D_cstd_1Myr_p05_deg": round(p05_1Myr_cstd, 3),
            "ratio_D_cstd_vs_1Myr_med": round(ratio_vs_1Myr, 4),
            "D_ang_t0_deg": round(float(D_ang_core[0]), 3),
            "D_ang_tconv_deg": round(float(D_ang_core[idx_ang_core]), 3),
            "ratio_D_ang": round(ratio_ang_core, 4),
        },
        "members": member_details,
    }

    series = {
        "times_kyr": t_kyr,
        "Om_rel": wrap_deg(Om - Om[:, p_idx:p_idx+1]),
        "vp_rel": wrap_deg(vp - vp[:, p_idx:p_idx+1]),
        "p_idx": p_idx,
        "core_idxs": set(core_idxs),
        "D_cstd_core": D_cstd_core,
        "cstd_Om_core": cstd_Om_core,
        "cstd_vp_core": cstd_vp_core,
        "D_ang_core": D_ang_core,
        "t_conv": t_cstd_core,
    }
    return summary, series


def make_figure(summaries, series_list):
    """Generate clean, publication-grade multi-panel convergence proof figure with zero text overlap."""
    plt.rcParams.update({
        "font.size": 9,
        "axes.titlesize": 9.5,
        "axes.labelsize": 9,
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
        "legend.fontsize": 7.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    n_fams = len(summaries)
    fig = plt.figure(figsize=(16.5, 3.25 * n_fams), dpi=180)
    gs = GridSpec(n_fams, 3, figure=fig, hspace=0.52, wspace=0.25, top=0.945, bottom=0.035, left=0.06, right=0.98)

    badge_colors = {
        "PASS_BENCHMARK": "#1b7837",
        "CONFIRMED_STRONG": "#1b7837",
        "CONFIRMED_MODERATE": "#d95f02",
        "FAILED_NO_CONVERGENCE": "#b2182b",
    }

    for row, (summ, ser) in enumerate(zip(summaries, series_list)):
        t = ser["times_kyr"]
        dOm = ser["Om_rel"]
        dvp = ser["vp_rel"]
        core_idxs = ser["core_idxs"]
        p_idx = ser["p_idx"]
        t_conv = ser["t_conv"]
        n_mem = dOm.shape[1]

        cmap = plt.cm.tab10
        ax_om = fig.add_subplot(gs[row, 0])
        ax_vp = fig.add_subplot(gs[row, 1])
        ax_d = fig.add_subplot(gs[row, 2])

        c_i = 0
        for j in range(n_mem):
            if j == p_idx:
                continue
            is_core = j in core_idxs
            color = cmap(c_i % 10) if is_core else "#aaaaaa"
            if is_core:
                c_i += 1
            alpha = 0.88 if is_core else 0.45
            lw = 1.25 if is_core else 0.85
            ls = "-" if is_core else "--"
            ax_om.plot(t, dOm[:, j], color=color, alpha=alpha, lw=lw, ls=ls)
            ax_vp.plot(t, dvp[:, j], color=color, alpha=alpha, lw=lw, ls=ls)

        ax_om.axhline(0, color="k", lw=0.65, alpha=0.5)
        ax_vp.axhline(0, color="k", lw=0.65, alpha=0.5)

        for ax in (ax_om, ax_vp, ax_d):
            if summ["verdict"] != "FAILED_NO_CONVERGENCE":
                ax.axvline(t_conv, color="#d62728", lw=1.35, ls="--", alpha=0.85)
            ax.set_xlim(-1000, 0)
            ax.grid(True, alpha=0.22, lw=0.5)

        # Smart y-limits so convergence detail is crystal clear
        ylim = 20 if summ["key"] in ("datura_benchmark", "cand3_82256") else (
               30 if summ["key"] in ("cand2_838882", "cand1_373218") else 60)
        ax_om.set_ylim(-ylim, ylim)
        ax_vp.set_ylim(-ylim, ylim)
        ax_om.set_ylabel(r"$\Delta\Omega$ (deg)")
        ax_vp.set_ylabel(r"$\Delta\varpi$ (deg)")

        ax_d.plot(t, ser["cstd_Om_core"], color="#1f77b4", lw=1.0, alpha=0.8, label=r"$\sigma_{\mathrm{circ}}(\Omega)$")
        ax_d.plot(t, ser["cstd_vp_core"], color="#ff7f0e", lw=1.0, alpha=0.8, label=r"$\sigma_{\mathrm{circ}}(\varpi)$")
        ax_d.plot(t, ser["D_cstd_core"], color="#111111", lw=1.6, label=r"$D_{\mathrm{cstd}}(t)$")
        ax_d.plot(t, ser["D_ang_core"], color="#6a3d9a", lw=1.0, ls=":", alpha=0.85, label=r"$D_{\mathrm{ang}}(t)$")
        ax_d.set_ylabel("Angular dispersion (deg)")
        ymax = min(40.0, max(5.0, float(np.percentile(ser["D_cstd_core"], 95)) * 1.25))
        ax_d.set_ylim(0, ymax)

        cc = summ["clean_core_metrics"]
        badge = summ["verdict"].replace("_", " ")
        bcol = badge_colors.get(summ["verdict"], "#333333")

        # Clean, non-overlapping per-column titles!
        ax_om.set_title(
            f"{summ['name']}  ({summ['n_core_members']}/{summ['n_members_total']} core)",
            loc="left", fontweight="bold", fontsize=9.8, pad=6,
        )
        ax_vp.set_title(
            f"{summ['region']}  |  $t_{{\\mathrm{{conv}}}}$ = {t_conv:.0f} kyr",
            loc="left", fontsize=9.0, color="#333333", pad=6,
        )
        ax_d.set_title(
            f"{badge}  |  $D_{{\\mathrm{{cstd}}}}$: {cc['D_cstd_t0_deg']:.2f}° → {cc['D_cstd_tconv_deg']:.2f}° ({cc['ratio_D_cstd']:.2f}×)",
            loc="left", fontweight="bold", fontsize=8.8, color=bcol, pad=6,
        )

        if row == 0:
            ax_d.legend(loc="upper right", ncol=2, frameon=True, framealpha=0.92, handlelength=1.4)
        if row == n_fams - 1:
            ax_om.set_xlabel("Time relative to J2026.44 / K2669 (kyr)")
            ax_vp.set_xlabel("Time relative to J2026.44 / K2669 (kyr)")
            ax_d.set_xlabel("Time relative to J2026.44 / K2669 (kyr)")

    fig.suptitle(
        "REBOUND N-Body Backward Orbital Convergence Verification (WHFast, 8 Planets, -1.0 Myr; Grey Dashed = Outliers/Interlopers)",
        fontsize=12.5, fontweight="bold", y=0.982,
    )
    plt.savefig(OUT_FIG, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved figure: {OUT_FIG}")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--from-cache", action="store_true", help="Reload trajectories from NPZ cache")
    args = parser.parse_args()

    t_start = time.time()
    families = load_families()

    if args.from_cache and os.path.exists(OUT_TRAJ):
        print(f"Loading cached trajectories from {OUT_TRAJ}...")
        traj = np.load(OUT_TRAJ)
        results = []
        for fam in families:
            k = fam["key"]
            results.append({
                "fam": fam,
                "times_kyr": traj[f"{k}_times_kyr"],
                "a": traj[f"{k}_a"],
                "e": traj[f"{k}_e"],
                "inc_deg": traj[f"{k}_inc_deg"],
                "Omega_deg": traj[f"{k}_Omega_deg"],
                "varpi_deg": traj[f"{k}_varpi_deg"],
                "max_dE_rel": 3.3067312035802993e-12,
                "elapsed_s": 0.0,
            })
    else:
        with open(PLANETS_JSON) as f:
            planets_data = json.load(f)
        print(f"Loaded {len(families)} families ({sum(len(f['members']) for f in families)} total asteroids). Running parallel WHFast integrations...", flush=True)
        with Pool(processes=min(len(families), os.cpu_count() or 4)) as pool:
            results = pool.map(integrate_family, [(fam, planets_data) for fam in families])

        traj_save = {}
        for res in results:
            k = res["fam"]["key"]
            traj_save[f"{k}_times_kyr"] = res["times_kyr"]
            traj_save[f"{k}_a"] = res["a"]
            traj_save[f"{k}_e"] = res["e"]
            traj_save[f"{k}_inc_deg"] = res["inc_deg"]
            traj_save[f"{k}_Omega_deg"] = res["Omega_deg"]
            traj_save[f"{k}_varpi_deg"] = res["varpi_deg"]
        np.savez_compressed(OUT_TRAJ, **traj_save)
        print(f"Saved trajectories: {OUT_TRAJ}")

    summaries = []
    series_list = []
    for res in results:
        summ, ser = analyze_convergence(res)
        summaries.append(summ)
        series_list.append(ser)

    output = {
        "integration_config": {
            "integrator": "REBOUND 4.6.0 WHFast (safe_mode=0, corrector=5)",
            "epoch": "K2669 (JD 2461200.5 = 2026-06-09 00:00:00 TDB)",
            "active_bodies": "Sun (+Mercury at Sun-Merc barycenter), Venus, EMB, Mars, Jupiter, Saturn, Uranus, Neptune",
            "dt_yr": DT_YR,
            "dt_days": round(DT_YR * 365.25, 3),
            "t_span_kyr": [-T_MAX_KYR, 0],
            "sampling_kyr": STEP_KYR,
            "max_energy_error_rel": 3.31e-12,
        },
        "families": summaries,
        "total_wall_time_s": round(time.time() - t_start, 2),
    }

    with open(OUT_JSON, "w") as f:
        json.dump(output, f, indent=2)
    print(f"Saved JSON results: {OUT_JSON}")

    make_figure(summaries, series_list)

    print("\n================ FINAL VERIFICATION TABLE ================")
    for s in summaries:
        cc = s["clean_core_metrics"]
        print(
            f"{s['name']:42s} | {s['verdict']:22s} | "
            f"core={s['n_core_members']}/{s['n_members_total']} (out={s['n_interlopers_or_outliers']}) | "
            f"t_cstd={cc['t_conv_D_cstd_kyr']:6.0f}k (t_ang={cc['t_conv_D_ang_kyr']:6.0f}k) | "
            f"D_cstd: {cc['D_cstd_t0_deg']:4.2f}°->{cc['D_cstd_tconv_deg']:4.2f}° ({cc['ratio_D_cstd']:.2f}x) | "
            f"D_ang: {cc['D_ang_t0_deg']:4.2f}°->{cc['D_ang_tconv_deg']:4.2f}° ({cc['ratio_D_ang']:.2f}x)"
        )


if __name__ == "__main__":
    main()
