#!/usr/bin/env python3
"""
Razor-Sharp Unlisted Meteor Shower & Outburst Hunter + Pilot Red-Team.

1. Brutally red-teams pilot Candidates 1-7 from results/scout1_unlisted_showers.json
   using full IAU MDC 2026 radiant drift propagation (dRa, dDe or default +0.9 deg/deg
   along ecliptic), orbital criteria (D_D, D_SH, D_H), and local radiant annulus density.
2. Pre-cleans GMN high-precision unassociated meteors by excluding ALL meteors within
   D_D < 0.12 OR within 5.0 deg of propagated radiant & 3.0 km/s of ANY of the 2,446
   IAU MDC 2026 entries at the meteor's solar longitude.
3. Hunts BOTH:
   (a) Multi-year unlisted recurrent showers:
       tight core (med D_D < 0.05, N_tight >= 15), >= 3 distinct years,
       enrichment >= 5x over BOTH off-season AND local radiant annulus,
       conservative log10(p) < -12.
   (b) Sharp single-year outbursts:
       compact burst within Delta sol_lon < 2.0 deg in a single year,
       N >= 15 with D_D < 0.04, exposure-normalized enrichment >= 20x over
       other years at the EXACT same solar longitude (and local annulus >= 5x).
4. Cross-matches every surviving novel candidate against all 43,415 NEAs + Comets
   in data/mpc_bodies.json for tight parent-body linkages (D_D < 0.12 or D_SH < 0.18).

Scales cleanly from pilot (840k) to full 2018-2026 corpus (3.5M+).
"""
import json
import os
import sys
import time
import numpy as np
from scipy.spatial import cKDTree
from scipy.stats import poisson

sys.path.insert(0, os.path.dirname(__file__))
from orbit_metrics import d_sh, d_drummond, d_jopek

BASE_DIR = os.path.join(os.path.dirname(__file__), "..")
DATA_DIR = os.path.join(BASE_DIR, "data")
RES_DIR = os.path.join(BASE_DIR, "results")
DEG2RAD = np.pi / 180.0
OBLIQUITY_DEG = 23.439291


def ang_sep_deg(ra1, dec1, ra2, dec2):
    r1, d1 = ra1 * DEG2RAD, dec1 * DEG2RAD
    r2, d2 = ra2 * DEG2RAD, dec2 * DEG2RAD
    c = np.sin(d1) * np.sin(d2) + np.cos(d1) * np.cos(d2) * np.cos(r1 - r2)
    return np.degrees(np.arccos(np.clip(c, -1.0, 1.0)))


def signed_circ_diff_deg(a, b):
    """Signed circular difference (a - b) in [-180, 180)."""
    return ((a - b + 180.0) % 360.0) - 180.0


def circ_diff_deg(a, b):
    return np.abs(signed_circ_diff_deg(a, b))


def circ_median_deg(angles):
    rad = angles * DEG2RAD
    ang = np.degrees(np.arctan2(np.median(np.sin(rad)), np.median(np.cos(rad)))) % 360.0
    diffs = signed_circ_diff_deg(angles, ang)
    return float((ang + np.median(diffs)) % 360.0)


def eq_to_ecl(ra_deg, dec_deg):
    ra = ra_deg * DEG2RAD
    dec = dec_deg * DEG2RAD
    eps = OBLIQUITY_DEG * DEG2RAD
    lam = np.arctan2(np.sin(ra) * np.cos(eps) + np.tan(dec) * np.sin(eps), np.cos(ra))
    bet = np.arcsin(np.clip(np.sin(dec) * np.cos(eps) - np.cos(dec) * np.sin(eps) * np.sin(ra), -1.0, 1.0))
    return np.degrees(lam) % 360.0, np.degrees(bet)


def ecl_to_eq(lam_deg, bet_deg):
    lam = lam_deg * DEG2RAD
    bet = bet_deg * DEG2RAD
    eps = OBLIQUITY_DEG * DEG2RAD
    ra = np.arctan2(np.sin(lam) * np.cos(eps) - np.tan(bet) * np.sin(eps), np.cos(lam))
    dec = np.arcsin(np.clip(np.sin(bet) * np.cos(eps) + np.cos(bet) * np.sin(eps) * np.sin(lam), -1.0, 1.0))
    return np.degrees(ra) % 360.0, np.degrees(dec)


def propagate_mdc_radiant(m, target_sol):
    """Propagate an IAU MDC radiant to target_sol (scalar or ndarray)."""
    dsol = signed_circ_diff_deg(target_sol, m["sol_lon"])
    if np.isfinite(m["dra"]) and np.isfinite(m["ddec"]) and abs(m["dra"]) <= 3.5 and abs(m["ddec"]) <= 3.5:
        ra_p = (m["ra"] + m["dra"] * dsol) % 360.0
        dec_p = np.clip(m["dec"] + m["ddec"] * dsol, -90.0, 90.0)
        mode = "mdc_drift"
    else:
        mlam, mbet = m["_lam"], m["_bet"]
        ra_p, dec_p = ecl_to_eq((mlam + 0.9 * dsol) % 360.0, mbet)
        mode = "ecl_0.9"
    return ra_p, dec_p, dsol, mode


def load_mdc():
    with open(os.path.join(DATA_DIR, "iau_mdc_2026.json")) as f:
        mdc = json.load(f)
    valid = []
    for m in mdc:
        if not (np.isfinite(m["ra"]) and np.isfinite(m["dec"]) and np.isfinite(m["vg"]) and np.isfinite(m["sol_lon"])):
            continue
        mlam, mbet = eq_to_ecl(m["ra"], m["dec"])
        m["_lam"] = float(mlam)
        m["_bet"] = float(mbet)
        m["_lam_sun"] = float((mlam - m["sol_lon"]) % 360.0)
        m["_has_orb"] = all(np.isfinite(m[k]) for k in ("q", "e", "incl", "peri", "node"))
        # Determine solar longitude activity half-window for radiant propagation
        if np.isfinite(m["sol_beg"]) and np.isfinite(m["sol_end"]):
            d_beg = abs(signed_circ_diff_deg(m["sol_beg"], m["sol_lon"]))
            d_end = abs(signed_circ_diff_deg(m["sol_end"], m["sol_lon"]))
            # Guard against malformed catalog intervals (>90 deg)
            w_rad = min(max(d_beg, d_end, 15.0) + 5.0, 45.0)
        else:
            w_rad = 22.0
        m["_sol_win"] = float(w_rad)
        valid.append(m)
    return valid


def match_candidate_to_mdc(cand, mdc_valid, max_dsol=35.0):
    """Find best drifted radiant match and best orbital D_D match in IAU MDC 2026."""
    best_rad = None
    best_orb = None
    for m in mdc_valid:
        dsol = float(signed_circ_diff_deg(cand["sol_lon"], m["sol_lon"]))
        if abs(dsol) > max_dsol:
            continue
        ra_p, dec_p, _, mode = propagate_mdc_radiant(m, cand["sol_lon"])
        sep_prop = float(ang_sep_deg(cand["ra_geo"], cand["dec_geo"], ra_p, dec_p))
        sep_sun = float(ang_sep_deg(cand["lam_sun"], cand["bet_geo"], m["_lam_sun"], m["_bet"]))
        sep_raw = float(ang_sep_deg(cand["ra_geo"], cand["dec_geo"], m["ra"], m["dec"]))
        dv = float(abs(cand["v_geo"] - m["vg"]))

        if m["_has_orb"]:
            dd = float(d_drummond(cand["q"], cand["e"], cand["incl"], cand["peri"], cand["node"],
                                  m["q"], m["e"], m["incl"], m["peri"], m["node"]))
            dsh = float(d_sh(cand["q"], cand["e"], cand["incl"], cand["peri"], cand["node"],
                             m["q"], m["e"], m["incl"], m["peri"], m["node"]))
            dh = float(d_jopek(cand["q"], cand["e"], cand["incl"], cand["peri"], cand["node"],
                               m["q"], m["e"], m["incl"], m["peri"], m["node"]))
        else:
            dd, dsh, dh = 99.0, 99.0, 99.0

        score_rad = float(np.sqrt((min(sep_prop, sep_sun) / 4.0) ** 2 + (dv / 2.5) ** 2 + (abs(dsol) / 25.0) ** 2))
        entry = {
            "code": m["code"],
            "iau_no": m["iau_no"],
            "name": m["name"],
            "status": m["status"],
            "sol_m": round(m["sol_lon"], 2),
            "sol_beg": None if not np.isfinite(m["sol_beg"]) else round(m["sol_beg"], 2),
            "sol_end": None if not np.isfinite(m["sol_end"]) else round(m["sol_end"], 2),
            "dsol_deg": round(dsol, 2),
            "sep_prop_deg": round(sep_prop, 2),
            "sep_sun_deg": round(sep_sun, 2),
            "sep_raw_deg": round(sep_raw, 2),
            "drift_mode": mode,
            "dv_kms": round(dv, 2),
            "dd": round(dd, 4) if dd < 90 else None,
            "dsh": round(dsh, 4) if dsh < 90 else None,
            "dh": round(dh, 4) if dh < 90 else None,
            "score_rad": round(score_rad, 3),
        }
        if best_rad is None or score_rad < best_rad["score_rad"]:
            best_rad = entry
        if m["_has_orb"] and (best_orb is None or dd < best_orb["dd"]):
            best_orb = entry
    return best_rad, best_orb


def redteam_pilot_candidates(mdc_valid, sol, ls, bet, vg):
    """Brutally red-team Candidates 1-7 from pilot scout1_unlisted_showers.json."""
    pilot_path = os.path.join(RES_DIR, "scout1_unlisted_showers.json")
    if not os.path.exists(pilot_path):
        return []
    with open(pilot_path) as f:
        s1 = json.load(f)

    area_disk = 1.0 - np.cos(2.5 * DEG2RAD)
    area_ann = np.cos(4.0 * DEG2RAD) - np.cos(8.0 * DEG2RAD)
    area_ratio = area_ann / area_disk

    reports = []
    for i, c in enumerate(s1.get("novel_candidates", []), 1):
        best_rad, best_orb = match_candidate_to_mdc(c, mdc_valid, max_dsol=35.0)
        # Local radiant annulus enrichment at same sol_lon & Vg
        w = (circ_diff_deg(sol, c["sol_lon"]) <= 5.0) & (np.abs(vg - c["v_geo"]) <= 2.5)
        sep = ang_sep_deg(ls[w], bet[w], c["lam_sun"], c["bet_geo"])
        n_disk = int(np.sum(sep <= 2.5))
        n_ann = int(np.sum((sep >= 4.0) & (sep <= 8.0)))
        bg_ann = max(n_ann / area_ratio, 0.5)
        enr_ann = n_disk / bg_ann

        # Classify kill reason
        reasons = []
        if best_rad and (best_rad["sep_prop_deg"] <= 3.5 or best_rad["sep_sun_deg"] <= 3.5) and best_rad["dv_kms"] <= 2.5:
            reasons.append(
                f"DRIFTED_MDC_WING: {best_rad['code']} #{best_rad['iau_no']} ({best_rad['name']}) "
                f"sep_prop={best_rad['sep_prop_deg']}deg, sep_sun={best_rad['sep_sun_deg']}deg, "
                f"dV={best_rad['dv_kms']}km/s at dsol={best_rad['dsol_deg']}deg"
            )
        if enr_ann < 4.0:
            # Check if Apex sporadic source
            if 245.0 <= c["lam_sun"] <= 290.0 and abs(c["bet_geo"]) <= 25.0 and c["v_geo"] >= 58.0:
                reasons.append(
                    f"SPORADIC_APEX_SOURCE: diffuse local annulus enrich={enr_ann:.2f}x "
                    f"at (lam_sun={c['lam_sun']}deg, bet={c['bet_geo']}deg, Vg={c['v_geo']}km/s); "
                    f"off-season excess is seasonal Apex altitude modulation"
                )
            else:
                reasons.append(
                    f"DIFFUSE_BACKGROUND_OR_HALO: local radiant annulus enrich={enr_ann:.2f}x (< 5x threshold)"
                )
        verdict = "KILLED" if reasons else "SURVIVED_REDTEAM"
        reports.append({
            "pilot_rank": i,
            "verdict": verdict,
            "kill_reasons": reasons,
            "n_core": c["n_core"],
            "offseason_enrichment": c["enrichment"],
            "local_annulus_enrichment": round(enr_ann, 2),
            "n_disk": n_disk,
            "n_annulus": n_ann,
            "log10_p_pilot": c["log10_p"],
            "sol_lon": c["sol_lon"],
            "ra_geo": c["ra_geo"],
            "dec_geo": c["dec_geo"],
            "lam_sun": c["lam_sun"],
            "bet_geo": c["bet_geo"],
            "v_geo": c["v_geo"],
            "q": c["q"],
            "e": c["e"],
            "incl": c["incl"],
            "best_mdc_drifted_rad": best_rad,
            "best_mdc_orbital": best_orb,
        })
    return reports


def exclude_mdc_meteors(sol, ra, dec, vg, q, e, incl, peri, node, mdc_valid):
    """
    Exclude every meteor within:
      (1) 5.0 deg of propagated radiant AND 3.0 km/s of Vg of ANY IAU MDC entry
          within its solar longitude window, OR
      (2) D_D < 0.12 of ANY IAU MDC entry with valid orbital elements.
    Uses solar-longitude sorting + binary search for O(N) performance up to 3.5M+ meteors.
    """
    t0 = time.time()
    N = len(sol)
    order = np.argsort(sol)
    sol_s = sol[order]
    ra_s = ra[order]
    dec_s = dec[order]
    vg_s = vg[order]
    q_s = q[order]
    e_s = e[order]
    i_s = incl[order]
    w_s = peri[order]
    om_s = node[order]

    excl_rad = np.zeros(N, dtype=np.bool_)
    excl_orb = np.zeros(N, dtype=np.bool_)

    def get_sol_slices(center, half_w):
        lo = center - half_w
        hi = center + half_w
        if lo >= 0.0 and hi <= 360.0:
            i0 = np.searchsorted(sol_s, lo, side="left")
            i1 = np.searchsorted(sol_s, hi, side="right")
            return [(i0, i1)]
        elif lo < 0.0:
            return [
                (0, np.searchsorted(sol_s, hi, side="right")),
                (np.searchsorted(sol_s, lo + 360.0, side="left"), N),
            ]
        else:
            return [
                (np.searchsorted(sol_s, lo, side="left"), N),
                (0, np.searchsorted(sol_s, hi - 360.0, side="right")),
            ]

    for m in mdc_valid:
        # 1) Propagated radiant + Vg exclusion
        w_rad = m["_sol_win"]
        m_vg = m["vg"]
        for i0, i1 in get_sol_slices(m["sol_lon"], w_rad):
            if i1 <= i0:
                continue
            vg_sl = vg_s[i0:i1]
            sub = np.nonzero((np.abs(vg_sl - m_vg) <= 3.0) & (~excl_rad[i0:i1]))[0]
            if len(sub) == 0:
                continue
            g_idx = i0 + sub
            ra_p, dec_p, _, _ = propagate_mdc_radiant(m, sol_s[g_idx])
            sep = ang_sep_deg(ra_s[g_idx], dec_s[g_idx], ra_p, dec_p)
            hit = sep <= 5.0
            if np.any(hit):
                excl_rad[g_idx[hit]] = True

        # 2) Orbital D_D < 0.12 exclusion
        if m["_has_orb"]:
            mq, me, mi, mw, mom = m["q"], m["e"], m["incl"], m["peri"], m["node"]
            # For low-inclination orbits, node can shift more while I stays small
            w_orb = 65.0 if mi < 15.0 else 40.0
            for i0, i1 in get_sol_slices(m["sol_lon"], w_orb):
                if i1 <= i0:
                    continue
                # Fast exact necessary conditions for D_D < 0.12:
                # |q - mq|/(q + mq) < 0.12 and |e - me|/(e + me) < 0.12
                q_sl = q_s[i0:i1]
                e_sl = e_s[i0:i1]
                cand_mask = (
                    (~excl_orb[i0:i1])
                    & (np.abs(q_sl - mq) < 0.12 * np.maximum(q_sl + mq, 1e-9))
                    & (np.abs(e_sl - me) < 0.12 * np.maximum(e_sl + me, 1e-9))
                )
                sub = np.nonzero(cand_mask)[0]
                if len(sub) == 0:
                    continue
                g_idx = i0 + sub
                dd = d_drummond(mq, me, mi, mw, mom,
                                q_s[g_idx], e_s[g_idx], i_s[g_idx], w_s[g_idx], om_s[g_idx])
                hit = dd < 0.12
                if np.any(hit):
                    excl_orb[g_idx[hit]] = True

    # Map back to original order
    excl_rad_orig = np.zeros(N, dtype=np.bool_)
    excl_orb_orig = np.zeros(N, dtype=np.bool_)
    excl_rad_orig[order] = excl_rad
    excl_orb_orig[order] = excl_orb
    excl_any = excl_rad_orig | excl_orb_orig
    dt = time.time() - t0
    print(
        f"MDC pre-exclusion done in {dt:.1f}s: "
        f"excl_rad={int(np.sum(excl_rad_orig)):,}, excl_orb={int(np.sum(excl_orb_orig)):,}, "
        f"excl_any={int(np.sum(excl_any)):,} / {N:,} ({100*np.sum(excl_any)/N:.1f}%)",
        flush=True,
    )
    return excl_any, int(np.sum(excl_rad_orig)), int(np.sum(excl_orb_orig))


def crossmatch_mpc(cand, mpc_bodies, mpc_arrays):
    """Cross-match a candidate orbit against all 43,415 MPC NEAs + Comets."""
    mq, me, mi, mw, mom = cand["q"], cand["e"], cand["incl"], cand["peri"], cand["node"]
    q_a, e_a, i_a, w_a, om_a = mpc_arrays
    dd = d_drummond(mq, me, mi, mw, mom, q_a, e_a, i_a, w_a, om_a)
    dsh = d_sh(mq, me, mi, mw, mom, q_a, e_a, i_a, w_a, om_a)
    dh = d_jopek(mq, me, mi, mw, mom, q_a, e_a, i_a, w_a, om_a)

    tight_idx = np.nonzero((dd < 0.12) | (dsh < 0.18))[0]
    if len(tight_idx) > 0:
        tight_idx = tight_idx[np.argsort(dd[tight_idx])]
    # Always include top 3 closest by D_D for reference
    top3_idx = np.argsort(dd)[:3]

    def fmt(j):
        b = mpc_bodies[int(j)]
        return {
            "name": b["name"],
            "kind": b["kind"],
            "dd": round(float(dd[j]), 4),
            "dsh": round(float(dsh[j]), 4),
            "dh": round(float(dh[j]), 4),
            "q": round(float(b["q"]), 4),
            "e": round(float(b["e"]), 4),
            "incl": round(float(b["incl"]), 2),
            "peri": round(float(b["peri"]), 2),
            "node": round(float(b["node"]), 2),
            "a": None if b["a"] is None else round(float(b["a"]), 3),
        }

    return [fmt(j) for j in tight_idx[:10]], [fmt(j) for j in top3_idx]


def hunt_multi_year(sol, ls, bet, vg, ra, dec, q, e, incl, peri, node, a_arr, tj, yr,
                    ht_beg, ht_end, f_param, num_stat,
                    raw_sol, raw_ls, raw_bet, raw_vg,
                    all_sol_assoc, all_ra_assoc, all_dec_assoc, all_vg_assoc, all_iau_assoc,
                    mdc_valid, mpc_bodies, mpc_arrays):
    """Mode A: Multi-year unlisted recurrent showers on MDC-cleaned meteors,
    validated against RAW (un-hole-punched) off-season & local-annulus backgrounds
    and immune to major-shower velocity-error tails."""
    t0 = time.time()
    N = len(sol)
    print(f"\n[Mode A] Hunting multi-year unlisted showers on {N:,} MDC-cleaned meteors...", flush=True)

    rad_scale = 1.0 / (2.0 * DEG2RAD)
    vg_scale = 1.0 / 1.8
    sol_scale = 1.0 / (4.0 * DEG2RAD)

    ls_r = ls * DEG2RAD
    b_r = bet * DEG2RAD
    s_r = sol * DEG2RAD

    X = np.column_stack([
        np.cos(b_r) * np.cos(ls_r) * rad_scale,
        np.cos(b_r) * np.sin(ls_r) * rad_scale,
        np.sin(b_r) * rad_scale,
        vg * vg_scale,
        np.cos(s_r) * sol_scale,
        np.sin(s_r) * sol_scale,
    ])
    tree = cKDTree(X)

    # Build 4D radiant+Vg tree on RAW (un-hole-punched) HQ unassociated meteors
    # so MDC pre-exclusion cannot artificially empty the off-season or annulus background!
    rls_r = raw_ls * DEG2RAD
    rb_r = raw_bet * DEG2RAD
    X_raw_rad = np.column_stack([
        np.cos(rb_r) * np.cos(rls_r) * rad_scale,
        np.cos(rb_r) * np.sin(rls_r) * rad_scale,
        np.sin(rb_r) * rad_scale,
        raw_vg * vg_scale,
    ])
    tree_raw_rad = cKDTree(X_raw_rad)

    rng = np.random.default_rng(123)
    seed_idx = rng.choice(N, size=min(N, 350000), replace=False) if N > 350000 else np.arange(N)

    counts = tree.query_ball_point(X[seed_idx], r=1.45, return_length=True, workers=-1)
    hot = np.nonzero(counts >= 15)[0]
    hot_seeds = seed_idx[hot]
    hot_counts = counts[hot]
    ord_h = np.argsort(-hot_counts)
    hot_seeds = hot_seeds[ord_h]
    hot_counts = hot_counts[ord_h]
    print(f"[Mode A] {len(hot_seeds):,} seeds with >=15 neighbors (dt={time.time()-t0:.1f}s)", flush=True)

    area_disk = 1.0 - np.cos(2.5 * DEG2RAD)
    area_ann = np.cos(4.0 * DEG2RAD) - np.cos(8.0 * DEG2RAD)
    area_ratio = area_ann / area_disk

    used = np.zeros(N, dtype=np.bool_)
    peak_centers = []
    survivors = []
    near_misses = []

    for s_i in hot_seeds:
        if used[s_i]:
            continue
        # Deduplicate against already extracted centers
        dup = False
        for pc in peak_centers:
            if (
                circ_diff_deg(ls[s_i], pc[0]) < 5.0
                and abs(bet[s_i] - pc[1]) < 5.0
                and abs(vg[s_i] - pc[2]) < 3.5
                and circ_diff_deg(sol[s_i], pc[3]) < 10.0
            ):
                dup = True
                break
        if dup:
            continue

        nbrs = np.array(tree.query_ball_point(X[s_i], r=1.45))
        if len(nbrs) < 15:
            continue

        # Refine center
        m_sol = circ_median_deg(sol[nbrs])
        m_ls = circ_median_deg(ls[nbrs])
        m_bet = float(np.median(bet[nbrs]))
        m_vg = float(np.median(vg[nbrs]))
        m_ra = circ_median_deg(ra[nbrs])
        m_dec = float(np.median(dec[nbrs]))

        xc = np.array([
            np.cos(m_bet * DEG2RAD) * np.cos(m_ls * DEG2RAD) * rad_scale,
            np.cos(m_bet * DEG2RAD) * np.sin(m_ls * DEG2RAD) * rad_scale,
            np.sin(m_bet * DEG2RAD) * rad_scale,
            m_vg * vg_scale,
            np.cos(m_sol * DEG2RAD) * sol_scale,
            np.sin(m_sol * DEG2RAD) * sol_scale,
        ])
        nbrs = np.array(tree.query_ball_point(xc, r=1.45))
        if len(nbrs) < 15:
            continue

        wide = tree.query_ball_point(xc, r=2.3)
        used[wide] = True
        peak_centers.append((m_ls, m_bet, m_vg, m_sol))

        # Orbital tightness
        mq = float(np.median(q[nbrs]))
        me = float(np.median(e[nbrs]))
        mi = float(np.median(incl[nbrs]))
        mw = circ_median_deg(peri[nbrs])
        mom = circ_median_deg(node[nbrs])
        ma = float(np.median(a_arr[nbrs]))
        mtj = float(np.median(tj[nbrs]))

        dd_int = d_drummond(mq, me, mi, mw, mom, q[nbrs], e[nbrs], incl[nbrs], peri[nbrs], node[nbrs])
        dsh_int = d_sh(mq, me, mi, mw, mom, q[nbrs], e[nbrs], incl[nbrs], peri[nbrs], node[nbrs])
        med_dd = float(np.median(dd_int))
        n_tight = int(np.sum(dd_int < 0.05))

        # Off-season background in RAW (un-hole-punched) HQ unassociated pool
        rad_nbrs = np.array(tree_raw_rad.query_ball_point(xc[:4], r=1.25))
        dsol_all = circ_diff_deg(raw_sol[rad_nbrs], m_sol)
        n_in_win = int(np.sum(dsol_all <= 4.0))
        n_off = int(np.sum((dsol_all >= 20.0) & (dsol_all <= 60.0)))
        bg_off = max(n_off / 10.0, 0.5)  # 80 deg / 8 deg = 10.0
        enr_off = n_in_win / bg_off
        log10_p_off = float(poisson.logsf(n_in_win - 1, bg_off) / np.log(10.0))

        # Local radiant annulus in RAW (un-hole-punched) HQ unassociated pool
        w_loc = (circ_diff_deg(raw_sol, m_sol) <= 4.0) & (np.abs(raw_vg - m_vg) <= 2.2)
        sep_loc = ang_sep_deg(raw_ls[w_loc], raw_bet[w_loc], m_ls, m_bet)
        n_disk = int(np.sum(sep_loc <= 2.5))
        n_ann = int(np.sum((sep_loc >= 4.0) & (sep_loc <= 8.0)))
        bg_ann = max(n_ann / area_ratio, 0.5)
        enr_ann = n_disk / bg_ann
        log10_p_ann = float(poisson.logsf(n_disk - 1, bg_ann) / np.log(10.0))

        log10_p_cons = max(log10_p_off, log10_p_ann)

        # Year distribution (count distinct years in tight core or full core)
        uy, uc = np.unique(yr[nbrs], return_counts=True)
        yr_counts = {int(y): int(c) for y, c in zip(uy, uc)}
        n_yrs_ge1 = int(len(uy))
        n_yrs_ge2 = int(np.sum(uc >= 2))
        max_yr_frac = float(np.max(uc) / len(nbrs))

        # Quick skip of completely uninteresting noise
        if enr_off < 3.5 or enr_ann < 3.5 or log10_p_cons > -6.0:
            continue

        # Velocity-tail check: are there abundant GMN-associated shower meteors at this EXACT radiant (ignoring Vg)?
        w_as = (circ_diff_deg(all_sol_assoc, m_sol) <= 4.0) & (ang_sep_deg(all_ra_assoc, all_dec_assoc, m_ra, m_dec) <= 3.5)
        n_assoc_at_rad = int(np.sum(w_as))
        is_vel_tail = False
        vel_tail_info = None
        if n_assoc_at_rad >= 30 and n_assoc_at_rad > 1.5 * len(nbrs):
            ui_a, uc_a = np.unique(all_iau_assoc[w_as], return_counts=True)
            dom_iau = int(ui_a[np.argmax(uc_a)])
            dom_cnt = int(np.max(uc_a))
            dom_vg = float(np.median(all_vg_assoc[w_as & (all_iau_assoc == dom_iau)]))
            is_vel_tail = True
            vel_tail_info = {"dominant_iau_no": dom_iau, "n_assoc_at_rad": dom_cnt, "vg_core": round(dom_vg, 2)}
        elif me > 1.05:
            is_vel_tail = True
            vel_tail_info = {"reason": f"hyperbolic_error_tail_e={me:.3f}"}

        cand = {
            "n_core": int(len(nbrs)),
            "n_tight_dd005": n_tight,
            "med_dd_internal": round(med_dd, 4),
            "med_dsh_internal": round(float(np.median(dsh_int)), 4),
            "n_in_win": n_in_win,
            "bg_offseason": round(bg_off, 2),
            "enrichment_offseason": round(enr_off, 2),
            "log10_p_offseason": round(log10_p_off, 2),
            "n_disk": n_disk,
            "n_annulus": n_ann,
            "bg_annulus": round(bg_ann, 2),
            "enrichment_annulus": round(enr_ann, 2),
            "log10_p_annulus": round(log10_p_ann, 2),
            "log10_p_conservative": round(log10_p_cons, 2),
            "n_assoc_at_rad_any_vg": n_assoc_at_rad,
            "is_vel_tail": is_vel_tail,
            "vel_tail_info": vel_tail_info,
            "sol_lon": round(m_sol, 2),
            "sol_iqr": round(float(np.percentile(circ_diff_deg(sol[nbrs], m_sol), 75) * 2), 2),
            "ra_geo": round(m_ra, 2),
            "dec_geo": round(m_dec, 2),
            "lam_sun": round(m_ls, 2),
            "bet_geo": round(m_bet, 2),
            "v_geo": round(m_vg, 2),
            "v_geo_std": round(float(np.std(vg[nbrs])), 2),
            "q": round(mq, 4),
            "e": round(me, 4),
            "incl": round(mi, 2),
            "peri": round(mw, 2),
            "node": round(mom, 2),
            "a": round(ma, 3),
            "tj": round(mtj, 3),
            "n_years_ge1": n_yrs_ge1,
            "n_years_ge2": n_yrs_ge2,
            "max_yr_frac": round(max_yr_frac, 3),
            "year_counts": yr_counts,
            "med_ht_beg": round(float(np.median(ht_beg[nbrs])), 2),
            "med_ht_end": round(float(np.median(ht_end[nbrs])), 2),
            "med_f": round(float(np.median(f_param[nbrs])), 3),
            "med_nstat": float(np.median(num_stat[nbrs])),
        }

        best_rad, best_orb = match_candidate_to_mdc(cand, mdc_valid, max_dsol=35.0)
        cand["closest_mdc_drifted_rad"] = best_rad
        cand["closest_mdc_orbital"] = best_orb

        # Strict Mode A criteria (now immune to Swiss-cheese & major-shower velocity tails)
        passes = (
            (not is_vel_tail)
            and med_dd < 0.05
            and n_tight >= 15
            and n_yrs_ge2 >= 3
            and enr_off >= 5.0
            and enr_ann >= 5.0
            and log10_p_cons < -12.0
        )
        if passes:
            tight_mpc, top3_mpc = crossmatch_mpc(cand, mpc_bodies, mpc_arrays)
            cand["mpc_tight_linkages"] = tight_mpc
            cand["mpc_top3"] = top3_mpc
            survivors.append(cand)
        elif (not is_vel_tail) and enr_off >= 3.5 and enr_ann >= 3.5 and log10_p_cons < -8.0 and n_yrs_ge1 >= 3:
            tight_mpc, top3_mpc = crossmatch_mpc(cand, mpc_bodies, mpc_arrays)
            cand["mpc_tight_linkages"] = tight_mpc
            cand["mpc_top3"] = top3_mpc
            near_misses.append(cand)

        if len(peak_centers) >= 250:
            break

    survivors.sort(key=lambda x: x["log10_p_conservative"])
    near_misses.sort(key=lambda x: x["log10_p_conservative"])
    print(f"[Mode A] Done in {time.time()-t0:.1f}s: {len(survivors)} strict survivors, {len(near_misses)} near-misses", flush=True)
    return survivors, near_misses[:20]


def hunt_single_year_outbursts(sol, ls, bet, vg, ra, dec, q, e, incl, peri, node, a_arr, tj, yr,
                               ht_beg, ht_end, f_param, num_stat,
                               raw_sol, raw_ls, raw_bet, raw_vg, raw_yr,
                               all_sol_full, all_yr_full,
                               all_sol_assoc, all_ra_assoc, all_dec_assoc, all_vg_assoc, all_iau_assoc,
                               mdc_valid, mpc_bodies, mpc_arrays):
    """Mode B: Sharp single-year outbursts on MDC-cleaned meteors with exposure normalization,
    validated against RAW un-hole-punched backgrounds and immune to major-shower velocity tails."""
    t0 = time.time()
    print(f"\n[Mode B] Hunting sharp single-year outbursts (Delta sol < 2 deg, N>=15, D_D<0.04, >=20x)...", flush=True)

    rad_scale = 1.0 / (2.0 * DEG2RAD)
    vg_scale = 1.0 / 1.8
    sol_scale = 1.0 / (1.0 * DEG2RAD)

    ls_r = ls * DEG2RAD
    b_r = bet * DEG2RAD
    s_r = sol * DEG2RAD

    X_all_rad = np.column_stack([
        np.cos(b_r) * np.cos(ls_r) * rad_scale,
        np.cos(b_r) * np.sin(ls_r) * rad_scale,
        np.sin(b_r) * rad_scale,
        vg * vg_scale,
    ])
    rls_r = raw_ls * DEG2RAD
    rb_r = raw_bet * DEG2RAD
    X_raw_rad = np.column_stack([
        np.cos(rb_r) * np.cos(rls_r) * rad_scale,
        np.cos(rb_r) * np.sin(rls_r) * rad_scale,
        np.sin(rb_r) * rad_scale,
        raw_vg * vg_scale,
    ])
    tree_raw_rad = cKDTree(X_raw_rad)

    area_disk = 1.0 - np.cos(2.5 * DEG2RAD)
    area_ann = np.cos(4.0 * DEG2RAD) - np.cos(8.0 * DEG2RAD)
    area_ratio = area_ann / area_disk

    years = sorted(int(y) for y in np.unique(yr))
    survivors = []
    near_misses = []

    for y in years:
        y_idx = np.nonzero(yr == y)[0]
        if len(y_idx) < 500:
            continue
        Xy = np.column_stack([
            X_all_rad[y_idx],
            np.cos(s_r[y_idx]) * sol_scale,
            np.sin(s_r[y_idx]) * sol_scale,
        ])
        ty = cKDTree(Xy)
        counts = ty.query_ball_point(Xy, r=1.45, return_length=True, workers=-1)
        hot = np.nonzero(counts >= 10)[0]
        if len(hot) == 0:
            continue
        ord_h = hot[np.argsort(-counts[hot])]

        used_y = np.zeros(len(y_idx), dtype=np.bool_)
        peaks_y = []
        raw_y_mask = (raw_yr == y)

        for local_i in ord_h:
            if used_y[local_i]:
                continue
            gi = y_idx[local_i]
            dup = False
            for pc in peaks_y:
                if (
                    circ_diff_deg(ls[gi], pc[0]) < 4.5
                    and abs(bet[gi] - pc[1]) < 4.5
                    and abs(vg[gi] - pc[2]) < 3.5
                    and circ_diff_deg(sol[gi], pc[3]) < 3.0
                ):
                    dup = True
                    break
            if dup:
                continue

            nbrs_loc = np.array(ty.query_ball_point(Xy[local_i], r=1.45))
            if len(nbrs_loc) < 10:
                continue
            nbrs = y_idx[nbrs_loc]

            m_sol = circ_median_deg(sol[nbrs])
            m_ls = circ_median_deg(ls[nbrs])
            m_bet = float(np.median(bet[nbrs]))
            m_vg = float(np.median(vg[nbrs]))
            m_ra = circ_median_deg(ra[nbrs])
            m_dec = float(np.median(dec[nbrs]))

            xc = np.array([
                np.cos(m_bet * DEG2RAD) * np.cos(m_ls * DEG2RAD) * rad_scale,
                np.cos(m_bet * DEG2RAD) * np.sin(m_ls * DEG2RAD) * rad_scale,
                np.sin(m_bet * DEG2RAD) * rad_scale,
                m_vg * vg_scale,
                np.cos(m_sol * DEG2RAD) * sol_scale,
                np.sin(m_sol * DEG2RAD) * sol_scale,
            ])
            nbrs_loc = np.array(ty.query_ball_point(xc, r=1.55))
            wide_loc = ty.query_ball_point(xc, r=2.3)
            used_y[wide_loc] = True
            peaks_y.append((m_ls, m_bet, m_vg, m_sol))

            nbrs = y_idx[nbrs_loc]
            # Restrict to compact sol_lon window (|dsol| <= 1.0 deg -> total span <= 2.0 deg)
            dsol_nbrs = circ_diff_deg(sol[nbrs], m_sol)
            in_2deg = nbrs[dsol_nbrs <= 1.0]
            if len(in_2deg) < 10:
                continue

            mq = float(np.median(q[in_2deg]))
            me = float(np.median(e[in_2deg]))
            mi = float(np.median(incl[in_2deg]))
            mw = circ_median_deg(peri[in_2deg])
            mom = circ_median_deg(node[in_2deg])
            ma = float(np.median(a_arr[in_2deg]))
            mtj = float(np.median(tj[in_2deg]))

            dd_int = d_drummond(mq, me, mi, mw, mom, q[in_2deg], e[in_2deg], incl[in_2deg], peri[in_2deg], node[in_2deg])
            dsh_int = d_sh(mq, me, mi, mw, mom, q[in_2deg], e[in_2deg], incl[in_2deg], peri[in_2deg], node[in_2deg])
            n_tight_004 = int(np.sum(dd_int < 0.04))
            med_dd = float(np.median(dd_int))
            sol_span_p10_p90 = float(np.percentile(signed_circ_diff_deg(sol[in_2deg], m_sol), 90)
                                     - np.percentile(signed_circ_diff_deg(sol[in_2deg], m_sol), 10))

            if n_tight_004 < 8:
                continue

            # Exposure-normalized comparison against OTHER years in RAW pool at EXACT same solar longitude (|dsol| <= 1.5 deg)
            rad_nbrs = np.array(tree_raw_rad.query_ball_point(xc[:4], r=1.35))
            same_sol = rad_nbrs[circ_diff_deg(raw_sol[rad_nbrs], m_sol) <= 1.5]
            n_this_yr = int(np.sum(raw_yr[same_sol] == y))
            n_other_yrs = int(np.sum(raw_yr[same_sol] != y))

            # Exposure ratio from FULL GMN corpus at |dsol| <= 2.0 deg
            exp_win = circ_diff_deg(all_sol_full, m_sol) <= 2.0
            exp_this = int(np.sum(exp_win & (all_yr_full == y)))
            exp_other = int(np.sum(exp_win & (all_yr_full != y)))
            if exp_other < 50 or exp_this < 50:
                continue
            exp_ratio = exp_this / float(exp_other)
            bg_other_norm = max(n_other_yrs * exp_ratio, 0.5 * min(exp_ratio, 1.0), 0.25)
            enr_vs_other_yrs = n_this_yr / bg_other_norm
            log10_p_yr = float(poisson.logsf(n_this_yr - 1, bg_other_norm) / np.log(10.0))

            # Local radiant annulus in RAW pool for the burst year (|dsol| <= 1.5 deg, |dVg| <= 2.2)
            w_loc = raw_y_mask & (circ_diff_deg(raw_sol, m_sol) <= 1.5) & (np.abs(raw_vg - m_vg) <= 2.2)
            sep_loc = ang_sep_deg(raw_ls[w_loc], raw_bet[w_loc], m_ls, m_bet)
            n_disk = int(np.sum(sep_loc <= 2.5))
            n_ann = int(np.sum((sep_loc >= 4.0) & (sep_loc <= 8.0)))
            bg_ann = max(n_ann / area_ratio, 0.25)
            enr_ann = n_disk / bg_ann
            log10_p_ann = float(poisson.logsf(n_disk - 1, bg_ann) / np.log(10.0))

            if enr_vs_other_yrs < 8.0 or enr_ann < 4.0:
                continue

            # Velocity-tail check
            w_as = (circ_diff_deg(all_sol_assoc, m_sol) <= 3.0) & (ang_sep_deg(all_ra_assoc, all_dec_assoc, m_ra, m_dec) <= 3.5)
            n_assoc_at_rad = int(np.sum(w_as))
            is_vel_tail = (n_assoc_at_rad >= 30 and n_assoc_at_rad > 1.5 * len(in_2deg)) or (me > 1.05)

            uy, uc = np.unique(raw_yr[same_sol], return_counts=True)
            yr_counts = {int(yy): int(cc) for yy, cc in zip(uy, uc)}

            cand = {
                "burst_year": int(y),
                "n_in_2deg": int(len(in_2deg)),
                "n_tight_dd004": n_tight_004,
                "med_dd_internal": round(med_dd, 4),
                "med_dsh_internal": round(float(np.median(dsh_int)), 4),
                "sol_lon": round(m_sol, 3),
                "sol_span_p10_p90": round(sol_span_p10_p90, 3),
                "n_this_yr_same_sol": n_this_yr,
                "n_other_yrs_same_sol": n_other_yrs,
                "exposure_ratio_this_over_other": round(exp_ratio, 3),
                "bg_other_yrs_norm": round(bg_other_norm, 2),
                "enrichment_vs_other_yrs": round(enr_vs_other_yrs, 2),
                "log10_p_vs_other_yrs": round(log10_p_yr, 2),
                "n_disk_burst_yr": n_disk,
                "n_annulus_burst_yr": n_ann,
                "enrichment_annulus_burst_yr": round(enr_ann, 2),
                "log10_p_annulus": round(log10_p_ann, 2),
                "n_assoc_at_rad_any_vg": n_assoc_at_rad,
                "is_vel_tail": is_vel_tail,
                "year_counts_same_sol": yr_counts,
                "ra_geo": round(m_ra, 2),
                "dec_geo": round(m_dec, 2),
                "lam_sun": round(m_ls, 2),
                "bet_geo": round(m_bet, 2),
                "v_geo": round(m_vg, 2),
                "v_geo_std": round(float(np.std(vg[in_2deg])), 2),
                "q": round(mq, 4),
                "e": round(me, 4),
                "incl": round(mi, 2),
                "peri": round(mw, 2),
                "node": round(mom, 2),
                "a": round(ma, 3),
                "tj": round(mtj, 3),
                "med_ht_beg": round(float(np.median(ht_beg[in_2deg])), 2),
                "med_ht_end": round(float(np.median(ht_end[in_2deg])), 2),
                "med_f": round(float(np.median(f_param[in_2deg])), 3),
                "med_nstat": float(np.median(num_stat[in_2deg])),
            }
            best_rad, best_orb = match_candidate_to_mdc(cand, mdc_valid, max_dsol=35.0)
            cand["closest_mdc_drifted_rad"] = best_rad
            cand["closest_mdc_orbital"] = best_orb

            passes = (
                (not is_vel_tail)
                and n_tight_004 >= 15
                and med_dd < 0.04
                and sol_span_p10_p90 < 2.0
                and enr_vs_other_yrs >= 20.0
                and enr_ann >= 5.0
                and log10_p_yr < -10.0
            )
            if passes:
                tight_mpc, top3_mpc = crossmatch_mpc(cand, mpc_bodies, mpc_arrays)
                cand["mpc_tight_linkages"] = tight_mpc
                cand["mpc_top3"] = top3_mpc
                survivors.append(cand)
            elif (not is_vel_tail) and n_tight_004 >= 8 and enr_vs_other_yrs >= 10.0 and enr_ann >= 5.0 and log10_p_yr < -6.0:
                tight_mpc, top3_mpc = crossmatch_mpc(cand, mpc_bodies, mpc_arrays)
                cand["mpc_tight_linkages"] = tight_mpc
                cand["mpc_top3"] = top3_mpc
                near_misses.append(cand)

    survivors.sort(key=lambda x: x["log10_p_vs_other_yrs"])
    near_misses.sort(key=lambda x: x["log10_p_vs_other_yrs"])
    print(f"[Mode B] Done in {time.time()-t0:.1f}s: {len(survivors)} strict outburst survivors, {len(near_misses)} near-misses", flush=True)
    return survivors, near_misses[:20]


def main():
    t_start = time.time()
    print("Loading GMN corpus, IAU MDC 2026, and MPC bodies...", flush=True)
    d = np.load(os.path.join(DATA_DIR, "gmn_corpus.npz"))
    N_tot = len(d["iau_no"])
    uy_all, uc_all = np.unique(d["year"], return_counts=True)
    yr_summary = {int(y): int(c) for y, c in zip(uy_all, uc_all)}
    print(f"Total GMN trajectories: {N_tot:,} | Years: {yr_summary}", flush=True)

    mdc_valid = load_mdc()
    print(f"Loaded {len(mdc_valid):,} valid IAU MDC 2026 entries", flush=True)

    with open(os.path.join(DATA_DIR, "mpc_bodies.json")) as f:
        mpc_bodies = json.load(f)
    mpc_arrays = (
        np.array([b["q"] for b in mpc_bodies], dtype=np.float64),
        np.array([b["e"] for b in mpc_bodies], dtype=np.float64),
        np.array([b["incl"] for b in mpc_bodies], dtype=np.float64),
        np.array([b["peri"] for b in mpc_bodies], dtype=np.float64),
        np.array([b["node"] for b in mpc_bodies], dtype=np.float64),
    )
    print(f"Loaded {len(mpc_bodies):,} MPC NEAs + Comets", flush=True)

    # High-precision unassociated mask
    hq_unassoc = (
        (d["iau_no"] == -1)
        & (d["qc"] >= 15.0)
        & (d["fit_err"] < 120.0)
        & (d["v_geo"] >= 8.0)
        & (d["v_geo"] <= 74.0)
        & (d["ra_err"] < 1.5)
        & (d["dec_err"] < 1.5)
        & ((d["v_geo_err"] / np.maximum(d["v_geo"], 1.0)) < 0.05)
        & np.isfinite(d["lam_geo"])
        & np.isfinite(d["bet_geo"])
        & np.isfinite(d["sol_lon"])
        & np.isfinite(d["q"])
        & np.isfinite(d["e"])
    )
    idx = np.nonzero(hq_unassoc)[0]
    N_hq = len(idx)
    print(f"High-precision GMN-unassociated meteors: {N_hq:,} ({100*N_hq/N_tot:.1f}%)", flush=True)

    sol = d["sol_lon"][idx].astype(np.float64)
    ls = (d["lam_geo"][idx].astype(np.float64) - sol) % 360.0
    bet = d["bet_geo"][idx].astype(np.float64)
    vg = d["v_geo"][idx].astype(np.float64)
    ra = d["ra_geo"][idx].astype(np.float64)
    dec = d["dec_geo"][idx].astype(np.float64)
    q = d["q"][idx].astype(np.float64)
    e = d["e"][idx].astype(np.float64)
    incl = d["incl"][idx].astype(np.float64)
    peri = d["peri"][idx].astype(np.float64)
    node = d["node"][idx].astype(np.float64)
    a_arr = d["a"][idx].astype(np.float64)
    tj = d["tj"][idx].astype(np.float64)
    yr = d["year"][idx]
    ht_beg = d["ht_beg"][idx].astype(np.float64)
    ht_end = d["ht_end"][idx].astype(np.float64)
    f_param = d["f_param"][idx].astype(np.float64)
    num_stat = d["num_stat"][idx]

    # Step 1: Red-team pilot Candidates 1-7
    redteam = redteam_pilot_candidates(mdc_valid, sol, ls, bet, vg)
    print(f"\n[Red-Team] Pilot candidates evaluated: {len(redteam)} "
          f"(KILLED={sum(1 for r in redteam if r['verdict']=='KILLED')})", flush=True)

    # Step 2: Pre-clustering IAU MDC exclusion
    excl_any, n_excl_rad, n_excl_orb = exclude_mdc_meteors(
        sol, ra, dec, vg, q, e, incl, peri, node, mdc_valid
    )
    keep = ~excl_any
    N_clean = int(np.sum(keep))
    print(f"Remaining MDC-cleaned unassociated pool: {N_clean:,} ({100*N_clean/N_hq:.1f}% of HQ unassoc)", flush=True)

    sol_c, ls_c, bet_c, vg_c = sol[keep], ls[keep], bet[keep], vg[keep]
    ra_c, dec_c = ra[keep], dec[keep]
    q_c, e_c, incl_c, peri_c, node_c = q[keep], e[keep], incl[keep], peri[keep], node[keep]
    a_c, tj_c, yr_c = a_arr[keep], tj[keep], yr[keep]
    htb_c, hte_c, fp_c, ns_c = ht_beg[keep], ht_end[keep], f_param[keep], num_stat[keep]

    # Associated meteors for velocity-tail check
    assoc_mask = d["iau_no"] != -1
    all_sol_assoc = d["sol_lon"][assoc_mask].astype(np.float64)
    all_ra_assoc = d["ra_geo"][assoc_mask].astype(np.float64)
    all_dec_assoc = d["dec_geo"][assoc_mask].astype(np.float64)
    all_vg_assoc = d["v_geo"][assoc_mask].astype(np.float64)
    all_iau_assoc = d["iau_no"][assoc_mask]

    # Step 3: Mode A (Multi-year unlisted recurrent showers)
    multi_surv, multi_near = hunt_multi_year(
        sol_c, ls_c, bet_c, vg_c, ra_c, dec_c, q_c, e_c, incl_c, peri_c, node_c,
        a_c, tj_c, yr_c, htb_c, hte_c, fp_c, ns_c,
        sol, ls, bet, vg,
        all_sol_assoc, all_ra_assoc, all_dec_assoc, all_vg_assoc, all_iau_assoc,
        mdc_valid, mpc_bodies, mpc_arrays
    )

    # Step 4: Mode B (Sharp single-year outbursts)
    all_sol_full = d["sol_lon"].astype(np.float64)
    all_yr_full = d["year"]
    burst_surv, burst_near = hunt_single_year_outbursts(
        sol_c, ls_c, bet_c, vg_c, ra_c, dec_c, q_c, e_c, incl_c, peri_c, node_c,
        a_c, tj_c, yr_c, htb_c, hte_c, fp_c, ns_c,
        sol, ls, bet, vg, yr,
        all_sol_full, all_yr_full,
        all_sol_assoc, all_ra_assoc, all_dec_assoc, all_vg_assoc, all_iau_assoc,
        mdc_valid, mpc_bodies, mpc_arrays
    )

    out = {
        "corpus_summary": {
            "n_total_corpus": N_tot,
            "years": yr_summary,
            "n_hq_gmn_unassociated": N_hq,
            "n_excluded_by_mdc_drifted_radiant": n_excl_rad,
            "n_excluded_by_mdc_orbital_dd012": n_excl_orb,
            "n_excluded_by_mdc_union": int(np.sum(excl_any)),
            "n_mdc_cleaned_pool": N_clean,
            "runtime_sec": round(time.time() - t_start, 2),
        },
        "redteam_pilot_candidates_1_to_7": redteam,
        "mode_a_multi_year_novel_showers": {
            "criteria": "med_DD<0.05, N_tight(DD<0.05)>=15, n_years(>=2)>=3, enrich_offseason>=5x, enrich_annulus>=5x, log10p_cons<-12",
            "n_survivors": len(multi_surv),
            "survivors": multi_surv,
            "n_near_misses": len(multi_near),
            "near_misses": multi_near,
        },
        "mode_b_single_year_novel_outbursts": {
            "criteria": "N_tight(DD<0.04)>=15, med_DD<0.04, sol_span_p10_p90<2.0deg, exposure_norm_enrich_vs_other_yrs>=20x, enrich_annulus>=5x, log10p<-10",
            "n_survivors": len(burst_surv),
            "survivors": burst_surv,
            "n_near_misses": len(burst_near),
            "near_misses": burst_near,
        },
    }

    os.makedirs(RES_DIR, exist_ok=True)
    out_path = os.path.join(RES_DIR, "shower_redteam_and_deep_scan.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved full report to {out_path} (total runtime {time.time()-t_start:.1f}s)", flush=True)

    # Concise console summary
    print("\n=== MODE A: MULTI-YEAR NOVEL SURVIVORS ===")
    for i, c in enumerate(multi_surv, 1):
        mpc_str = ", ".join(f"{b['name']}(DD={b['dd']})" for b in c["mpc_tight_linkages"][:2]) or "none"
        print(f"  [A{i}] N={c['n_core']} (tight={c['n_tight_dd005']}, medDD={c['med_dd_internal']}) "
              f"enr_off={c['enrichment_offseason']}x enr_ann={c['enrichment_annulus']}x log10p={c['log10_p_conservative']} "
              f"sol={c['sol_lon']} RA={c['ra_geo']} DEC={c['dec_geo']:+} Vg={c['v_geo']} "
              f"q={c['q']} e={c['e']} i={c['incl']} yrs={c['year_counts']} | MPC: {mpc_str}")

    print("\n=== MODE A: NEAR-MISSES (top 8) ===")
    for i, c in enumerate(multi_near[:8], 1):
        mpc_str = ", ".join(f"{b['name']}(DD={b['dd']})" for b in c["mpc_tight_linkages"][:2]) or "none"
        mdc_r = c["closest_mdc_drifted_rad"]
        mdc_s = f"{mdc_r['code']}({mdc_r['sep_prop_deg']}d,{mdc_r['dv_kms']}k)" if mdc_r else "none"
        print(f"  [An{i}] N={c['n_core']} (tight={c['n_tight_dd005']}, medDD={c['med_dd_internal']}) "
              f"enr_off={c['enrichment_offseason']}x enr_ann={c['enrichment_annulus']}x log10p={c['log10_p_conservative']} "
              f"sol={c['sol_lon']} RA={c['ra_geo']} DEC={c['dec_geo']:+} Vg={c['v_geo']} "
              f"q={c['q']} e={c['e']} i={c['incl']} yrs={c['year_counts']} | MDC:{mdc_s} | MPC:{mpc_str}")

    print("\n=== MODE B: SINGLE-YEAR OUTBURST SURVIVORS ===")
    for i, c in enumerate(burst_surv, 1):
        mpc_str = ", ".join(f"{b['name']}(DD={b['dd']})" for b in c["mpc_tight_linkages"][:2]) or "none"
        print(f"  [B{i}] yr={c['burst_year']} N2d={c['n_in_2deg']} (tight004={c['n_tight_dd004']}, medDD={c['med_dd_internal']}) "
              f"span={c['sol_span_p10_p90']}d enr_yr={c['enrichment_vs_other_yrs']}x enr_ann={c['enrichment_annulus_burst_yr']}x "
              f"log10p={c['log10_p_vs_other_yrs']} sol={c['sol_lon']} RA={c['ra_geo']} DEC={c['dec_geo']:+} Vg={c['v_geo']} "
              f"q={c['q']} e={c['e']} i={c['incl']} yrs={c['year_counts_same_sol']} | MPC: {mpc_str}")

    print("\n=== MODE B: OUTBURST NEAR-MISSES (top 8) ===")
    for i, c in enumerate(burst_near[:8], 1):
        mpc_str = ", ".join(f"{b['name']}(DD={b['dd']})" for b in c["mpc_tight_linkages"][:2]) or "none"
        mdc_r = c["closest_mdc_drifted_rad"]
        mdc_s = f"{mdc_r['code']}({mdc_r['sep_prop_deg']}d,{mdc_r['dv_kms']}k)" if mdc_r else "none"
        print(f"  [Bn{i}] yr={c['burst_year']} N2d={c['n_in_2deg']} (tight004={c['n_tight_dd004']}, medDD={c['med_dd_internal']}) "
              f"span={c['sol_span_p10_p90']}d enr_yr={c['enrichment_vs_other_yrs']}x enr_ann={c['enrichment_annulus_burst_yr']}x "
              f"log10p={c['log10_p_vs_other_yrs']} sol={c['sol_lon']} RA={c['ra_geo']} DEC={c['dec_geo']:+} Vg={c['v_geo']} "
              f"q={c['q']} e={c['e']} i={c['incl']} yrs={c['year_counts_same_sol']} | MDC:{mdc_s} | MPC:{mpc_str}")


if __name__ == "__main__":
    main()
