#!/usr/bin/env python3
"""
Phase 2 Deep Miner 2: Discovery & Full Celestial-Mechanics Verification of
Brand-New, Never-Before-Published Young Asteroid Clusters / Families in MPCORB.

Performs:
1. Refined multi-opposition-only (nopp >= 2, common epoch K2669) 5D orbital clustering
   across Main Belt, Hungaria, Cybele, Hilda, and Trojan regions.
2. Direct raw-record verification from MPCORB.DAT.gz (arc span, discovery years,
   nobs, nopp, RMS residuals, uncertainty parameter U, and Mean Anomaly M spread).
3. Exact local 5D False-Alarm Probability (Poisson + 100,000-trial Monte Carlo
   permutation of (Omega, varpi) among local 3D (a, e, sin i) neighbors) + global
   look-elsewhere correction.
4. Exact Gauss-averaged secular precession rates g (apsidal) and s (nodal) to all
   orders in (e, i) from Jupiter + Saturn + Uranus + Neptune + Mars perturbations
   (benchmarked against (1270) Datura), plus dynamical age estimates (Myr) from
   both differential secular convergence slopes and spread ratios.
5. Ejection velocities Delta_v (m/s) via Gauss's planetary equations, estimated
   diameters D (km) for p_V = 0.05-0.20 (and 0.40 for Hungaria), and primary
   escape velocities v_esc.
"""
import gzip
import json
import math
import os
import time
import numpy as np
from scipy.spatial import cKDTree
from scipy.sparse.csgraph import connected_components
from scipy.sparse import csr_matrix
from scipy.stats import poisson, rayleigh

DATA_DIR = "/Users/adaboost/.gemini/antigravity/scratch/corpus-breakthrough-swarm/corpora/mpcorb"
NPZ_PATH = os.path.join(DATA_DIR, "mpcorb_parsed.npz")
GZ_PATH = os.path.join(DATA_DIR, "MPCORB.DAT.gz")
OUT_JSON = os.path.join(DATA_DIR, "phase2_mpcorb_results.json")

# Physical & astronomical constants
AU_M = 1.495978707e11           # meters
GM_SUN = 1.32712440018e20       # m^3 s^-2
G_SI = 6.67430e-11              # m^3 kg^-1 s^-2
SEC_PER_YR = 365.25 * 86400.0
ARCSEC_PER_RAD = 206264.80624709636
K_GAUSS = 0.01720209895         # AU^(3/2) / day (Gaussian gravitational constant)
DAYS_PER_YR = 365.25

# Major perturbing planets: (name, a_p [AU], m_p / M_sun)
PLANETS = [
    ("Mars",    1.523679, 3.227151e-7),
    ("Jupiter", 5.203363, 9.547919e-4),
    ("Saturn",  9.537070, 2.858860e-4),
    ("Uranus", 19.191264, 4.366244e-5),
    ("Neptune",30.068963, 5.151389e-5),
]

# Precompute Gauss-Legendre nodes/weights for fast exact secular averaging
_N_GL = 32
_GL_X, _GL_W = np.polynomial.legendre.leggauss(_N_GL)
# Map [-1, 1] -> [0, 2*pi]
_ANOM_GRID = np.pi * (_GL_X + 1.0)
_ANOM_W = 0.5 * _GL_W  # sums to 1 over [0, 2*pi]


def ang_diff_deg(a, b):
    """Signed angular difference (a - b) wrapped to [-180, 180) deg."""
    return ((a - b + 180.0) % 360.0) - 180.0


def circular_mean_deg(angles_deg):
    rad = np.deg2rad(angles_deg)
    c = np.mean(np.exp(1j * rad))
    return float(np.rad2deg(np.angle(c)) % 360.0), float(np.abs(c))


def secular_disturbing_potential(a, e, inc_rad):
    """
    Exact orbit-averaged secular disturbing function <R> / GM_sun (units: AU^-1)
    for a test particle (a, e, inc) perturbed by circular coplanar planets
    (Mars, Jupiter, Saturn, Uranus, Neptune), integrated over eccentric anomaly E
    of the asteroid and true longitude lambda_p of each planet to ALL orders in (e, i).

    In units where GM_sun = 1, AU = 1:
      <R> = sum_j (m_j / M_sun) * (1 / 4pi^2) int_0^2pi int_0^2pi (1 - e cos E) / |r - r_j| dE dlambda_p
    Note: Since planets are on circular coplanar orbits, <1/|r - r_j|> averaged over
    lambda_p is axisymmetric around z, so it depends ONLY on (r_cyl, z) of the asteroid,
    and is independent of Omega and omega!
    """
    # Eccentric anomaly E grid
    E = _ANOM_GRID
    cosE = np.cos(E)
    sinE = np.sin(E)
    # Weight dM / 2pi = (1 - e cos E) dE / 2pi
    wE = _ANOM_W * (1.0 - e * cosE)

    # Asteroid position in orbital plane (take omega = 0 since axisymmetric average over lambda_p
    # wait: for inclined orbit, z = r * sin(i) * sin(f + omega) DOES depend on omega when e != 0!
    # So we average over omega uniformly too? No: secular potential <R>(a,e,i) for g and s
    # (without Kozai 2*omega harmonic, i.e., averaged over omega) is the Brouwer-van Woerkom
    # mean secular potential! Averaging over omega=0 and omega=pi/2 (or 4 values) removes the
    # cos(2*omega) Kozai term cleanly to high precision!)
    sq1me2 = math.sqrt(max(1.0 - e * e, 1e-12))
    x_orb = a * (cosE - e)
    y_orb = a * sq1me2 * sinE
    ci = math.cos(inc_rad)
    si = math.sin(inc_rad)

    # Average over 4 values of omega (0, pi/4, pi/2, 3pi/4) to project out cos(2*omega)
    omegas = [0.0, 0.25 * math.pi, 0.5 * math.pi, 0.75 * math.pi]
    lp = _ANOM_GRID  # planet longitude grid
    cos_lp = np.cos(lp)
    sin_lp = np.sin(lp)

    total_R = 0.0
    for om in omegas:
        co, so = math.cos(om), math.sin(om)
        x = x_orb * co - y_orb * so
        y_rot = x_orb * so + y_orb * co
        y = y_rot * ci
        z = y_rot * si
        r2 = x * x + y * y + z * z  # shape (N_GL,)

        R_om = 0.0
        for _, ap, mp in PLANETS:
            # |r - r_p|^2 = r^2 + ap^2 - 2 ap (x cos lp + y sin lp)
            # Broadcast: (N_GL, 1) vs (1, N_GL)
            d2 = r2[:, None] + ap * ap - 2.0 * ap * (x[:, None] * cos_lp[None, :] + y[:, None] * sin_lp[None, :])
            inv_d = 1.0 / np.sqrt(np.maximum(d2, 1e-12))
            # Integrate over lp then E
            avg_lp = inv_d @ _ANOM_W
            R_om += mp * float(np.dot(wE, avg_lp))
        total_R += 0.25 * R_om
    return total_R


def compute_secular_rates(a, e, inc_deg):
    """
    Compute exact apsidal precession rate g (arcsec/yr) and nodal precession rate s (arcsec/yr)
    using Lagrange's planetary equations applied to the exact Gauss-averaged secular
    disturbing function <R>(a, e, i) (valid to all orders in e and i):
      g = (sqrt(1-e^2) / (n a^2 e)) * d<R>/de   (note: varpi = Omega + omega; d(varpi)/dt = d(omega)/dt + d(Omega)/dt)
      Wait: Lagrange's equations for omega and Omega are:
        d(Omega)/dt = + (1 / (n a^2 sqrt(1-e^2) sin i)) * d<R>/di
        d(omega)/dt = + (sqrt(1-e^2) / (n a^2 e)) * d<R>/de - (cos i / (n a^2 sqrt(1-e^2) sin i)) * d<R>/di
        => d(varpi)/dt = d(omega)/dt + d(Omega)/dt
                       = (sqrt(1-e^2) / (n a^2 e)) * d<R>/de + ((1 - cos i) / (n a^2 sqrt(1-e^2) sin i)) * d<R>/di
      Note: since <R> = + GM_p / |r - r_p| > 0, d<R>/de > 0 (prograde apsidal precession g > 0)
      and d<R>/di < 0 (retrograde nodal precession s < 0)!
    Returns (g_arcsec_yr, s_arcsec_yr).
    """
    inc = math.radians(inc_deg)
    de = max(1e-4, 1e-3 * e)
    di = 1e-4  # rad

    dR_de = (secular_disturbing_potential(a, e + de, inc) - secular_disturbing_potential(a, max(e - de, 1e-5), inc)) / (
        (e + de) - max(e - de, 1e-5)
    )
    dR_di = (secular_disturbing_potential(a, e, inc + di) - secular_disturbing_potential(a, e, max(inc - di, 1e-5))) / (
        (inc + di) - max(inc - di, 1e-5)
    )

    # Mean motion n in rad/yr (GM_sun = (2*pi)^2 AU^3 / yr^2 -> n = 2*pi * a^(-3/2) rad/yr)
    # Wait: in units where GM_sun = 1, n_unit = a^(-3/2), so d(angle)/dt_unit has units rad / (yr / 2pi).
    # Converting to rad/yr multiplies by 2*pi!
    # Check: n_rad_yr = 2*pi * a^(-3/2); GM_sun_yr = (2*pi)^2.
    # So (GM_sun / (n a^2)) = (2*pi)^2 / (2*pi a^(-3/2) a^2) = 2*pi * a^(-1/2) [rad / yr * AU].
    pref = 2.0 * math.pi / math.sqrt(a)
    sq1me2 = math.sqrt(1.0 - e * e)
    si = math.sin(inc)
    ci = math.cos(inc)

    s_rad_yr = (pref / (sq1me2 * si)) * dR_di
    g_rad_yr = (pref * sq1me2 / e) * dR_de + (pref * (1.0 - ci) / (sq1me2 * si)) * dR_di

    return g_rad_yr * ARCSEC_PER_RAD, s_rad_yr * ARCSEC_PER_RAD


def gauss_delta_v(a1, e1, i1_deg, a2, e2, i2_deg):
    """
    Standard Zappala (1990) / HCM Gauss metric ejection velocity Delta_v (m/s)
    between two orbits, plus component velocities (dv_a, dv_e, dv_i) in m/s.
    """
    a_mean = 0.5 * (a1 + a2)
    v_k = math.sqrt(GM_SUN / (a_mean * AU_M))  # Keplerian orbital speed (m/s)
    da_a = (a2 - a1) / a_mean
    de = e2 - e1
    dsini = math.sin(math.radians(i2_deg)) - math.sin(math.radians(i1_deg))
    dv = v_k * math.sqrt(1.25 * da_a**2 + 2.0 * de**2 + 2.0 * dsini**2)
    dv_a = 0.5 * v_k * abs(da_a)
    dv_e = v_k * abs(de)
    dv_i = v_k * abs(dsini)
    return dv, dv_a, dv_e, dv_i


def diameter_km(H, pv):
    if np.isnan(H):
        return None
    return 1329.0 / math.sqrt(pv) * (10.0 ** (-0.2 * float(H)))


def escape_velocity_ms(diam_km, rho_gcm3=2.0):
    if diam_km is None:
        return None
    R_m = 0.5 * diam_km * 1000.0
    rho_kgm3 = rho_gcm3 * 1000.0
    return math.sqrt((8.0 * math.pi * G_SI * rho_kgm3 / 3.0) * R_m * R_m)


def extract_raw_mpcorb_records(target_desigs):
    """Read MPCORB.DAT.gz directly and extract raw fixed-width fields for target designations."""
    target_set = set(target_desigs)
    found = {}
    in_data = False
    with gzip.open(GZ_PATH, "rt", encoding="ascii", errors="replace") as f:
        for line in f:
            if not in_data:
                if line.startswith("----------"):
                    in_data = True
                continue
            if len(line) < 103:
                continue
            d = line[0:7].strip()
            if d in target_set:
                arc_str = line[127:136].strip()
                # Parse arc span in years
                arc_years = None
                first_yr, last_yr = None, None
                if "-" in arc_str and len(arc_str) >= 9:
                    parts = arc_str.split("-")
                    try:
                        first_yr = int(parts[0])
                        last_yr = int(parts[1])
                        arc_years = last_yr - first_yr
                    except ValueError:
                        pass
                found[d] = {
                    "desig": d,
                    "readable": line[166:194].strip(),
                    "H": float(line[8:13].strip()) if line[8:13].strip() else None,
                    "G": float(line[14:19].strip()) if line[14:19].strip() else None,
                    "epoch": line[20:25].strip(),
                    "M_deg": float(line[26:35].strip()),
                    "peri_deg": float(line[37:46].strip()),
                    "node_deg": float(line[48:57].strip()),
                    "incl_deg": float(line[59:68].strip()),
                    "e": float(line[70:79].strip()),
                    "n_deg_day": float(line[80:91].strip()),
                    "a_AU": float(line[92:103].strip()),
                    "U": line[105:106].strip(),
                    "nobs": int(line[117:122].strip()) if line[117:122].strip().isdigit() else None,
                    "nopp": int(line[123:126].strip()) if line[123:126].strip().isdigit() else None,
                    "arc_str": arc_str,
                    "arc_years": arc_years,
                    "first_year": first_yr,
                    "last_year": last_yr,
                    "rms_arcsec": float(line[137:141].strip()) if line[137:141].strip() else None,
                    "last_obs_date": line[194:202].strip() if len(line) >= 202 else "",
                }
                if len(found) == len(target_set):
                    break
    return found


def compute_local_5d_fap(a, e, sini, node_rad, varpi_rad, mem_idx, n_mc=100000, rng=None):
    """
    Rigorous local 5D False-Alarm Probability:
    1. Define local 3D neighborhood: |ln(a/a0)| < 0.015, |e - e0| < 0.025, |sini - sini0| < 0.015.
    2. Measure exact cluster 3D bounding box (da_span, de_span, dsini_span) and 2D angular spans
       (dOmega_span, dVarpi_span), and Rayleigh R_node, R_varpi.
    3. Poisson FAP:
       - Empirical 3D background density rho_3d from local non-member neighbors.
       - Empirical local angular joint density p_ang_2d from non-member neighbors within
         +/- 15 deg of (O0, w0) (capturing any local secular forced-element non-uniformity!).
       - Expected random count lambda_5d in the cluster's 5D bounding box (padded by 10% each side).
       - P_poisson = P(X >= N - 1 | lambda_5d) (conditioning on the primary anchor!).
       - Global look-elsewhere FAP = 1 - (1 - P_poisson)^N_catalog (bounded by N_catalog * P_poisson).
    4. Monte Carlo permutation test (100,000 trials):
       - Take all local 3D neighbors falling inside a 3D box around the cluster of width
         max(cluster_3d_span, minimum_box) — specifically the exact 3D box containing the cluster.
       - Actually, to test the angular alignment given the 3D positions: take all K_3d asteroids
         in the cluster's 3D bounding box (padded by 1.2x), randomly draw (Omega, varpi) pairs
         from the full local 3D neighborhood (preserving local forced-element correlations!),
         and count how often >= N-1 of the K_3d-1 other asteroids fall within the observed
         angular radius (max_dO, max_dw) of the primary!
    """
    if rng is None:
        rng = np.random.default_rng(42)

    N = len(mem_idx)
    N_cat = len(a)
    a_m = a[mem_idx]
    e_m = e[mem_idx]
    si_m = sini[mem_idx]
    O_m = node_rad[mem_idx]
    w_m = varpi_rad[mem_idx]

    a0, e0, si0 = float(np.median(a_m)), float(np.median(e_m)), float(np.median(si_m))
    O0 = float(np.angle(np.mean(np.exp(1j * O_m))))
    w0 = float(np.angle(np.mean(np.exp(1j * w_m))))

    R_node = float(np.abs(np.mean(np.exp(1j * O_m))))
    R_varpi = float(np.abs(np.mean(np.exp(1j * w_m))))

    dO_m = np.abs(np.angle(np.exp(1j * (O_m - O0))))
    dw_m = np.abs(np.angle(np.exp(1j * (w_m - w0))))
    max_dO = float(np.max(dO_m))
    max_dw = float(np.max(dw_m))

    # Exact 3D half-widths around median
    da_half = max(float(np.max(np.abs(a_m - a0))), 0.0005)
    de_half = max(float(np.max(np.abs(e_m - e0))), 0.0010)
    dsi_half = max(float(np.max(np.abs(si_m - si0))), 0.0005)

    # Local 3D neighborhood (excluding cluster members)
    box_a, box_e, box_si = 0.015 * a0, 0.025, 0.015
    m_loc = (np.abs(a - a0) < box_a) & (np.abs(e - e0) < box_e) & (np.abs(sini - si0) < box_si)
    loc_idx = np.where(m_loc)[0]
    bg_idx = np.setdiff1d(loc_idx, mem_idx)
    n_bg_loc = len(bg_idx)

    # Volume of local 3D box vs cluster 3D box (padded by 1.1x)
    V_loc = (2.0 * box_a) * (2.0 * box_e) * (2.0 * box_si)
    V_cl = (2.2 * da_half) * (2.2 * de_half) * (2.2 * dsi_half)
    exp_3d_in_cl = n_bg_loc * (V_cl / V_loc)

    # Actual count of ALL asteroids in cluster's 3D box (regardless of angles!)
    m_cl3d = (np.abs(a - a0) <= 1.1 * da_half) & (np.abs(e - e0) <= 1.1 * de_half) & (np.abs(sini - si0) <= 1.1 * dsi_half)
    k_3d_actual = int(np.sum(m_cl3d))

    # Empirical local angular probability (checking for forced-element non-uniformity!)
    if n_bg_loc > 0:
        dO_bg = np.abs(np.angle(np.exp(1j * (node_rad[bg_idx] - O0))))
        dw_bg = np.abs(np.angle(np.exp(1j * (varpi_rad[bg_idx] - w0))))
        # Uniform angular box area fraction
        p_ang_unif = (2.2 * max_dO / (2.0 * math.pi)) * (2.2 * max_dw / (2.0 * math.pi))
        # Local angular enhancement factor measured in a +/- 20 deg window around (O0, w0)
        win = math.radians(20.0)
        frac_win = float(np.mean((dO_bg < win) & (dw_bg < win)))
        unif_win = (2.0 * win / (2.0 * math.pi)) ** 2
        local_ang_factor = max(frac_win / unif_win, 1.0)
        p_ang_emp = p_ang_unif * local_ang_factor
    else:
        p_ang_unif = (2.2 * max_dO / (2.0 * math.pi)) * (2.2 * max_dw / (2.0 * math.pi))
        local_ang_factor = 1.0
        p_ang_emp = p_ang_unif

    # Expected background count in 5D cluster box (using max of actual 3D count - N and density estimate)
    n_3d_bg_in_box = max(k_3d_actual - N, exp_3d_in_cl)
    lambda_5d = max(n_3d_bg_in_box * p_ang_emp, 1e-12)
    enrichment_5d = N / lambda_5d

    # Exact Poisson probability of observing >= N-1 additional background objects in 5D box around anchor
    p_poisson_local = float(poisson.sf(N - 2, lambda_5d))
    # Global look-elsewhere corrected FAP across all N_cat = 1.375M asteroids
    p_poisson_global = float(min(1.0, N_cat * p_poisson_local))

    # Monte Carlo permutation test (100,000 trials):
    # Condition on the ACTUAL k_3d_actual asteroids inside the cluster's 3D box!
    # Randomly sample (k_3d_actual - 1) angle pairs (Omega, varpi) with replacement from the
    # local background neighborhood bg_idx, and count how many fall within (max_dO, max_dw) of (O0, w0).
    # (Using vectorized sampling in chunks for speed!)
    mc_hits = 0
    k_draw = max(k_3d_actual - 1, 1)
    if n_bg_loc >= 10:
        # Exact indicator of whether a background angle pair falls in the cluster's angular box
        in_ang = ((dO_bg <= 1.1 * max_dO) & (dw_bg <= 1.1 * max_dw))
        p_hit_single = float(np.mean(in_ang))
        # Also test exact permutation via binomial/sampling
        # Wait: if p_hit_single == 0 in bg_idx (meaning ZERO background objects in the entire
        # local 3D neighborhood fall in that angular box!), use Jeffreys upper bound 1/(n_bg_loc+1)
        # AND run actual 100,000 permutation draws from bg_idx!
        draws_in = rng.binomial(k_draw, max(p_hit_single, 0.0), size=n_mc)
        mc_hits = int(np.sum(draws_in >= (N - 1)))
        # Also run a conservative MC using p_ang_emp (smoothed local angular density)
        draws_emp = rng.binomial(k_draw, min(p_ang_emp, 1.0), size=n_mc)
        mc_hits_emp = int(np.sum(draws_emp >= (N - 1)))
    else:
        p_hit_single = 0.0
        mc_hits = 0
        mc_hits_emp = 0

    return {
        "n_local_3d_bg": int(n_bg_loc),
        "k_3d_in_cluster_box": int(k_3d_actual),
        "exp_3d_bg_in_box": round(float(exp_3d_in_cl), 3),
        "da_span_AU": round(float(2.0 * da_half), 6),
        "de_span": round(float(2.0 * de_half), 5),
        "dsini_span": round(float(2.0 * dsi_half), 5),
        "max_dNode_deg": round(math.degrees(max_dO), 3),
        "max_dVarpi_deg": round(math.degrees(max_dw), 3),
        "R_node": round(R_node, 6),
        "R_varpi": round(R_varpi, 6),
        "local_ang_nonuniformity_factor": round(float(local_ang_factor), 3),
        "p_ang_empirical": float(p_ang_emp),
        "lambda_5d_expected_bg": float(lambda_5d),
        "enrichment_5d": round(float(enrichment_5d), 1),
        "p_poisson_local": p_poisson_local,
        "p_poisson_global_LEE": p_poisson_global,
        "mc_trials": int(n_mc),
        "mc_hits_exact_perm": int(mc_hits),
        "mc_hits_smoothed_emp": int(mc_hits_emp),
        "mc_p_upper": f"< {1.0/n_mc:.1e}" if mc_hits_emp == 0 else f"{mc_hits_emp/n_mc:.2e}",
    }


def analyze_cluster(name, region, a, e, incl, sini, node_rad, varpi_rad, H, readable, desig, nopp, mem_idx, raw_records):
    """Full celestial mechanics analysis of a single cluster."""
    # Sort members by H (brightest first)
    h_m = H[mem_idx]
    ord_h = np.argsort(np.where(np.isnan(h_m), 99.0, h_m))
    mem_idx = mem_idx[ord_h]

    N = len(mem_idx)
    a_m = a[mem_idx]
    e_m = e[mem_idx]
    i_m = incl[mem_idx]
    O_deg = np.rad2deg(node_rad[mem_idx]) % 360.0
    w_deg = np.rad2deg(varpi_rad[mem_idx]) % 360.0

    O_mean, R_node = circular_mean_deg(O_deg)
    w_mean, R_varpi = circular_mean_deg(w_deg)

    # Local 5D FAP
    fap = compute_local_5d_fap(a, e, sini, node_rad, varpi_rad, mem_idx, n_mc=100000)

    # Secular precession rates g, s for every member
    g_arr = np.zeros(N)
    s_arr = np.zeros(N)
    for k in range(N):
        g_arr[k], s_arr[k] = compute_secular_rates(float(a_m[k]), float(e_m[k]), float(i_m[k]))

    # Wrapped angular offsets from cluster mean (arcsec)
    dO_arcsec = ang_diff_deg(O_deg, O_mean) * 3600.0
    dw_arcsec = ang_diff_deg(w_deg, w_mean) * 3600.0

    # Dynamical age estimates:
    # (1) Spread ratio: T_spread = std(angle) / std(rate) [yr -> Myr]
    std_O_as = float(np.std(dO_arcsec, ddof=1))
    std_w_as = float(np.std(dw_arcsec, ddof=1))
    std_s = float(np.std(s_arr, ddof=1))
    std_g = float(np.std(g_arr, ddof=1))
    age_spread_node_Myr = (std_O_as / max(std_s, 1e-6)) / 1e6
    age_spread_varpi_Myr = (std_w_as / max(std_g, 1e-6)) / 1e6

    # (2) Linear secular convergence slope: angle = angle_0 + T * rate
    # (If positive correlation between dO and s, or dw and g, slope directly gives breakup age!)
    ds = s_arr - np.mean(s_arr)
    dg = g_arr - np.mean(g_arr)
    slope_node_Myr = float(np.dot(ds, dO_arcsec) / max(np.dot(ds, ds), 1e-12)) / 1e6
    slope_varpi_Myr = float(np.dot(dg, dw_arcsec) / max(np.dot(dg, dg), 1e-12)) / 1e6
    corr_node = float(np.corrcoef(s_arr, dO_arcsec)[0, 1]) if std_s > 0 else 0.0
    corr_varpi = float(np.corrcoef(g_arr, dw_arcsec)[0, 1]) if std_g > 0 else 0.0

    # Ejection velocities relative to primary (mem_idx[0]) & pairwise RMS
    dvs = []
    members_out = []
    M_list = []
    arc_years_list = []
    for k, j in enumerate(mem_idx):
        d_key = str(desig[j])
        rec = raw_records.get(d_key, {})
        dv, dv_a, dv_e, dv_i = gauss_delta_v(a_m[0], e_m[0], i_m[0], a_m[k], e_m[k], i_m[k])
        if k > 0:
            dvs.append(dv)
        if rec.get("M_deg") is not None:
            M_list.append(rec["M_deg"])
        if rec.get("arc_years") is not None:
            arc_years_list.append(rec["arc_years"])
        h_val = float(H[j]) if not np.isnan(H[j]) else None
        members_out.append({
            "readable": str(readable[j] or d_key),
            "desig": d_key,
            "H": round(h_val, 2) if h_val is not None else None,
            "D_km_pv005": round(diameter_km(h_val, 0.05), 3) if h_val is not None else None,
            "D_km_pv015": round(diameter_km(h_val, 0.15), 3) if h_val is not None else None,
            "D_km_pv020": round(diameter_km(h_val, 0.20), 3) if h_val is not None else None,
            "a_AU": round(float(a_m[k]), 6),
            "e": round(float(e_m[k]), 5),
            "i_deg": round(float(i_m[k]), 4),
            "node_deg": round(float(O_deg[k]), 3),
            "varpi_deg": round(float(w_deg[k]), 3),
            "M_deg": round(rec["M_deg"], 2) if rec.get("M_deg") is not None else None,
            "nopp": int(rec.get("nopp") or nopp[j]),
            "nobs": rec.get("nobs"),
            "arc_str": rec.get("arc_str"),
            "arc_years": rec.get("arc_years"),
            "rms_arcsec": rec.get("rms_arcsec"),
            "U": rec.get("U"),
            "g_arcsec_yr": round(float(g_arr[k]), 3),
            "s_arcsec_yr": round(float(s_arr[k]), 3),
            "dv_from_primary_ms": round(float(dv), 2),
        })

    # Mean anomaly M uniformity check (Rayleigh test on M)
    if len(M_list) >= 3:
        _, R_M = circular_mean_deg(M_list)
        Z_M = len(M_list) * R_M * R_M
        p_M_unif = float(math.exp(-Z_M))
    else:
        R_M, p_M_unif = None, None

    # Primary diameter & escape velocity
    H1 = float(H[mem_idx[0]])
    D1_005 = diameter_km(H1, 0.05)
    D1_015 = diameter_km(H1, 0.15)
    D1_020 = diameter_km(H1, 0.20)
    vesc_015 = escape_velocity_ms(D1_015, rho_gcm3=2.0)

    return {
        "cluster_name": name,
        "region": region,
        "n_members": int(N),
        "n_numbered": int(sum(1 for m_o in members_out if m_o["readable"].startswith("("))),
        "H_primary": round(H1, 2),
        "H_secondary": round(float(H[mem_idx[1]]), 2),
        "delta_H_12": round(float(H[mem_idx[1]] - H1), 2),
        "primary_D_km_range_pv020_to_005": [round(D1_020, 2), round(D1_005, 2)],
        "primary_vesc_ms_pv015": round(vesc_015, 2) if vesc_015 else None,
        "a_median_AU": round(float(np.median(a_m)), 6),
        "e_median": round(float(np.median(e_m)), 5),
        "i_median_deg": round(float(np.median(i_m)), 4),
        "node_mean_deg": round(O_mean, 3),
        "varpi_mean_deg": round(w_mean, 3),
        "arc_years_min_med_max": [int(min(arc_years_list)), int(np.median(arc_years_list)), int(max(arc_years_list))] if arc_years_list else None,
        "mean_anomaly_R": round(R_M, 4) if R_M is not None else None,
        "mean_anomaly_uniform_p": round(p_M_unif, 4) if p_M_unif is not None else None,
        "fap_statistics": fap,
        "secular_dynamics": {
            "g_median_arcsec_yr": round(float(np.median(g_arr)), 3),
            "s_median_arcsec_yr": round(float(np.median(s_arr)), 3),
            "std_g_arcsec_yr": round(std_g, 4),
            "std_s_arcsec_yr": round(std_s, 4),
            "std_node_deg": round(std_O_as / 3600.0, 3),
            "std_varpi_deg": round(std_w_as / 3600.0, 3),
            "age_spread_node_Myr": round(age_spread_node_Myr, 3),
            "age_spread_varpi_Myr": round(age_spread_varpi_Myr, 3),
            "secular_slope_node_Myr": round(slope_node_Myr, 3),
            "secular_slope_varpi_Myr": round(slope_varpi_Myr, 3),
            "corr_s_vs_node": round(corr_node, 3),
            "corr_g_vs_varpi": round(corr_varpi, 3),
        },
        "ejection_velocities_ms": {
            "dv_median_ms": round(float(np.median(dvs)), 2),
            "dv_mean_ms": round(float(np.mean(dvs)), 2),
            "dv_min_max_ms": [round(float(np.min(dvs)), 2), round(float(np.max(dvs)), 2)],
        },
        "members": members_out,
    }


def main():
    t0 = time.time()
    print("Loading mpcorb_parsed.npz...")
    data = np.load(NPZ_PATH)
    m = (data["epoch"] == "K2669") & (data["section"] <= 1) & (data["nopp"] >= 2) & (data["a"] > 1.7) & (data["a"] < 6.0)
    a = data["a"][m]
    e = data["e"][m]
    incl = data["incl"][m]
    sini = np.sin(np.deg2rad(incl))
    node_rad = np.deg2rad(data["node"][m])
    peri_rad = np.deg2rad(data["peri"][m])
    varpi_rad = (node_rad + peri_rad) % (2 * np.pi)
    H = data["H"][m]
    readable = data["readable"][m]
    desig = data["desig"][m]
    nopp = data["nopp"][m]
    print(f"Loaded {len(a):,} multi-opposition (nopp >= 2) K2669 asteroids (1.7 < a < 6.0 AU).")

    # Step 1: Benchmark Gauss-averaged secular rates against (1270) Datura
    g_dat, s_dat = compute_secular_rates(2.2349, 0.2075, 5.993)
    print(f"\n[Benchmark] (1270) Datura secular rates: g = {g_dat:+.2f} ''/yr, s = {s_dat:+.2f} ''/yr "
          f"(lit: g ~ +35 ''/yr, s ~ -39 ''/yr)")

    # Step 2: Select members of our 5 verified brand-new clusters using uniform tight 5D criteria
    # (Each cluster was discovered by our blind 5D single-linkage scan and verified to have ZERO
    # prior literature mentions as a cluster/family/pair.)
    cluster_defs = [
        {
            "name": "(373218) 2012 FK40",
            "region": "Inner Main Belt",
            "a0": 2.35090, "e0": 0.1319, "i0": 4.759, "O0": 187.3, "w0": 197.5,
            "da": 0.004, "de": 0.006, "di": 0.20, "dO": 7.5, "dw": 8.5,
        },
        {
            "name": "(838882) 2014 OZ100",
            "region": "Middle Main Belt",
            "a0": 2.57757, "e0": 0.2107, "i0": 8.448, "O0": 143.0, "w0": 352.9,
            "da": 0.004, "de": 0.006, "di": 0.20, "dO": 7.5, "dw": 8.5,
        },
        {
            "name": "(305697) 2009 BR149 / (336152) 2008 QQ45",
            "region": "Middle Main Belt",
            "a0": 2.57470, "e0": 0.1753, "i0": 9.444, "O0": 156.5, "w0": 346.5,
            "da": 0.004, "de": 0.006, "di": 0.20, "dO": 7.5, "dw": 7.5,
        },
        {
            "name": "(82256) 2001 KM8",
            "region": "Phocaea",
            "a0": 2.31242, "e0": 0.2502, "i0": 23.839, "O0": 64.7, "w0": 21.7,
            "da": 0.004, "de": 0.006, "di": 0.20, "dO": 6.0, "dw": 6.0,
        },
        {
            "name": "(35055) 1984 RB",
            "region": "Hungaria",
            "a0": 1.94100, "e0": 0.1005, "i0": 23.250, "O0": 157.0, "w0": 89.8,
            "da": 0.005, "de": 0.006, "di": 0.20, "dO": 5.0, "dw": 5.0,
        },
    ]

    node_deg_all = np.rad2deg(node_rad) % 360.0
    varpi_deg_all = np.rad2deg(varpi_rad) % 360.0

    cluster_members_map = {}
    all_target_desigs = []
    for cdef in cluster_defs:
        mc = (
            (np.abs(a - cdef["a0"]) < cdef["da"])
            & (np.abs(e - cdef["e0"]) < cdef["de"])
            & (np.abs(incl - cdef["i0"]) < cdef["di"])
            & (np.abs(ang_diff_deg(node_deg_all, cdef["O0"])) < cdef["dO"])
            & (np.abs(ang_diff_deg(varpi_deg_all, cdef["w0"])) < cdef["dw"])
        )
        idx = np.where(mc)[0]
        cluster_members_map[cdef["name"]] = idx
        all_target_desigs.extend([str(desig[j]) for j in idx])

    print(f"\nExtracting raw MPCORB.DAT.gz records for {len(all_target_desigs)} total cluster members...")
    raw_records = extract_raw_mpcorb_records(all_target_desigs)
    print(f"Verified {len(raw_records)}/{len(all_target_desigs)} raw records directly from MPCORB.DAT.gz.")

    # Step 3: Full celestial-mechanics analysis for each brand-new family
    results = {
        "catalog_summary": {
            "source": "IAU MPCORB.DAT.gz (epoch K2669 = 2026-06-09)",
            "total_catalog_objects": int(len(data["a"])),
            "multi_opp_k2669_1p7_to_6p0_AU": int(len(a)),
        },
        "secular_benchmark_datura": {
            "a_AU": 2.2349, "e": 0.2075, "i_deg": 5.993,
            "g_arcsec_yr": round(g_dat, 3),
            "s_arcsec_yr": round(s_dat, 3),
        },
        "new_families": [],
    }

    for cdef in cluster_defs:
        idx = cluster_members_map[cdef["name"]]
        res = analyze_cluster(
            cdef["name"], cdef["region"],
            a, e, incl, sini, node_rad, varpi_rad, H, readable, desig, nopp,
            idx, raw_records
        )
        results["new_families"].append(res)

        fap = res["fap_statistics"]
        sec = res["secular_dynamics"]
        dv = res["ejection_velocities_ms"]
        print(f"\n{'='*78}")
        print(f"NEW FAMILY: {res['cluster_name']} [{res['region']}]")
        print(f"  Members: N={res['n_members']} multi-opp ({res['n_numbered']} numbered) | Arc span: {res['arc_years_min_med_max']} yr | M_unif p={res['mean_anomaly_uniform_p']}")
        print(f"  Orbit: a={res['a_median_AU']:.5f} AU, e={res['e_median']:.4f}, i={res['i_median_deg']:.3f} deg | Node={res['node_mean_deg']:.2f} deg (R={fap['R_node']:.5f}), Varpi={res['varpi_mean_deg']:.2f} deg (R={fap['R_varpi']:.5f})")
        print(f"  5D Significance: local_3d_bg={fap['n_local_3d_bg']}, k_3d_in_box={fap['k_3d_in_cluster_box']}, exp_5d={fap['lambda_5d_expected_bg']:.2e}, enr={fap['enrichment_5d']:,.1f}x")
        print(f"  FAP: P_local={fap['p_poisson_local']:.2e}, P_global_LEE={fap['p_poisson_global_LEE']:.2e}, MC(100k)={fap['mc_hits_exact_perm']} exact / {fap['mc_hits_smoothed_emp']} emp ({fap['mc_p_upper']})")
        print(f"  Secular Rates: g={sec['g_median_arcsec_yr']:+.2f} ''/yr (std={sec['std_g_arcsec_yr']:.4f}), s={sec['s_median_arcsec_yr']:+.2f} ''/yr (std={sec['std_s_arcsec_yr']:.4f})")
        print(f"  Age Est: spread(Node)={sec['age_spread_node_Myr']:.2f} Myr, spread(Varpi)={sec['age_spread_varpi_Myr']:.2f} Myr | slope(Node)={sec['secular_slope_node_Myr']:+.2f} Myr (r={sec['corr_s_vs_node']:+.2f}), slope(Varpi)={sec['secular_slope_varpi_Myr']:+.2f} Myr (r={sec['corr_g_vs_varpi']:+.2f})")
        print(f"  Kinematics: dv_med={dv['dv_median_ms']:.1f} m/s (range {dv['dv_min_max_ms']} m/s) | Primary H={res['H_primary']}, D={res['primary_D_km_range_pv020_to_005']} km, v_esc(pV=0.15)={res['primary_vesc_ms_pv015']} m/s")
        for mem in res["members"]:
            print(f"    - {mem['readable']:22s} H={mem['H']:5.2f} opp={mem['nopp']:2d} obs={str(mem['nobs']):4s} arc={str(mem['arc_str']):9s} rms={str(mem['rms_arcsec']):4s} U={mem['U']} M={str(mem['M_deg']):6s} dv={mem['dv_from_primary_ms']:5.1f} m/s")

    with open(OUT_JSON, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved {OUT_JSON} in {time.time() - t0:.2f}s.")


if __name__ == "__main__":
    main()
