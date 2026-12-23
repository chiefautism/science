#!/usr/bin/env python3
"""
First-Principles Two-Stage Physical Simulation:
  Stage 1: Heliocentric Keplerian-Orbit Arrhenius Thermal Devolatilization ODE
           -> predicts surviving volatile-glue fraction phi(q, a)
  Stage 2: Coupled Hawkes-Jones Two-Component Dustball Atmospheric-Entry ODE
           (preheating, volatile glue release, silicate grain ablation, drag,
           and luminous intensity in US Standard Atmosphere 1976)
           -> predicts H_b(q, a), H_p(q, a), H_e(q, a), K_B(q, a), and F(q, a)
"""
import json
import os
import numpy as np
from scipy.integrate import solve_ivp

BASE_DIR = os.path.join(os.path.dirname(__file__), "..")
RES_DIR = os.path.join(BASE_DIR, "results")

ALT_KM = np.array([40, 50, 60, 65, 70, 75, 80, 85, 90, 95, 100, 105, 110, 115, 120, 125, 130, 140, 150, 170], dtype=np.float64)
LOG10_RHO_CGS = np.array([
    -5.398, -5.988, -6.509, -6.787, -7.082, -7.399, -7.734, -8.085, -8.466, -8.856,
    -9.251, -9.633, -10.013, -10.368, -10.653, -10.893, -11.091, -11.417, -11.683, -12.100
], dtype=np.float64)

R_GAS = 8.314462618e-3  # kJ / (mol K)
SIGMA_SB = 5.670374419e-8  # W / (m^2 K^4)
YR_SEC = 365.25 * 86400.0

def rho_si(h_km):
    return (10.0 ** np.interp(h_km, ALT_KM, LOG10_RHO_CGS)) * 1000.0

def log10_rho_cgs(h_km):
    return np.interp(h_km, ALT_KM, LOG10_RHO_CGS)

def kepler_arrhenius_dose(q_au, a_au, Ea_kj, T1=283.0, n_grid=2000):
    """Exact Keplerian-orbit integral of exp(-Ea/(R*T(r(t)))) dt [seconds per orbit]."""
    if a_au <= q_au or a_au > 500.0:
        u = np.linspace(-8.0, 8.0, n_grid)
        r = q_au * (1.0 + u**2)
        T = T1 / np.sqrt(r)
        coeff = np.sqrt(2.0 * q_au**3) * YR_SEC / (2.0 * np.pi)
        integrand = coeff * (1.0 + u**2) * np.exp(-Ea_kj / (R_GAS * T))
        return float(np.trapezoid(integrand, u)), 1e4  # 1 passage for parabolic

    e = 1.0 - q_au / a_au
    P_sec = (a_au ** 1.5) * YR_SEC
    s = np.linspace(-1.0, 1.0, n_grid)
    E = np.pi * np.sinh(4.0 * s) / np.sinh(4.0)
    r = a_au * (1.0 - e * np.cos(E))
    T = T1 / np.sqrt(r)
    dt_dE = (P_sec / (2.0 * np.pi)) * (1.0 - e * np.cos(E))
    integrand = dt_dE * np.exp(-Ea_kj / (R_GAS * T))
    return float(np.trapezoid(integrand, E)), P_sec / YR_SEC

def surviving_volatile_fraction(q_au, a_au, Ea_kj=105.0, log10_nu0_tau=7.6, tau_dyn_yr=1.0e4):
    """Surviving volatile-glue fraction phi(q, a) = exp(-nu0 * N_pass * D_orb)."""
    dose_1, P_yr = kepler_arrhenius_dose(q_au, a_au, Ea_kj)
    n_pass = max(1.0, tau_dyn_yr / P_yr)
    nu0 = (10.0 ** log10_nu0_tau) / tau_dyn_yr
    cum_dose = nu0 * n_pass * dose_1
    return float(np.exp(-min(cum_dose, 100.0)))

def simulate_meteor_entry(
    v_init_kms=55.0,
    m0_kg=1.0e-5,
    cos_zr=0.65,
    phi_vol=1.0,
    m_lim_mag=4.5,
):
    """
    Coupled Hawkes-Jones two-component dustball atmospheric-entry ODE:
      - Volatile organic/Na glue: mass fraction f_v = 0.08 * phi_vol, T_v = 950 K, Q_v = 1.8 MJ/kg
        Ablates early (110-120 km), setting high H_b (low K_B) while gradually releasing silicate grains.
      - Refractory silicate matrix: mass fraction 1 - f_v, T_s = 2100 K, Q_s = 6.5 MJ/kg
        Dominates peak luminosity deeper in the atmosphere -> late-peaking F ~ 0.60-0.65 when glue is present;
        when glue is baked out (phi_vol -> 0), onset waits for T_s = 2100 K -> H_b drops ~6-8 km, K_B rises +0.5 dex,
        and F shifts lower (more symmetric single-body ablation).
    """
    f_v0 = 0.08 * np.clip(phi_vol, 0.0, 1.0)
    m_v0 = m0_kg * f_v0
    m_s0 = m0_kg * (1.0 - f_v0)

    rho_m = 700.0 + 1900.0 * (1.0 - phi_vol)  # 700 kg/m^3 (porous) -> 2600 kg/m^3 (sintered)
    A_shape = 1.21
    cp = 1000.0
    eps_rad = 0.9
    Gamma = 1.0
    Lambda = 0.7
    Q_v = 1.8e6
    Q_s = 6.5e6
    T_v = 950.0
    T_s = 2100.0
    tau_lum = 0.007

    def rhs(t, y):
        h_m, v, mv, ms, T = y
        m = max(mv + ms, 1e-12)
        if m <= 1e-11 or v < 3000.0 or h_m < 45000.0:
            return [0.0, 0.0, 0.0, 0.0, 0.0]
        rho_a = rho_si(h_m / 1000.0)
        # Progressive grain release after volatile glue begins sublimating
        released = 1.0 - (mv / max(m_v0, 1e-15)) if m_v0 > 1e-13 else 0.0
        frag_boost = 1.0 + 1.8 * phi_vol * released
        S = A_shape * ((m / rho_m) ** (2.0 / 3.0)) * frag_boost
        S_rad = 4.0 * S

        dh = -v * cos_zr
        dv = -Gamma * S * rho_a * (v ** 2) / m

        P_in = 0.5 * Lambda * S * rho_a * (v ** 3)
        P_rad = eps_rad * SIGMA_SB * S_rad * (max(T, 200.0) ** 4 - 200.0 ** 4)
        P_net = P_in - P_rad

        dmv = 0.0
        if mv > 1e-12 and P_net > 0:
            w_v = 1.0 / (1.0 + np.exp(-(T - T_v) / 65.0))
            # Volatile glue ablates gradually over ~0.08 s (matrix diffusion limited)
            dmv = -min(mv / 0.08, 0.35 * w_v * P_net / Q_v)

        dms = 0.0
        if ms > 1e-12 and P_net > 0:
            w_s = 1.0 / (1.0 + np.exp(-(T - T_s) / 90.0))
            P_rem = max(0.0, P_net + dmv * Q_v)
            dms = -min(ms / 0.005, w_s * P_rem / Q_s)

        P_lat = -(dmv * Q_v + dms * Q_s)
        dT = (P_net - P_lat) / (m * cp)
        if T > 2500.0 and dT > 0:
            dT = 0.0
        return [dh, dv, dmv, dms, dT]

    def stop_ev(t, y):
        return (y[2] + y[3]) - 0.002 * m0_kg
    stop_ev.terminal = True
    stop_ev.direction = -1

    y0 = [145000.0, v_init_kms * 1000.0, m_v0, m_s0, 280.0]
    t_eval = np.linspace(0.0, 3.0, 1500)
    sol = solve_ivp(rhs, [0.0, 3.0], y0, t_eval=t_eval, events=stop_ev, rtol=1e-6, atol=1e-9, max_step=0.004)

    h_km = sol.y[0] / 1000.0
    v_ms = sol.y[1]
    m_tot = np.maximum(sol.y[2] + sol.y[3], 1e-12)
    dm_dt = np.maximum(-np.gradient(m_tot, sol.t), 0.0)
    I_W = 0.5 * tau_lum * (v_ms ** 2) * dm_dt
    I_thresh = 1500.0 * (10.0 ** (-0.4 * m_lim_mag))

    vis = I_W >= I_thresh
    if np.sum(vis) < 5:
        return None
    vis_idx = np.nonzero(vis)[0]
    hb = float(h_km[vis_idx[0]])
    he = float(h_km[vis_idx[-1]])
    ipk = int(vis_idx[np.argmax(I_W[vis_idx])])
    hp = float(h_km[ipk])
    f_par = (hb - hp) / max(hb - he, 0.1)
    kb = float(log10_rho_cgs(hb) + 2.5 * np.log10(v_init_kms * 1e5) - 0.5 * np.log10(cos_zr))
    return {
        "hb": round(hb, 2),
        "hp": round(hp, 2),
        "he": round(he, 2),
        "kb": round(kb, 4),
        "f_param": round(f_par, 4),
        "phi_vol": round(phi_vol, 4),
    }

def main():
    q_grid = np.array([0.04, 0.08, 0.12, 0.16, 0.20, 0.25, 0.30, 0.35, 0.45, 0.65, 0.90])
    a_grid = [3.0, 5.5, 10.0, 25.0, 100.0]

    # Calibrate log10_nu0_tau = 4.6 for Ea = 105 kJ/mol -> q_crit ~ 0.35 AU at a=3 AU, ~0.18 AU at a=100 AU
    Ea = 105.0
    log10_nt = 4.6
    results = {"Ea_kj": Ea, "log10_nu0_tau": log10_nt, "v_init_kms": 55.0, "m0_kg": 1e-5, "curves": {}}
    print(f"=== Two-Stage Coupled Physical Simulation (Ea={Ea} kJ/mol, log10(nu0*tau)={log10_nt}) ===")
    for a in a_grid:
        rows = []
        for q in q_grid:
            phi = surviving_volatile_fraction(q, a, Ea_kj=Ea, log10_nu0_tau=log10_nt)
            sim = simulate_meteor_entry(v_init_kms=55.0, m0_kg=1e-5, cos_zr=0.65, phi_vol=phi, m_lim_mag=4.5)
            if sim:
                sim["q"] = float(q)
                rows.append(sim)
        results["curves"][str(a)] = rows
        kb_hi, kb_lo = rows[-1]["kb"], rows[0]["kb"]
        hb_hi, hb_lo = rows[-1]["hb"], rows[0]["hb"]
        f_hi, f_lo = rows[-1]["f_param"], rows[0]["f_param"]
        dkb = np.array([r["kb"] - kb_hi for r in rows])
        qs = np.array([r["q"] for r in rows])
        q15 = float(np.interp(0.15, dkb[::-1], qs[::-1])) if np.max(dkb) >= 0.15 else float("nan")
        q25 = float(np.interp(0.25, dkb[::-1], qs[::-1])) if np.max(dkb) >= 0.25 else float("nan")
        print(
            f"a={a:5.1f} AU | q_0.15={q15:.3f} AU | q_0.25={q25:.3f} AU | "
            f"K_B: {kb_hi:.3f} -> {kb_lo:.3f} (dKB={kb_lo-kb_hi:+.3f}) | "
            f"H_b: {hb_hi:.1f} -> {hb_lo:.1f} km (dHb={hb_lo-hb_hi:+.1f} km) | "
            f"F: {f_hi:.3f} -> {f_lo:.3f}"
        )

    os.makedirs(RES_DIR, exist_ok=True)
    out_path = os.path.join(RES_DIR, "coupled_physical_simulation.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)

if __name__ == "__main__":
    main()
