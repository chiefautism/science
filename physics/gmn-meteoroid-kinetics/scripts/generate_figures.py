#!/usr/bin/env python3
"""Generate publication-grade figures for the GMN 3.84M-trajectory discovery study."""
import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE_DIR = os.path.join(os.path.dirname(__file__), "..")
RES_DIR = os.path.join(BASE_DIR, "results")
FIG_DIR = os.path.join(BASE_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"],
    "font.size": 10,
    "axes.edgecolor": "#333333",
    "axes.linewidth": 0.9,
    "grid.color": "#e2e2e2",
    "grid.linewidth": 0.6,
})

def make_fig1():
    with open(os.path.join(RES_DIR, "ablation_redteam_and_law.json")) as f:
        ab = json.load(f)
    with open(os.path.join(RES_DIR, "full_corpus_physical_verification.json")) as f:
        fv = json.load(f)

    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.8), dpi=200)
    fig.patch.set_facecolor("#ffffff")

    # Panel A: q_0.15(a) shift across a in [2.5, 200] AU + Arrhenius ODE fit
    ax = axes[0]
    com = ab["cometary_exponential_cliff_and_arrhenius"]
    datasets = [
        ("cometary_L0_sporadics", "All cometary sporadics (N=404,880)", "#1d4ed8", "o"),
        ("cometary_L1_est_purged", "Shower-purged L1 (N=135,146)", "#047857", "s"),
        ("cometary_retrograde_L1_purged", "Pure retrograde i>90° L1 (N=64,081)", "#b91c1c", "^"),
    ]
    for key, label, color, marker in datasets:
        bins = com[key]["bins"]
        fit = com[key]["arrhenius_q015"]
        a_med = np.array(fit["a_meds_au"])
        q15 = np.array([b["q_015"] for b in bins])
        lo = q15 - np.array([b["q_015_ci95"][0] for b in bins])
        hi = np.array([b["q_015_ci95"][1] for b in bins]) - q15
        ax.errorbar(a_med, q15, yerr=[lo, hi], fmt=marker, color=color, capsize=3, lw=1.4, ms=6, label=label)
        ax.plot(a_med, fit["q_pred_arrhenius"], "--", color=color, alpha=0.75, lw=1.5)

    ax.set_xscale("log")
    ax.set_xlabel("Semi-major axis $a$ (AU)")
    ax.set_ylabel("Perihelion hardening threshold $q_{0.15}$ (AU)")
    ax.set_title("A. Orbital-Period Shift $q_{\\mathrm{crit}}(a)$ & Arrhenius Fit", fontweight="bold", pad=8)
    ax.set_ylim(0.12, 0.42)
    ax.grid(True, which="both", alpha=0.5)
    ax.legend(fontsize=8.2, frameon=True, facecolor="#fafafa", loc="lower left")
    ax.text(0.97, 0.95, "$E_a \\approx 126\\mathrm{-}134\\,\\mathrm{kJ/mol}$\n($\\Delta\\chi^2 = 235.7$, $>15\\sigma$)",
            transform=ax.transAxes, ha="right", va="top", fontsize=8.5,
            bbox=dict(boxstyle="round,pad=0.35", facecolor="#eff6ff", edgecolor="#93c5fd"))

    # Panel B: Observed vs Coupled Two-Stage Physical ODE Simulation (pure retrograde 50-65 km/s)
    ax = axes[1]
    obs_d = fv["obs_vs_coupled_simulation"]["obs_retro_50_65"]
    sim_d = fv["obs_vs_coupled_simulation"]["sim_retro_55"]
    styles = [
        ("2.5-5.0", "a = 2.5–5.0 AU (short period)", "#b91c1c", "o"),
        ("5.0-12.0", "a = 5.0–12.0 AU (intermediate)", "#d97706", "s"),
        ("12.0-40.0", "a = 12–40 AU (long period)", "#1d4ed8", "^"),
    ]
    for lbl, name, color, mk in styles:
        orows = obs_d[lbl]
        srows = sim_d[lbl]
        ax.plot([r["q_mid"] for r in orows], [r["dkb"] for r in orows], mk + "-", color=color, lw=1.6, ms=5.5, label=f"GMN {name}")
        ax.plot([r["q"] for r in srows], [r["dkb"] for r in srows], ":", color=color, lw=1.8, alpha=0.85)
    ax.axhline(0.0, color="#666666", lw=0.8, ls="--")
    ax.set_xlabel("Perihelion distance $q$ (AU)")
    ax.set_ylabel("Ablation hardening $\\Delta K_B$ (dex)")
    ax.set_title("B. Pure Retrograde ($i>90^\\circ$): Data vs Coupled ODE", fontweight="bold", pad=8)
    ax.set_xlim(0.02, 0.85)
    ax.set_ylim(-0.08, 0.95)
    ax.grid(True, alpha=0.5)
    ax.legend(fontsize=8.0, frameon=True, facecolor="#fafafa", loc="upper right")
    ax.text(0.97, 0.42, "Solid: GMN ($i>90^\\circ$, $50\\mathrm{-}65$ km/s)\nDotted: Coupled Arrhenius +\nHawkes–Jones Dustball ODE",
            transform=ax.transAxes, ha="right", va="top", fontsize=8.0,
            bbox=dict(boxstyle="round,pad=0.3", facecolor="#fefce8", edgecolor="#fde047"))

    # Panel C: High-Altitude (>115 km) Onset Perihelion Quenching (84x collapse)
    ax = axes[2]
    qbins = fv["high_altitude_quenching_55_73kms"]["bins"]
    qmids = [0.5 * (b["q_lo"] + b["q_hi"]) for b in qbins]
    frac115 = [100.0 * b["frac_gt_115"] for b in qbins]
    frac120 = [100.0 * b["frac_gt_120"] for b in qbins]
    ns = [b["n"] for b in qbins]
    # Wilson/binomial 1-sigma error bars
    err115 = [100.0 * np.sqrt(b["frac_gt_115"] * (1 - b["frac_gt_115"]) / max(b["n"], 1)) for b in qbins]
    ax.bar(qmids, frac115, width=[b["q_hi"] - b["q_lo"] - 0.012 for b in qbins], color="#2563eb", alpha=0.78, edgecolor="#1e3a8a", label="$H_b > 115$ km")
    ax.errorbar(qmids, frac115, yerr=err115, fmt="none", ecolor="#111111", capsize=2.5, lw=1.0)
    ax.plot(qmids, frac120, "o-", color="#dc2626", lw=1.8, ms=5, label="$H_b > 120$ km")
    ax.set_xlabel("Perihelion distance $q$ (AU)")
    ax.set_ylabel("High-altitude onset fraction (%)")
    ax.set_title("C. Perihelion Quenching of $H_b > 115$ km Onset", fontweight="bold", pad=8)
    ax.set_xlim(0.0, 1.02)
    ax.grid(True, axis="y", alpha=0.5)
    ax.legend(fontsize=8.5, frameon=True, facecolor="#fafafa", loc="upper left")
    ax.text(0.04, 0.72, "Fixed $v_i = 55\\mathrm{-}73$ km/s\n$q \\geq 0.80$: 9.23% (11,478/124,300)\n$q < 0.15$: 0.11% (3/2,715)\n84× collapse ($p = 7.5\\times 10^{-107}$)",
            transform=ax.transAxes, ha="left", va="top", fontsize=8.2,
            bbox=dict(boxstyle="round,pad=0.35", facecolor="#fef2f2", edgecolor="#fca5a5"))

    plt.tight_layout(w_pad=2.2)
    out = os.path.join(FIG_DIR, "perihelion_kinetic_law.png")
    plt.savefig(out, dpi=200)
    plt.close()
    print(f"Saved {out}")

def make_fig2():
    with open(os.path.join(RES_DIR, "southern_showers_nbody_audit.json")) as f:
        sh = json.load(f)

    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.6), dpi=200)
    fig.patch.set_facecolor("#ffffff")

    cands = {c["id"]: c for c in sh["candidates"]}

    # Panel A: Multi-year recurrence of A1 (Dec Centaurids) & A2 (Nov Caelids/Columbids)
    ax = axes[0]
    years = [2021, 2022, 2023, 2024, 2025, 2026]
    y1 = [cands["A1"]["year_counts"].get(str(y), 0) for y in years]
    y2 = [cands["A2"]["year_counts"].get(str(y), 0) for y in years]
    x = np.arange(len(years))
    w = 0.36
    ax.bar(x - w/2, y1, width=w, color="#1d4ed8", alpha=0.85, label="A1: Dec Centaurids ($N=84$, 20.9×)")
    ax.bar(x + w/2, y2, width=w, color="#047857", alpha=0.85, label="A2: Nov Caelids/Columbids ($N=73$, 6.6×)")
    ax.set_xticks(x)
    ax.set_xticklabels([str(y) for y in years])
    ax.set_xlabel("Observation Year (GMN Southern Network)")
    ax.set_ylabel("Core Stream Members")
    ax.set_title("A. Multi-Year Recurrence (2021–2026)", fontweight="bold", pad=8)
    ax.grid(True, axis="y", alpha=0.5)
    ax.legend(fontsize=8.2, frameon=True, facecolor="#fafafa", loc="upper left")

    # Panel B: 10-kyr 8-planet REBOUND N-body internal dispersion D_D(t)
    ax = axes[1]
    styles = [
        ("A1", "A1: Dec Centaurids (14/15 bound)", "#1d4ed8", "o-"),
        ("A2", "A2: Nov Caelids/Columbids (15/15 bound)", "#047857", "s-"),
        ("A3", "A3: Killed AAN #110 tail (8/15 bound)", "#dc2626", "^--"),
    ]
    for cid, lbl, color, fmt in styles:
        hist = cands[cid]["rebound_10kyr_history"]
        ts = [-h["t_yr"] / 1000.0 for h in hist if h["med_dd"] is not None]
        dds = [h["med_dd"] for h in hist if h["med_dd"] is not None]
        ax.plot(ts, dds, fmt, color=color, lw=1.7, ms=4.5, label=lbl)
    ax.axhline(0.20, color="#666666", lw=0.9, ls=":", label="Coherence ceiling ($D_D = 0.20$)")
    ax.set_xlabel("Backward Integration Time (kyr)")
    ax.set_ylabel("Median Internal Drummond $D_D$")
    ax.set_title("B. 10-kyr 8-Planet REBOUND N-Body Coherence", fontweight="bold", pad=8)
    ax.set_xlim(-0.3, 10.3)
    ax.set_ylim(0.0, 0.35)
    ax.grid(True, alpha=0.5)
    ax.legend(fontsize=8.0, frameon=True, facecolor="#fafafa", loc="upper left")

    # Panel C: Red-team kill of A3 (continuous bridge to AAN #110 alpha-Antliids)
    ax = axes[2]
    tr = sh["aan_110_bridge_check"]
    labels = [r["sol_range"] for r in tr]
    x = np.arange(len(labels))
    aan = [r["n_iau_aan"] for r in tr]
    una = [r["n_unassoc"] for r in tr]
    ax.bar(x, aan, color="#2563eb", alpha=0.85, label="Tagged IAU AAN #110")
    ax.bar(x, una, bottom=aan, color="#f59e0b", alpha=0.85, label="Unassociated (continuous tail)")
    ax.axvspan(5.5, 7.5, color="#fee2e2", alpha=0.5, zorder=0)
    ax.text(6.5, 75, "A3 peak\n(KILLED)", ha="center", va="bottom", fontsize=8.5, fontweight="bold", color="#991b1b")
    ax.set_ylim(0, 102)
    ax.set_xticks(x)
    ax.set_xticklabels(labels, rotation=35, ha="right", fontsize=8.2)
    ax.set_xlabel("Solar Longitude $\\lambda_\\odot$ along AAN #110 Drift Track (°)")
    ax.set_ylabel("Meteors per 5° bin")
    ax.set_title("C. Red-Team Kill: A3 is Late AAN #110 Tail", fontweight="bold", pad=8)
    ax.grid(True, axis="y", alpha=0.5)
    ax.legend(fontsize=8.0, frameon=True, facecolor="#fafafa", loc="upper center")

    plt.tight_layout(w_pad=2.2)
    out = os.path.join(FIG_DIR, "new_southern_showers_nbody.png")
    plt.savefig(out, dpi=200)
    plt.close()
    print(f"Saved {out}")

if __name__ == "__main__":
    make_fig1()
    make_fig2()
