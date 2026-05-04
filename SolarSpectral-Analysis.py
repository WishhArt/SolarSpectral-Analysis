"""
  Solar Irradiance & Semiconductor Spectral Response Analyser
"""

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.integrate import trapezoid
from scipy.interpolate import interp1d
import os, warnings
warnings.filterwarnings('ignore')

plt.rcParams.update({
    "figure.facecolor":"#0d1117","axes.facecolor":"#161b22",
    "axes.edgecolor":"#30363d","axes.labelcolor":"#c9d1d9",
    "xtick.color":"#8b949e","ytick.color":"#8b949e",
    "text.color":"#c9d1d9","grid.color":"#21262d",
    "grid.linestyle":"--","grid.alpha":0.5,
    "lines.linewidth":1.8,"font.family":"monospace"
})
C = {"solar":"#f0883e","si":"#58a6ff","perov":"#3fb950",
     "cdte":"#d2a8ff","gaas":"#ff7b72","fill":"#21262d"}
os.makedirs("output_plots", exist_ok=True)

# Physical constants
H   = 6.626e-34    # J·s
C_M = 3e8          # m/s
Q   = 1.602e-19    # C (electron charge)
NM_TO_M = 1e-9

# =============================================================================
#  SECTION 1 — AM1.5G SOLAR SPECTRUM
# =============================================================================

def generate_am15g_spectrum(wl_range=(300, 2000), n_points=500):
    """
    Generate a synthetic AM1.5G solar irradiance spectrum.

    AM1.5G (Air Mass 1.5 Global) is the standard test spectrum for
    photovoltaic devices, representing sunlight at Earth's surface
    at 48.2° from vertical — total power = 1000 W/m²

    Parameters
    ----------
    wl_range : wavelength range (nm)
    n_points : spectral resolution

    Returns
    -------
    DataFrame: wavelength_nm, irradiance_Wm2nm
    """
    wl = np.linspace(wl_range[0], wl_range[1], n_points)

    # Approximate AM1.5G using a modified Planck distribution
    # with atmospheric absorption dips
    T_sun = 5778   # K, effective solar temperature
    k_B   = 8.617e-5  # eV/K

    # Planck function (simplified, scaled to AM1.5G total ~1000 W/m²)
    hv_ev = (4.136e-15 * 3e17) / wl   # photon energy in eV
    planck = (hv_ev**3) / (np.exp(hv_ev / (k_B * T_sun)) - 1)
    planck = planck / planck.max()

    # Atmospheric absorption windows (O2, H2O, CO2)
    atm = np.ones_like(wl)
    # Water vapour bands
    for center, width, depth in [(940,40,0.6),(1140,60,0.7),(1380,80,0.85),(1870,120,0.9)]:
        atm *= (1 - depth * np.exp(-((wl - center)**2) / (2 * width**2)))
    # O2 band at 760 nm
    atm *= (1 - 0.3 * np.exp(-((wl - 762)**2) / (2 * 8**2)))

    irradiance = planck * atm
    # Scale to ~1000 W/m² total
    total = trapezoid(irradiance, wl)
    irradiance = irradiance * (1000 / total)   # Scale so integral = 1000 W/m²

    return pd.DataFrame({
        "wavelength_nm":       np.round(wl, 2),
        "irradiance_Wm2nm":    np.round(irradiance, 4),
        "photon_energy_eV":    np.round(hv_ev, 5)
    })


# =============================================================================
#  SECTION 2 — MATERIAL PROPERTIES & EQE
# =============================================================================

MATERIALS = {
    "Silicon":          {"bandgap_eV": 1.12, "color": C["si"],    "peak_eqe": 0.85},
    "Perovskite MAPbI3":{"bandgap_eV": 1.55, "color": C["perov"], "peak_eqe": 0.90},
    "CdTe":             {"bandgap_eV": 1.45, "color": C["cdte"],  "peak_eqe": 0.80},
    "GaAs":             {"bandgap_eV": 1.42, "color": C["gaas"],  "peak_eqe": 0.92},
}


def compute_eqe(wl, bandgap_eV, peak_eqe=0.85):
    """
    Simulate External Quantum Efficiency (EQE) curve for a semiconductor.

    EQE(λ) = fraction of incident photons converted to electron-hole pairs.
    - Zero for photons below bandgap energy (not absorbed)
    - Rises sharply at the bandgap wavelength
    - Peaks and then drops at very short wavelengths (surface recombination)

    Parameters
    ----------
    wl          : wavelength array (nm)
    bandgap_eV  : material bandgap energy (eV)
    peak_eqe    : maximum EQE (0 to 1)

    Returns
    -------
    eqe array (same shape as wl)
    """
    # Bandgap wavelength: λ = hc/Eg
    hc_nm_eV = 4.136e-15 * 3e17   # eV·nm
    lambda_bg = hc_nm_eV / bandgap_eV

    eqe = np.zeros_like(wl, dtype=float)
    mask = wl <= lambda_bg

    # Sigmoid rise at bandgap edge
    sharpness = 0.02
    eqe[mask] = peak_eqe * (1 / (1 + np.exp((wl[mask] - lambda_bg) / (sharpness * lambda_bg))))

    # Gaussian drop-off at short wavelengths (UV surface recombination)
    uv_cutoff = 380
    uv_drop   = np.exp(-((wl - uv_cutoff)**2) / (2 * 60**2))
    eqe      *= (1 - 0.4 * uv_drop)
    eqe       = np.clip(eqe, 0, peak_eqe)

    return eqe


def compute_jsc(wl, irradiance, eqe):
    """
    Compute short-circuit current density Jsc from EQE and solar spectrum.

    Jsc = q ∫ EQE(λ) * Φ(λ) dλ

    Where Φ(λ) = photon flux = irradiance(λ) * λ / (hc) [photons/m²/s/nm]

    Parameters
    ----------
    wl          : wavelength array (nm)
    irradiance  : irradiance array (W/m²/nm)
    eqe         : EQE array

    Returns
    -------
    Jsc in mA/cm²
    """
    # Photon flux: number of photons per m² per s per nm
    photon_flux = (irradiance * wl * NM_TO_M) / (H * C_M)

    # Current density integrand
    integrand = Q * eqe * photon_flux

    # Integrate over wavelength
    jsc_Am2    = trapezoid(integrand, wl)          # A/m²
    # 1 A/m² = 0.1 mA/cm²
    jsc_mAcm2  = jsc_Am2 * 0.1

    return round(jsc_mAcm2, 3)


# =============================================================================
#  SECTION 3 — ANALYSIS PIPELINE
# =============================================================================

def run_material_analysis(spectrum_df):
    """
    Run full spectral response analysis for all materials.

    Returns list of result dicts.
    """
    wl         = spectrum_df["wavelength_nm"].values
    irradiance = spectrum_df["irradiance_Wm2nm"].values
    results    = []

    for name, props in MATERIALS.items():
        eqe = compute_eqe(wl, props["bandgap_eV"], props["peak_eqe"])
        jsc = compute_jsc(wl, irradiance, eqe)

        # Usable fraction of solar spectrum (above bandgap)
        hc_nm_eV  = 4.136e-15 * 3e17
        lambda_bg = hc_nm_eV / props["bandgap_eV"]
        mask_usable = wl <= lambda_bg
        usable_power = trapezoid(irradiance[mask_usable], wl[mask_usable])
        total_power  = trapezoid(irradiance, wl)
        usable_frac  = usable_power / total_power * 100

        results.append({
            "name":         name,
            "bandgap_eV":   props["bandgap_eV"],
            "lambda_bg_nm": round(hc_nm_eV / props["bandgap_eV"], 1),
            "peak_eqe":     props["peak_eqe"],
            "Jsc_mAcm2":    jsc,
            "usable_pct":   round(usable_frac, 2),
            "eqe":          eqe,
            "color":        props["color"]
        })

    return results


# =============================================================================
#  SECTION 4 — VISUALISATION
# =============================================================================

def plot_spectrum_with_eqe(spectrum_df, results):
    """Figure 1: Solar spectrum with EQE overlaid for all materials."""
    wl  = spectrum_df["wavelength_nm"].values
    irr = spectrum_df["irradiance_Wm2nm"].values

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(13, 8), sharex=True)
    fig.suptitle("Solar Spectrum & Material EQE Response", color="#c9d1d9", fontsize=12)

    # AM1.5G spectrum
    ax1.fill_between(wl, irr, alpha=0.3, color=C["solar"])
    ax1.plot(wl, irr, color=C["solar"], lw=1.2, label="AM1.5G Irradiance")
    ax1.set_ylabel("Irradiance (W/m²/nm)")
    ax1.set_title("AM1.5G Solar Irradiance Spectrum (~1000 W/m² total)",
                  color=C["solar"], fontsize=9, loc="left")
    ax1.legend(fontsize=8); ax1.grid(True)

    # EQE curves
    for r in results:
        ax2.plot(wl, r["eqe"] * 100, color=r["color"], lw=1.2,
                 label=f"{r['name']}  (Eg={r['bandgap_eV']} eV, Jsc={r['Jsc_mAcm2']:.1f} mA/cm²)")
        ax2.axvline(r["lambda_bg_nm"], color=r["color"], lw=0.7, ls=":", alpha=0.6)

    ax2.set_xlabel("Wavelength (nm)"); ax2.set_ylabel("EQE (%)")
    ax2.set_title("External Quantum Efficiency Curves", color="#c9d1d9",
                  fontsize=9, loc="left")
    ax2.legend(fontsize=7, loc="upper right"); ax2.grid(True)
    ax2.set_xlim(wl.min(), wl.max()); ax2.set_ylim(-2, 105)

    plt.tight_layout()
    plt.savefig("output_plots/fig_spectrum_eqe.png", dpi=150, bbox_inches="tight")
    plt.close(); print("  [saved] output_plots/fig_spectrum_eqe.png")


def plot_jsc_comparison(results):
    """Figure 2: Jsc and usable spectrum fraction bar charts."""
    names   = [r["name"] for r in results]
    jsc     = [r["Jsc_mAcm2"] for r in results]
    usable  = [r["usable_pct"] for r in results]
    colors  = [r["color"] for r in results]
    x       = np.arange(len(names)); w = 0.35

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 5))
    fig.suptitle("Device Performance Metrics Comparison", color="#c9d1d9", fontsize=12)

    bars1 = ax1.bar(x, jsc, color=colors, alpha=0.85, edgecolor="#30363d")
    ax1.set_ylabel("Jsc (mA/cm²)"); ax1.set_title("Short-Circuit Current Density",
                   color="#c9d1d9", fontsize=10)
    ax1.set_xticks(x); ax1.set_xticklabels(names, rotation=25, ha="right", fontsize=8)
    ax1.grid(True, axis="y")
    for bar, v in zip(bars1, jsc):
        ax1.text(bar.get_x()+bar.get_width()/2, bar.get_height()+0.2,
                 f"{v:.1f}", ha="center", fontsize=8, color="#c9d1d9")

    bars2 = ax2.bar(x, usable, color=colors, alpha=0.85, edgecolor="#30363d")
    ax2.set_ylabel("Usable Spectrum (%)"); ax2.set_title("Fraction of Solar Spectrum Above Bandgap",
                   color="#c9d1d9", fontsize=10)
    ax2.set_xticks(x); ax2.set_xticklabels(names, rotation=25, ha="right", fontsize=8)
    ax2.grid(True, axis="y"); ax2.set_ylim(0, 110)
    for bar, v in zip(bars2, usable):
        ax2.text(bar.get_x()+bar.get_width()/2, bar.get_height()+0.5,
                 f"{v:.1f}%", ha="center", fontsize=8, color="#c9d1d9")

    plt.tight_layout()
    plt.savefig("output_plots/fig_jsc_comparison.png", dpi=150, bbox_inches="tight")
    plt.close(); print("  [saved] output_plots/fig_jsc_comparison.png")


def plot_eqe_fill(spectrum_df, results):
    """Figure 3: Useful photon harvesting area for each material."""
    wl  = spectrum_df["wavelength_nm"].values
    irr = spectrum_df["irradiance_Wm2nm"].values

    fig, axes = plt.subplots(2, 2, figsize=(13, 9))
    axes = axes.flatten()
    fig.suptitle("Photon Harvesting — EQE × Solar Spectrum per Material",
                 color="#c9d1d9", fontsize=12)

    for ax, r in zip(axes, results):
        weighted = r["eqe"] * irr / irr.max()
        ax.fill_between(wl, irr/irr.max(), alpha=0.15, color=C["solar"], label="Solar spectrum")
        ax.fill_between(wl, weighted, alpha=0.5, color=r["color"],
                        label=f"Harvested (Jsc={r['Jsc_mAcm2']:.1f} mA/cm²)")
        ax.plot(wl, irr/irr.max(), color=C["solar"], lw=0.8, alpha=0.6)
        ax.plot(wl, weighted, color=r["color"], lw=1.2)
        ax.axvline(r["lambda_bg_nm"], color=r["color"], lw=1.0, ls="--", alpha=0.7,
                   label=f"λ_bg = {r['lambda_bg_nm']:.0f} nm")
        ax.set_title(f"{r['name']}  (Eg={r['bandgap_eV']} eV)",
                     color=r["color"], fontsize=9)
        ax.set_xlabel("Wavelength (nm)"); ax.set_ylabel("Norm. Intensity")
        ax.legend(fontsize=7); ax.grid(True); ax.set_xlim(wl.min(), wl.max())

    plt.tight_layout()
    plt.savefig("output_plots/fig_harvesting.png", dpi=150, bbox_inches="tight")
    plt.close(); print("  [saved] output_plots/fig_harvesting.png")


# =============================================================================
#  SECTION 5 — SAVE & REPORT
# =============================================================================

def save_csv(results):
    rows = [{"Material": r["name"], "Bandgap_eV": r["bandgap_eV"],
             "Lambda_bg_nm": r["lambda_bg_nm"], "Peak_EQE": r["peak_eqe"],
             "Jsc_mAcm2": r["Jsc_mAcm2"], "Usable_Spectrum_pct": r["usable_pct"]}
            for r in results]
    df = pd.DataFrame(rows)
    df.to_csv("output_plots/material_results.csv", index=False)
    print("  [saved] output_plots/material_results.csv")
    return df


def print_report(results):
    print("\n" + "="*70)
    print("  SOLAR SPECTRAL RESPONSE ANALYSIS REPORT")
    print("="*70)
    print(f"  {'Material':<22}{'Eg (eV)':>9}{'λ_bg (nm)':>11}{'Jsc (mA/cm²)':>14}{'Usable %':>10}")
    print("-"*70)
    for r in results:
        print(f"  {r['name']:<22}{r['bandgap_eV']:>9.2f}{r['lambda_bg_nm']:>11.1f}"
              f"{r['Jsc_mAcm2']:>14.2f}{r['usable_pct']:>10.1f}%")
    best_jsc = max(results, key=lambda x: x["Jsc_mAcm2"])
    print(f"\n  Highest Jsc  : {best_jsc['name']} — {best_jsc['Jsc_mAcm2']:.2f} mA/cm²")
    print("="*70 + "\n")


# =============================================================================
#  MAIN
# =============================================================================

def run():
    print("\n  Solar Irradiance & Spectral Response Analyser v1.0.0")
    print("  Author: Patel Vishwa Rohitkumar\n")

    print("[1/5] Generating AM1.5G solar spectrum...")
    spectrum = generate_am15g_spectrum()

    print("[2/5] Computing EQE and Jsc for all materials...")
    results = run_material_analysis(spectrum)

    print("[3/5] Generating EQE + spectrum plot...")
    plot_spectrum_with_eqe(spectrum, results)

    print("[4/5] Generating Jsc comparison plot...")
    plot_jsc_comparison(results)
    plot_eqe_fill(spectrum, results)

    print("[5/5] Saving results CSV...")
    save_csv(results)

    print_report(results)
    print("  All done! Open 'output_plots/' to view figures.\n")


if __name__ == "__main__":
    run()
