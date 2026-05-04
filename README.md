# ☀️ Solar Irradiance & Semiconductor Spectral Response Analyser
### AM1.5G Spectrum Analysis & EQE-Based Jsc Calculation in Python

[![Python](https://img.shields.io/badge/Python-3.8%2B-blue?logo=python)](https://www.python.org/)
[![NumPy](https://img.shields.io/badge/NumPy-1.23%2B-orange)](https://numpy.org/)
[![SciPy](https://img.shields.io/badge/SciPy-1.9%2B-lightblue)](https://scipy.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-green)](LICENSE)

> A Python tool that analyses how different semiconductor materials respond to the standard AM1.5G solar spectrum — calculating theoretical short-circuit current density (Jsc) and visualising photon harvesting efficiency.

---

## 📌 What This Project Does

Every solar cell researcher asks this question early on:
> *"How much of the available sunlight can this material actually use?"*

This depends on the material's **External Quantum Efficiency (EQE)** — how many photons it converts into electron-hole pairs at each wavelength.

This project:
1. Simulates the **AM1.5G standard solar spectrum** (the benchmark for all photovoltaic testing)
2. Models **EQE curves** for four real thin-film semiconductors
3. Calculates **theoretical Jsc** for each material
4. Shows how much of the solar spectrum each material can harvest

---

## 🧪 Physics Background

### AM1.5G Spectrum
The standard solar test spectrum at Earth's surface — total irradiance ≈ 1000 W/m². Includes atmospheric absorption dips from water vapour (940, 1140, 1380 nm) and O₂ (762 nm).

### External Quantum Efficiency (EQE)
```
EQE(λ) = fraction of photons at wavelength λ converted to electrons
```
- EQE = 0 for photons below bandgap (not enough energy to excite electrons)
- EQE rises sharply at the bandgap wavelength
- Drops slightly in UV due to surface recombination

### Short-Circuit Current Density
```
Jsc = q ∫ EQE(λ) × Φ(λ) dλ

Where:
  q    = electron charge (1.602 × 10⁻¹⁹ C)
  Φ(λ) = photon flux (photons/m²/s/nm)
  EQE  = external quantum efficiency
```

---

## 🗂️ Project Structure

```
solar-spectral-analyser/
│
├── solar_spectral_analyser.py   # Main script
├── requirements.txt             # Dependencies
├── README.md                    # This file
├── LICENSE
│
└── output_plots/
    ├── fig_spectrum_eqe.png     # AM1.5G + EQE curves
    ├── fig_jsc_comparison.png   # Jsc and usable spectrum bars
    ├── fig_harvesting.png       # Photon harvesting per material
    └── material_results.csv     # Summary table
```

---

## ⚙️ Installation

```bash
git clone https://github.com/WishhArt/solar-spectral-analyser.git
cd solar-spectral-analyser
pip install -r requirements.txt
```

---

## 🚀 How to Run

```bash
python solar_spectral_analyser.py
```

**Expected output:**
```
  Solar Irradiance & Spectral Response Analyser v1.0.0
  Author: Patel Vishwa Rohitkumar

[1/5] Generating AM1.5G solar spectrum...
[2/5] Computing EQE and Jsc for all materials...
[3/5] Generating EQE + spectrum plot...
[4/5] Generating Jsc comparison plot...
[5/5] Saving results CSV...

======================================================================
  SOLAR SPECTRAL RESPONSE ANALYSIS REPORT
======================================================================
  Material               Eg (eV)  λ_bg (nm)  Jsc (mA/cm²)  Usable %
----------------------------------------------------------------------
  Silicon                  1.12    1107.9         30.74       62.9%
  Perovskite MAPbI3        1.55     800.5         15.26       37.2%
  CdTe                     1.45     855.7         16.94       44.0%
  GaAs                     1.42     873.8         20.68       45.8%

  Highest Jsc  : Silicon — 30.74 mA/cm²
======================================================================
```

---

## 📊 Output Figures

### Figure 1 — AM1.5G Spectrum + EQE Curves
Top panel: Solar irradiance spectrum with atmospheric absorption features.
Bottom panel: EQE curves for all 4 materials with bandgap wavelength markers and Jsc labels.

### Figure 2 — Performance Metrics
- Left: Short-circuit current density (Jsc) per material
- Right: Fraction of solar spectrum usable by each material

### Figure 3 — Photon Harvesting Maps
For each material — shaded area shows how much of the solar spectrum is actually harvested vs wasted.

---

## 💬 Interview / Viva Q&A

**Q: What is AM1.5G?**
A: Air Mass 1.5 Global — the standard solar spectrum for PV testing. "Air mass 1.5" means sunlight travels through 1.5 times the atmosphere's thickness (at ~48° from vertical). Total irradiance = 1000 W/m². All solar cell efficiency numbers are measured under this standard.

**Q: Why does Silicon have the highest Jsc here?**
A: Silicon has a low bandgap (1.12 eV), so its absorption edge is at 1108 nm — it can absorb about 63% of the solar spectrum by power. Higher bandgap materials like perovskite (1.55 eV) only use ~37% of the spectrum, but their absorbed photons carry more energy per photon, which is why the tradeoff matters.

**Q: What is EQE and how is it different from PCE?**
A: EQE measures how efficiently individual photons are converted to electrons at each wavelength. PCE (Power Conversion Efficiency) is the overall ratio of electrical output to total light input — it integrates the effect of Jsc, Voc, and Fill Factor. EQE is a wavelength-resolved measurement; PCE is a single summary number.

**Q: What is the Shockley-Queisser limit?**
A: The theoretical maximum efficiency for a single-junction solar cell under AM1.5G illumination — about 33% for an optimal bandgap of ~1.34 eV. This project shows why: a material needs low enough bandgap to absorb enough photons (high Jsc), but high enough to maintain high Voc.

**Q: How would you validate this with real experimental data?**
A: Replace the simulated EQE with measured EQE data from a spectrometer (quantum efficiency measurement system), and use the actual AM1.5G data from NREL's reference spectrum CSV. The integration formula remains identical — only the input data changes.

**Q: Why does EQE drop at short wavelengths (UV)?**
A: UV photons are absorbed very near the surface of the semiconductor. If the surface has high defect density, electron-hole pairs generated there recombine before they can be collected — this is called surface recombination. Passivation layers reduce this effect.

---

## 🛠️ Tech Stack

| Library | Purpose |
|---------|---------|
| NumPy | Array operations, physics calculations |
| Pandas | Structured results, CSV output |
| Matplotlib | All visualisation |
| SciPy (trapezoid) | Numerical integration for Jsc |
| SciPy (interp1d) | Spectral interpolation |

---

## 👤 Author

**Patel Vishwa Rohitkumar**
GitHub: [github.com/WishhArt](https://github.com/WishhArt)
Email: vishvapatel035@gmail.com

---

## 📄 License
MIT License — see [LICENSE](LICENSE)
