#!/usr/bin/env python3
"""
FeNiCoCrCu HEA — Birikimli DPA ve Malzeme Ömrü Grafiği
========================================================
GEANT4 + LAMMPS sonuçlarından türetilen DPA hızı ile
farklı radyasyon ortamları için ömür tahmini yapar.

Parametreler (doğrudan simülasyondan):
  Am/Be: GEANT4 (100k event) → 0.399 PKA/nötron, 1 Ci = 2.2e7 n/s
  Frenkel/PKA: LAMMPS Wigner-Seitz ortalaması = 121.3 (10 koşum)
  N_atoms (sample): 3337.63 g / 56.7 g/mol × 6.022e23 = 3.54e25
  DPA_hizi_AmBe = 2.2e7 × 0.399 × 121.3 / 3.54e25 ≈ 3.0e-17 dpa/s
"""

import numpy as np
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
from matplotlib.patches import FancyArrowPatch

# ── Fiziksel sabitler ──────────────────────────────────────────────────────
SEC_PER_YEAR = 3.15576e7
DPA_MAX      = 30.0        # HEA kritik eşiği (Zhao 2017)
N_ATOMS_SIM  = 3.54e25     # GEANT4 geometrisi
PKA_PER_N    = 0.399       # GEANT4: 39914 PKA / 100000 event
FRENKEL_PKA  = 121.3       # LAMMPS ortalama (10 koşum)
SOURCE_AMBE  = 2.2e7       # 1 Ci Am/Be [n/s]

# ── DPA hızları (dpa/s) ───────────────────────────────────────────────────
# Am/Be (bu proje): GEANT4 geometrisi, 1 Ci kaynak
dpa_rate_ambe = SOURCE_AMBE * PKA_PER_N * FRENKEL_PKA / N_ATOMS_SIM

# Diğer ortamlar: σ_d × ϕ, MD/NRT düzeltmeli (σ_d=1000 barn, MD/NRT=0.152)
# LWR (PWR soğutucu yapı): ϕ ≈ 1e12 n/cm²/s
dpa_rate_lwr  = 1e12 * 1000e-24 * 0.152
# Hızlı reaktör (SFR): ϕ ≈ 5e13 n/cm²/s
dpa_rate_sfr  = 5e13 * 1000e-24 * 0.152
# Füzyon blanket (DEMO): ϕ ≈ 1e14 n/cm²/s
dpa_rate_demo = 1e14 * 1000e-24 * 0.152

scenarios = [
    ("Am/Be Lab (1 Ci)\n[Bu proje]",  dpa_rate_ambe,  "#1565C0", "solid",    "●"),
    ("LWR (PWR)",                       dpa_rate_lwr,   "#2E7D32", "dashed",   "▲"),
    ("Hızlı Reaktör (SFR)",             dpa_rate_sfr,   "#E65100", "dashdot",  "■"),
    ("Füzyon Reaktörü (DEMO)",          dpa_rate_demo,  "#6A1B9A", "dotted",   "◆"),
]

# ── Zaman ekseni: 1 gün → 50 yıl ─────────────────────────────────────────
t_s = np.logspace(np.log10(86400), np.log10(50 * SEC_PER_YEAR), 1000)

fig, axes = plt.subplots(1, 2, figsize=(15, 5.5))
fig.suptitle(
    "FeNiCoCrCu HEA — Birikimli Radyasyon Hasarı ve Malzeme Ömrü\n"
    "GEANT4 (Am/Be nötron, 1 Ci) + LAMMPS (50 keV PKA, Wigner-Seitz)",
    fontsize=12, fontweight="bold"
)

ax_dpa, ax_life = axes

# ── Sol: Birikimli DPA vs zaman ───────────────────────────────────────────
for label, rate, color, ls, marker in scenarios:
    dpa = rate * t_s
    ax_dpa.loglog(t_s / SEC_PER_YEAR, dpa, color=color, linestyle=ls,
                  linewidth=2.0, label=label)
    # Kritik eşiği geçiş zamanı
    t_crit = DPA_MAX / rate / SEC_PER_YEAR
    if 1/365 < t_crit < 100:
        ax_dpa.scatter([t_crit], [DPA_MAX], color=color, s=80, zorder=6, marker="x", linewidths=2.5)

ax_dpa.axhline(DPA_MAX, color="red", linestyle="--", linewidth=1.5, alpha=0.8)
ax_dpa.text(1.2e-2, DPA_MAX * 1.6, f"DPA$_{{\\rm max}}$ = {DPA_MAX:.0f}\n(HEA kritik eşiği)",
            fontsize=9, color="darkred")

# Zaman milestones
for lbl, t_yr in [("1 ay", 1/12), ("6 ay", 0.5), ("1 yıl", 1), ("5 yıl", 5), ("10 yıl", 10)]:
    ax_dpa.axvline(t_yr, color="gray", linestyle=":", alpha=0.4, linewidth=0.8)
    ax_dpa.text(t_yr, ax_dpa.get_ylim()[0] if ax_dpa.get_ylim()[0] > 0 else 1e-30,
                lbl, ha="center", va="bottom", fontsize=7, color="gray", rotation=90)

ax_dpa.set_xlabel("Zaman (yıl)", fontsize=11)
ax_dpa.set_ylabel("Birikimli DPA / atom", fontsize=11)
ax_dpa.set_title("Birikimli Radyasyon Hasarı", fontsize=12)
ax_dpa.legend(fontsize=8.5, loc="upper left")
ax_dpa.grid(True, which="both", alpha=0.25)
ax_dpa.set_xlim(1/365, 50)

# ── Sağ: Malzeme ömrü çubuk grafiği ──────────────────────────────────────
labels_bar  = ["Am/Be Lab\n(1 Ci)", "LWR\n(PWR)", "Hızlı\nReaktör\n(SFR)", "Füzyon\n(DEMO)"]
rates       = [dpa_rate_ambe, dpa_rate_lwr, dpa_rate_sfr, dpa_rate_demo]
colors_bar  = ["#1565C0", "#2E7D32", "#E65100", "#6A1B9A"]

lifetimes_yr = [DPA_MAX / r / SEC_PER_YEAR for r in rates]

# Normalize gösterim: Am/Be çok büyük olduğundan log scale + iki panel
bar_x = np.arange(len(labels_bar))
bars = ax_life.bar(bar_x, lifetimes_yr, color=colors_bar, alpha=0.85, edgecolor="white", linewidth=1.2)

ax_life.set_yscale("log")
ax_life.set_xticks(bar_x)
ax_life.set_xticklabels(labels_bar, fontsize=9.5)
ax_life.set_ylabel("Tahminî Malzeme Ömrü (yıl)", fontsize=11)
ax_life.set_title(f"Kritik DPA Eşiğine ({DPA_MAX} dpa) Ulaşma Süresi", fontsize=11)
ax_life.grid(True, axis="y", which="both", alpha=0.25)

# Değer etiketleri
for bar, lt_yr in zip(bars, lifetimes_yr):
    if lt_yr >= 1e9:
        lbl = f"{lt_yr:.1e} yıl"
    elif lt_yr >= 1e6:
        lbl = f"{lt_yr/1e6:.1f}M yıl"
    elif lt_yr >= 1000:
        lbl = f"{lt_yr/1000:.1f}k yıl"
    elif lt_yr >= 1:
        lbl = f"{lt_yr:.1f} yıl"
    else:
        lbl = f"{lt_yr*365:.0f} gün"
    ax_life.text(bar.get_x() + bar.get_width()/2, bar.get_height() * 1.5,
                 lbl, ha="center", va="bottom", fontsize=9, fontweight="bold")

# Referans yıl çizgileri
for y_ref, lbl in [(1, "1 yıl"), (10, "10 yıl"), (40, "40 yıl"), (1000, "1000 yıl")]:
    ax_life.axhline(y_ref, color="gray", linestyle=":", alpha=0.35, linewidth=0.8)

plt.tight_layout()
OUT = "kmc_results/cumulative_dpa_lifetime.png"
plt.savefig(OUT, dpi=150, bbox_inches="tight")
print(f"Grafik kaydedildi: {OUT}")

# ── Tablo (konsol) ────────────────────────────────────────────────────────
print("\n══ Malzeme Ömrü Tahminleri ══")
print(f"{'Ortam':>22} {'DPA hızı (dpa/s)':>18} {'DPA/yıl':>12} {'Ömür':>18}")
print("─" * 76)
for (lbl, rate, *_), lt in zip(scenarios, lifetimes_yr):
    rate_yr = rate * SEC_PER_YEAR
    if lt >= 1e9:  omur = f"{lt:.2e} yıl"
    elif lt >= 1e6: omur = f"{lt/1e6:.1f}M yıl"
    elif lt >= 1000: omur = f"{lt/1000:.1f}k yıl"
    elif lt >= 1: omur = f"{lt:.1f} yıl"
    else: omur = f"{lt*365:.0f} gün"
    print(f"{lbl.split(chr(10))[0]:>22} {rate:>18.3e} {rate_yr:>12.4e} {omur:>18}")

print(f"\nParametreler (simülasyondan):")
print(f"  Frenkel çifti/kaskad : {FRENKEL_PKA:.1f}  (LAMMPS, 10 koşum ortalaması)")
print(f"  PKA/nötron           : {PKA_PER_N:.3f}  (GEANT4, 100k event)")
print(f"  MD/NRT oranı         : 0.152")
print(f"  DPA_max (HEA)        : {DPA_MAX:.0f} dpa  (Zhao 2017)")
