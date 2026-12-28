#!/usr/bin/env python3
"""
FeNiCoCrCu HEA — Birikimli DPA Azalış Grafiği
Am/Be 1 Ci kaynağı için 1 hafta / 1 ay / 6 ay / 1 yıl milestones
MD/NRT=0.152 (gerçek hasar), NRT brüt hasar karşılaştırmalı
"""
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker

# ── Parametreler (simülasyondan) ───────────────────────────────────────────
SEC_PER_YEAR  = 3.15576e7
FRENKEL_PKA   = 121.3
PKA_PER_N     = 0.399
SOURCE_AMBE   = 2.2e7          # 1 Ci Am/Be [n/s]
N_ATOMS       = 3.54e25
MD_NRT        = 0.152
DPA_MAX       = 30.0

dpa_rate_md  = SOURCE_AMBE * PKA_PER_N * FRENKEL_PKA / N_ATOMS  # gerçek
dpa_rate_nrt = dpa_rate_md / MD_NRT                               # brüt

# ── Zaman ekseni: 1 saat → 2 yıl ──────────────────────────────────────────
t_s = np.logspace(np.log10(3600), np.log10(2 * SEC_PER_YEAR), 1000)
t_d = t_s / 86400          # gün
t_y = t_s / SEC_PER_YEAR   # yıl

dpa_md  = dpa_rate_md  * t_s
dpa_nrt = dpa_rate_nrt * t_s

# ── Milestone noktaları ────────────────────────────────────────────────────
milestones = {
    "1 hafta":  7     * 86400,
    "1 ay":     30    * 86400,
    "6 ay":     182.5 * 86400,
    "1 yıl":    365   * 86400,
}

fig, ax = plt.subplots(figsize=(10, 5.5))

ax.loglog(t_d, dpa_md,  color="#1565C0", lw=2.2, label=f"Gerçek hasar (MD/NRT={MD_NRT})")
ax.loglog(t_d, dpa_nrt, color="#B71C1C", lw=2.2, ls="--", label="Brüt hasar (NRT modeli)")

# Milestone dikey çizgiler + DPA etiketleri
colors_ms = ["#2E7D32", "#F57F17", "#6A1B9A", "#0277BD"]
for (lbl, t_sec), col in zip(milestones.items(), colors_ms):
    t_day = t_sec / 86400
    dpa_v = dpa_rate_md * t_sec
    dpa_n = dpa_rate_nrt * t_sec
    ax.axvline(t_day, color=col, ls=":", lw=1.3, alpha=0.7)
    ax.scatter([t_day], [dpa_v], color=col, s=70, zorder=6)
    ax.scatter([t_day], [dpa_n], color=col, s=70, zorder=6, marker="^")
    ax.text(t_day * 1.07, dpa_v * 1.8,
            f"{lbl}\n{dpa_v:.2e} dpa\n(MD)",
            fontsize=7.5, color=col, va="bottom")

# DPA_max çizgisi
ax.axhline(DPA_MAX, color="red", ls="--", lw=1.4, alpha=0.7)
ax.text(t_d[-1]*0.5, DPA_MAX*2, f"DPA$_{{\\rm max}}$={DPA_MAX:.0f} dpa",
        fontsize=9, color="darkred", ha="right")

ax.set_xlabel("Zaman (gün)", fontsize=12)
ax.set_ylabel("Birikimli DPA / atom", fontsize=12)
ax.set_title("FeNiCoCrCu HEA — Am/Be (1 Ci) Ortamında Birikimli Radyasyon Hasarı\n"
             "GEANT4 + LAMMPS (MD/NRT=0.152), Önemli Zaman Dilimleri İşaretli",
             fontsize=11, fontweight="bold")
ax.legend(fontsize=10, loc="upper left")
ax.grid(True, which="both", alpha=0.25)
ax.set_xlim(t_d[0], t_d[-1])

# X ekseni gün etiketleri
ax.xaxis.set_major_formatter(ticker.FuncFormatter(
    lambda x, _: f"{x:.0f}" if x >= 1 else f"{x:.1f}"))

# Tablo (konsol)
print("══ Am/Be 1 Ci — Birikimli DPA Tablosu ══")
print(f"{'Zaman':>10} {'Gerçek DPA (MD)':>18} {'Brüt DPA (NRT)':>16}")
print("─"*48)
for lbl, t_sec in milestones.items():
    print(f"{lbl:>10} {dpa_rate_md*t_sec:>18.3e} {dpa_rate_nrt*t_sec:>16.3e}")

plt.tight_layout()
OUT = "kmc_results/azalis_grafik.png"
plt.savefig(OUT, dpi=150, bbox_inches="tight")
print(f"\nKaydedildi: {OUT}")
