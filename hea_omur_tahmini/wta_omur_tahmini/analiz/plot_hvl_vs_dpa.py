#!/usr/bin/env python3
"""
DPA birikimi → void swelling → yoğunluk azalması → HVL artışı
FeNiCoCrCu HEA, Ba-133 356 keV gama için.
"""
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import os

# ─── Malzeme sabitleri ───────────────────────────────────────────────────────
# Equiatomik FeNiCoCrCu, FCC a=3.59 Å
A_avg   = (55.845+58.693+58.933+51.996+63.546)/5   # g/mol
rho_0   = 8.293          # g/cm³ (FCC, a=3.59 Å)

# μ_kütle (NIST XCOM, 356 keV) — kütlesel kesit sabit kalır
mu_mass = 0.07873        # cm²/g  (ağırlıklı ortalama, equiatomik)

# Başlangıç değerleri
mu_0  = rho_0 * mu_mass  # cm⁻¹
HVL_0 = np.log(2) / mu_0  # cm

print(f"Başlangıç: ρ₀={rho_0:.3f} g/cm³  μ₀={mu_0:.4f} cm⁻¹  HVL₀={HVL_0:.4f} cm")

# ─── Void swelling modeli ────────────────────────────────────────────────────
# S(DPA) = k_s × DPA  [% hacimsel şişme]
# Kaynak: Kumar 2016, Zhang 2015, Zinkle 2012
# HEA void swelling literatür değerleri (FCC, karşılaştırmalı):
swelling_params = {
    "300 K (HEA)"    : 0.01,   # %/DPA — öz-iyileşme baskın, ihmal edilebilir
    "500 K (HEA)"    : 0.20,   # %/DPA — hafif şişme
    "700 K (HEA)"    : 0.50,   # %/DPA — belirgin şişme
    "316L Çelik (kıyaslama)": 1.00,  # %/DPA — üst sınır (literatür)
}

colors = {
    "300 K (HEA)"    : "#1f77b4",
    "500 K (HEA)"    : "#ff7f0e",
    "700 K (HEA)"    : "#d62728",
    "316L Çelik (kıyaslama)": "#7f7f7f",
}
linestyles = {
    "300 K (HEA)"    : "-",
    "500 K (HEA)"    : "-",
    "700 K (HEA)"    : "-",
    "316L Çelik (kıyaslama)": "--",
}

DPA_max = 30.0
dpa_range = np.linspace(0, DPA_max, 500)

# ─── Hesap ──────────────────────────────────────────────────────────────────
records = []
curves  = {}
for label, k_s in swelling_params.items():
    S    = k_s * dpa_range / 100.0        # fraksiyonel hacimsel şişme
    rho  = rho_0 / (1 + S)               # yoğunluk azalması
    mu   = rho * mu_mass
    HVL  = np.log(2) / mu
    dHVL = (HVL - HVL_0) / HVL_0 * 100  # % artış
    curves[label] = dict(dpa=dpa_range, rho=rho, mu=mu, HVL=HVL, dHVL=dHVL)
    for d, r, m, h, dh in zip(dpa_range, rho, mu, HVL, dHVL):
        records.append(dict(label=label, dpa=d, rho=r, mu=m, HVL=HVL_0,
                            HVL_dpa=h, dHVL_pct=dh))

# ─── LAMMPS noktaları ────────────────────────────────────────────────────────
csv_path = "cascade_data_T/dpa_temperature_comparison.csv"
df_lmp = pd.read_csv(csv_path)
lmp_points = {}
for t, label in [(300,"300 K (HEA)"), (500,"500 K (HEA)"), (700,"700 K (HEA)")]:
    sub = df_lmp[df_lmp["temp"]==t]
    if sub.empty: continue
    k_s = swelling_params[label]
    cdpa = sub["cum_dpa"].values
    S    = k_s * cdpa / 100.0
    rho  = rho_0 / (1 + S)
    HVL  = np.log(2) / (rho * mu_mass)
    dHVL = (HVL - HVL_0) / HVL_0 * 100
    lmp_points[label] = dict(dpa=cdpa, dHVL=dHVL)

# ─── Grafik 1: HVL değişimi (%) vs DPA ─────────────────────────────────────
fig, axes = plt.subplots(1, 2, figsize=(13, 5))

ax = axes[0]
for label, c in curves.items():
    ax.plot(c["dpa"], c["dHVL"],
            color=colors[label], ls=linestyles[label],
            lw=2, label=label)
for label, p in lmp_points.items():
    ax.scatter(p["dpa"], p["dHVL"],
               color=colors[label], s=25, zorder=5, alpha=0.7)

ax.axvline(0.28, color="green", ls=":", lw=1.5, alpha=0.7, label="LWR 60 yıl")
ax.axvline(DPA_max, color="red", ls="--", lw=1.5, alpha=0.7, label="DPA$_{max}$=30")
ax.set_xlabel("Birikimli DPA", fontsize=12)
ax.set_ylabel("ΔHVL / HVL₀  (%)", fontsize=12)
ax.set_title("HVL Değişimi vs Birikimli Hasar", fontsize=13)
ax.legend(fontsize=9)
ax.grid(True, alpha=0.3)
ax.set_xlim(0, DPA_max)

# ─── Grafik 2: Yakın plan — pratik aralık (0–1 DPA) ─────────────────────────
ax2 = axes[1]
mask = dpa_range <= 1.0
for label, c in curves.items():
    ax2.plot(c["dpa"][mask], c["dHVL"][mask],
             color=colors[label], ls=linestyles[label],
             lw=2, label=label)
for label, p in lmp_points.items():
    pmask = p["dpa"] <= 1.0
    ax2.scatter(p["dpa"][pmask], p["dHVL"][pmask],
                color=colors[label], s=40, zorder=5, alpha=0.9,
                label=f"LAMMPS {label.split()[0]}")

ax2.axvline(0.28, color="green", ls=":", lw=1.5, alpha=0.7, label="LWR 60 yıl")
ax2.set_xlabel("Birikimli DPA", fontsize=12)
ax2.set_ylabel("ΔHVL / HVL₀  (%)", fontsize=12)
ax2.set_title("Yakın Plan: Pratik DPA Aralığı (0–1 DPA)", fontsize=13)
ax2.legend(fontsize=8)
ax2.grid(True, alpha=0.3)
ax2.set_xlim(0, 1.0)

plt.tight_layout()
out_fig = "cascade_data_T/hvl_vs_dpa.png"
plt.savefig(out_fig, dpi=150, bbox_inches="tight")
plt.close()
print(f"Grafik kaydedildi: {out_fig}")

# ─── Özet tablo ─────────────────────────────────────────────────────────────
print(f"\nHVL₀ (hasarsız) = {HVL_0:.4f} cm")
print(f"\n{'Durum':<30} {'DPA':>6}  {'ΔHVL (%)':>10}  {'HVL (cm)':>10}")
print("-"*60)
checkpoints = [0.28, 1.0, 5.0, 10.0, 30.0]
for label, k_s in swelling_params.items():
    for dpa in checkpoints:
        S    = k_s * dpa / 100.0
        rho  = rho_0 / (1 + S)
        HVL  = np.log(2) / (rho * mu_mass)
        dHVL = (HVL - HVL_0) / HVL_0 * 100
        print(f"  {label:<28} {dpa:>6.2f}  {dHVL:>+10.3f}%  {HVL:>10.4f} cm")
    print()

# ─── CSV kaydet ─────────────────────────────────────────────────────────────
df_out = pd.DataFrame(records)
csv_out = "cascade_data_T/hvl_vs_dpa.csv"
df_out.to_csv(csv_out, index=False)
print(f"CSV kaydedildi: {csv_out}")
