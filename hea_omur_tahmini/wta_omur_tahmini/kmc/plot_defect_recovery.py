#!/usr/bin/env python3
"""
FeNiCoCrCu HEA — kMC Defekt Azalış Grafiği
============================================
kMC animasyon XYZ dosyalarından N_vac(t) + N_int(t) okur,
üç sıcaklık için azalış eğrisini çizer.
"""

import numpy as np
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import re

KMC_DIR = "kmc_results"
TEMPS   = [300, 600, 900]
COLORS  = ["#2196F3", "#FF9800", "#F44336"]  # mavi, turuncu, kırmızı
OUT     = "kmc_results/defect_recovery.png"


def parse_xyz_frames(filepath):
    """XYZ multi-frame dosyasından (time, n_vac, n_int) listesi döner.
    Species V = vacancy, I = interstitial; zaman başlık satırında time=... formatında."""
    times, n_vac, n_int = [], [], []
    with open(filepath) as f:
        lines = f.readlines()
    i = 0
    while i < len(lines):
        line = lines[i].strip()
        if not line.isdigit():
            i += 1
            continue
        n_atoms = int(line)
        if i + 1 >= len(lines):
            break
        comment = lines[i + 1].strip()

        t_match = re.search(r"time\s*=\s*([\deE+.\-]+)", comment, re.IGNORECASE)
        if not t_match:
            i += n_atoms + 2
            continue
        t = float(t_match.group(1))

        # Atom satırlarını say
        nv = ni = 0
        for j in range(i + 2, min(i + 2 + n_atoms, len(lines))):
            sp = lines[j].split()
            if not sp:
                continue
            if sp[0] == "V":
                nv += 1
            elif sp[0] == "I":
                ni += 1

        times.append(t)
        n_vac.append(nv)
        n_int.append(ni)
        i += n_atoms + 2

    return np.array(times), np.array(n_vac), np.array(n_int)


def time_label(t_s):
    """Saniyeyi okunabilir etikete çevirir."""
    if t_s < 1e-9:
        return f"{t_s*1e12:.0f} ps"
    elif t_s < 1e-6:
        return f"{t_s*1e9:.0f} ns"
    elif t_s < 1e-3:
        return f"{t_s*1e6:.0f} μs"
    elif t_s < 1:
        return f"{t_s*1e3:.0f} ms"
    else:
        return f"{t_s:.1f} s"


fig, axes = plt.subplots(1, 2, figsize=(14, 5.5))
fig.suptitle("FeNiCoCrCu HEA — kMC Defekt İyileşme Kinetiği  (50 keV PKA, N₀=354)",
             fontsize=13, fontweight="bold")

ax_abs, ax_rel = axes

all_data = {}
half_times = {}

for temp, color in zip(TEMPS, COLORS):
    fn = f"{KMC_DIR}/kmc_animation_T{temp}K.xyz"
    try:
        times, nv, ni = parse_xyz_frames(fn)
    except FileNotFoundError:
        print(f"  {fn} bulunamadı, atlanıyor.")
        continue

    n_total = nv + ni
    if len(n_total) == 0:
        continue

    # Sadece ilgi çekici bölge: 1e-13 s → 1e-7 s (100 ns)
    mask = times <= 2e-7
    t_plot  = times[mask]
    n_plot  = n_total[mask]

    all_data[temp] = (times, n_total)

    # t₅₀ bul
    half = n_total[0] / 2
    idx50 = np.searchsorted(-n_total, -half)
    t50 = times[min(idx50, len(times)-1)]
    half_times[temp] = t50

    # Sol grafik: mutlak
    ax_abs.semilogx(t_plot, n_plot, color=color, linewidth=2.2,
                    label=f"{temp} K  (t₅₀={t50*1e12:.0f} ps)")
    ax_abs.scatter([t_plot[0]], [n_plot[0]], color=color, s=60, zorder=5)
    # t₅₀ işareti
    ax_abs.axvline(t50, color=color, linestyle="--", alpha=0.5, linewidth=1)

    # Sağ grafik: göreceli
    if n_total[0] > 0:
        ax_rel.semilogx(t_plot, n_plot / n_total[0] * 100, color=color,
                        linewidth=2.2, label=f"{temp} K")

# ── Sol grafik ────────────────────────────────────────────────────────────
ax_abs.set_xlabel("Zaman (s)", fontsize=11)
ax_abs.set_ylabel("Toplam Defekt Sayısı  (N_vac + N_int)", fontsize=11)
ax_abs.set_title("Mutlak Defekt Azalışı", fontsize=12)
ax_abs.legend(fontsize=10, loc="upper right")
ax_abs.grid(True, which="both", alpha=0.25)
ax_abs.set_xlim(1e-13, 2e-7)
ax_abs.set_ylim(bottom=0)

for lbl, t in [("1 ps", 1e-12), ("10 ps", 1e-11), ("1 ns", 1e-9), ("10 ns", 1e-8), ("100 ns", 1e-7)]:
    ax_abs.axvline(t, color="gray", linestyle=":", alpha=0.4, linewidth=0.7)

# ── Sağ grafik ────────────────────────────────────────────────────────────
ax_rel.set_xlabel("Zaman (s)", fontsize=11)
ax_rel.set_ylabel("Kalan Defekt Oranı  N(t) / N₀  (%)", fontsize=11)
ax_rel.set_title("Göreceli Defekt Azalışı", fontsize=12)
ax_rel.set_ylim(0, 105)
ax_rel.set_xlim(1e-13, 2e-7)
ax_rel.axhline(50, color="black", linestyle="--", alpha=0.35, linewidth=1)
ax_rel.text(1.2e-13, 52, "%50 iyileşme eşiği", fontsize=8, color="black", alpha=0.55)
ax_rel.legend(fontsize=10, loc="upper right")
ax_rel.grid(True, which="both", alpha=0.25)

for lbl, t in [("1 ps", 1e-12), ("10 ps", 1e-11), ("1 ns", 1e-9), ("10 ns", 1e-8), ("100 ns", 1e-7)]:
    ax_rel.axvline(t, color="gray", linestyle=":", alpha=0.4, linewidth=0.7)
    ax_rel.text(t, 97, lbl, ha="center", fontsize=7, color="gray")

# ── Özet tablo (konsol) ───────────────────────────────────────────────────
print("\n══ kMC Defekt Azalış Özeti ══")
print(f"{'Sıcaklık':>10} {'N₀':>6} {'1 ps':>8} {'10 ps':>8} {'100 ps':>9} {'1 ns':>8} {'10 ns':>9} {'100 ns':>9}")
print("─" * 72)
for temp in TEMPS:
    if temp not in all_data:
        continue
    times, n_total = all_data[temp]
    n0 = n_total[0]
    row = [f"{temp:>8} K", f"{n0:>6}"]
    for t_ref in [1e-12, 1e-11, 1e-10, 1e-9, 1e-8, 1e-7]:
        idx = min(np.searchsorted(times, t_ref), len(n_total)-1)
        pct = n_total[idx] / n0 * 100 if n0 > 0 else 0
        row.append(f"  {pct:5.1f}%")
    print("".join(row))
print()
for temp in TEMPS:
    if temp in half_times:
        print(f"  {temp} K — %50 iyileşme süresi: {half_times[temp]*1e12:.1f} ps")

plt.tight_layout()
plt.savefig(OUT, dpi=150, bbox_inches="tight")
print(f"\nGrafik kaydedildi: {OUT}")
