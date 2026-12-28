#!/usr/bin/env python3
"""
FeNiCoCrCu HEA — Kinetic Monte Carlo (Gillespie)
=================================================
Kaskad sonrası Frenkel çiftlerinin uzun-dönem evrimi.

Fizik:
  - Vacancy göçü    : E_m = 0.55 eV  (literatür: Bonny et al. 2020)
  - Interstitial göçü: E_m = 0.08 eV  (crowdion modu, çok mobil)
  - Yok olma        : V-I mesafesi < r_ann = 1.1 × a_nn
  - Kümelenme        : V-V veya I-I komşuluğu → küme sayısı takip edilir
  - Deneme frekansı  : nu0 = 6e12 Hz

Çalışma: 300 K, 600 K, 900 K — karşılaştırma grafiği çıkar
"""

import numpy as np
import csv, os, time
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ─── Parametreler ─────────────────────────────────────────────────────────────
DEFECT_FILE = "kmc_results/defects_run10.csv"
OUTPUT_DIR  = "kmc_results"
TEMPERATURES = [300, 600, 900]   # K

NU0        = 6e12      # Deneme frekansı (Hz)
E_VAC      = 0.55      # Vacancy göç enerjisi (eV)
E_INT      = 0.08      # Interstitial göç enerjisi (eV)
KB         = 8.617e-5  # Boltzmann sabiti (eV/K)

A_NN       = 2.52      # En yakın komşu mesafesi (Å) — FeNiCoCrCu a=3.57Å, FCC a_nn=a/√2
R_ANN      = 1.1 * A_NN   # Yok olma yarıçapı (Å)
R_NEIGHBOR = 1.2 * A_NN   # Komşu hop mesafesi (Å)

MAX_TIME   = 1.0       # Simülasyon süresi (s)
MAX_STEPS  = 2_000_000 # Maksimum adım sayısı


def load_defects(filename):
    vacancies, interstitials = [], []
    with open(filename) as f:
        reader = csv.DictReader(f)
        for row in reader:
            pos = np.array([float(row["x"]), float(row["y"]), float(row["z"])])
            if row["type"] == "V":
                vacancies.append(pos)
            else:
                interstitials.append(pos)
    return np.array(vacancies) if vacancies else np.empty((0,3)), \
           np.array(interstitials) if interstitials else np.empty((0,3))


def distance_pbc(a, b, L):
    d = a - b
    d -= L * np.round(d / L)
    return np.linalg.norm(d)


def run_kmc(vac0, int0, T, L, seed=42):
    rng = np.random.default_rng(seed)
    vac = vac0.copy().tolist()
    ints = int0.copy().tolist()

    kT    = KB * T
    r_vac = NU0 * np.exp(-E_VAC / kT)   # s⁻¹ per hop
    r_int = NU0 * np.exp(-E_INT / kT)   # s⁻¹ per hop

    t = 0.0
    step = 0
    # 12 FCC nearest-neighbor yönleri (normalized)
    fcc_dirs = np.array([
        [1,1,0],[1,-1,0],[-1,1,0],[-1,-1,0],
        [1,0,1],[1,0,-1],[-1,0,1],[-1,0,-1],
        [0,1,1],[0,1,-1],[0,-1,1],[0,-1,-1],
    ], dtype=float) * A_NN / np.sqrt(2)

    history = [(t, len(vac), len(ints))]

    while t < MAX_TIME and step < MAX_STEPS and (len(vac) + len(ints)) > 0:
        n_v = len(vac)
        n_i = len(ints)

        # Toplam oran: her V 12 hop, her I 12 hop
        total_rate = (n_v * 12 * r_vac) + (n_i * 12 * r_int)
        if total_rate == 0:
            break

        # Zaman adımı
        dt = -np.log(rng.random()) / total_rate
        t += dt

        # Hangi olay?
        r = rng.random() * total_rate
        cum = n_v * 12 * r_vac
        if r < cum:
            # Vacancy hop
            vi = int(r / (12 * r_vac))
            di = int((r - vi * 12 * r_vac) / r_vac) % 12
            vi = min(vi, n_v - 1)
            old_pos = np.array(vac[vi])
            new_pos = old_pos + fcc_dirs[di]
            # Periyodik sınır
            new_pos = new_pos % L
            vac[vi] = new_pos.tolist()
        else:
            # Interstitial hop
            ri = r - cum
            ii = int(ri / (12 * r_int))
            di = int((ri - ii * 12 * r_int) / r_int) % 12
            ii = min(ii, n_i - 1)
            old_pos = np.array(ints[ii])
            new_pos = old_pos + fcc_dirs[di]
            new_pos = new_pos % L
            ints[ii] = new_pos.tolist()

        # V-I yok olma kontrolü
        if len(vac) > 0 and len(ints) > 0:
            vac_arr = np.array(vac)
            int_arr = np.array(ints)
            to_del_v, to_del_i = set(), set()
            for vi_idx, vp in enumerate(vac_arr):
                for ii_idx, ip in enumerate(int_arr):
                    if ii_idx in to_del_i:
                        continue
                    d = vp - ip
                    d -= L * np.round(d / L)
                    if np.linalg.norm(d) < R_ANN:
                        to_del_v.add(vi_idx)
                        to_del_i.add(ii_idx)
                        break
            vac = [v for i, v in enumerate(vac) if i not in to_del_v]
            ints = [v for i, v in enumerate(ints) if i not in to_del_i]

        step += 1
        if step % 10000 == 0:
            history.append((t, len(vac), len(ints)))

    history.append((t, len(vac), len(ints)))
    return np.array(history)


def main():
    if not os.path.exists(DEFECT_FILE):
        print(f"HATA: {DEFECT_FILE} bulunamadı.")
        print("Önce extract_defects_kmc.py çalıştırın.")
        return

    print(f"Defektler yükleniyor: {DEFECT_FILE}")
    vac0, int0 = load_defects(DEFECT_FILE)
    n_vac0 = len(vac0)
    n_int0 = len(int0)
    print(f"  Başlangıç: {n_vac0} vacancy + {n_int0} interstitial")

    if n_vac0 == 0 and n_int0 == 0:
        print("Defekt yok — kMC gerekmiyor.")
        return

    # Kutu boyutunu defekt pozisyonlarından tahmin et
    all_pos = np.vstack([vac0, int0]) if len(int0) > 0 else vac0
    L_est = np.max(all_pos) * 1.05
    L = np.array([L_est, L_est, L_est])
    print(f"  Kutu boyutu (tahmin): {L[0]:.1f} Å")

    os.makedirs(OUTPUT_DIR, exist_ok=True)
    fig, axes = plt.subplots(1, 2, figsize=(14, 5))

    colors = {300: "#1f77b4", 600: "#ff7f0e", 900: "#d62728"}
    all_results = {}

    for T in TEMPERATURES:
        print(f"\n── T = {T} K kMC başlıyor ──")
        t0 = time.time()
        hist = run_kmc(vac0, int0, T, L, seed=T)
        elapsed = time.time() - t0

        times = hist[:, 0]
        total_def = hist[:, 1] + hist[:, 2]
        survival = total_def / (n_vac0 + n_int0) * 100

        # CSV
        csv_path = os.path.join(OUTPUT_DIR, f"kmc_T{T}K.csv")
        np.savetxt(csv_path,
                   np.column_stack([times, hist[:,1], hist[:,2], total_def, survival]),
                   delimiter=",",
                   header="time_s,n_vacancy,n_interstitial,n_total,survival_pct",
                   comments="")

        all_results[T] = (times, survival, hist[-1,1], hist[-1,2])

        final_total = int(hist[-1, 1] + hist[-1, 2])
        final_pct   = final_total / (n_vac0 + n_int0) * 100
        print(f"  Süre: {elapsed:.1f} s  |  Son durum: {final_total} defekt kaldı "
              f"({final_pct:.1f}%)  |  Sim. zamanı: {hist[-1,0]:.3e} s")

        # Sol grafik: mutlak defekt sayısı
        axes[0].semilogx(np.maximum(times, 1e-20), total_def,
                         color=colors[T], linewidth=2, label=f"{T} K")
        # Sağ grafik: hayatta kalma yüzdesi
        axes[1].semilogx(np.maximum(times, 1e-20), survival,
                         color=colors[T], linewidth=2, label=f"{T} K")

    # Grafik düzenleme
    axes[0].set_xlabel("Zaman (s)", fontsize=11)
    axes[0].set_ylabel("Toplam defekt sayısı", fontsize=11)
    axes[0].set_title("FeNiCoCrCu HEA — kMC Defekt Evrimi", fontsize=11)
    axes[0].legend()
    axes[0].grid(True, linestyle="--", alpha=0.4)
    axes[0].set_xlim(left=1e-15)

    axes[1].set_xlabel("Zaman (s)", fontsize=11)
    axes[1].set_ylabel("Hayatta kalan defekt (%)", fontsize=11)
    axes[1].set_title("Defekt Hayatta Kalma Oranı", fontsize=11)
    axes[1].legend()
    axes[1].grid(True, linestyle="--", alpha=0.4)
    axes[1].set_xlim(left=1e-15)
    axes[1].set_ylim(0, 105)

    fig.tight_layout()
    png_path = os.path.join(OUTPUT_DIR, "kmc_defect_evolution.png")
    fig.savefig(png_path, dpi=150)
    print(f"\nGrafik kaydedildi: {png_path}")

    # Özet
    print("\n══════════════════════════════════════════════")
    print(f"{'Sıcaklık':>10} {'Vac kaldı':>10} {'Int kaldı':>10} {'Toplam %':>10}")
    print("──────────────────────────────────────────────")
    for T in TEMPERATURES:
        _, _, vf, if_ = all_results[T]
        tot = int(vf + if_)
        pct = tot / (n_vac0 + n_int0) * 100
        print(f"{T:>8} K {int(vf):>10} {int(if_):>10} {pct:>9.1f}%")
    print("══════════════════════════════════════════════")
    print(f"\nBaşlangıç: {n_vac0} vac + {n_int0} int = {n_vac0+n_int0} toplam")
    print(f"Sonuçlar: {OUTPUT_DIR}/")


if __name__ == "__main__":
    main()
