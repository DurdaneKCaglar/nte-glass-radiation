#!/usr/bin/env python3
"""
Frenkel çifti pozisyonlarını LAMMPS kaskad verilerinden çıkarır.
Wigner-Seitz analizi: vacancy ve interstitial konumlarını CSV'ye yazar.
kMC girdi dosyası olarak kullanılır.
"""

import numpy as np
from scipy.spatial import KDTree
import os, re, csv

REFERENCE   = "equilibrated/hea_300K.data"
CASCADE_DIR = "cascade_data"
N_CELLS     = 25
OUTPUT      = "kmc_results/defects_run10.csv"


def read_lammps_data(filename):
    positions, types, atom_ids = [], [], []
    box = {}
    with open(filename) as f:
        lines = f.readlines()
    n_atoms, atoms_start = None, None
    for i, line in enumerate(lines):
        if re.match(r"^\s*\d+\s+atoms\s*$", line.strip()):
            n_atoms = int(line.split()[0])
        m = re.match(r"\s*([-\d.eE+]+)\s+([-\d.eE+]+)\s+xlo\s+xhi", line)
        if m:
            box["xlo"], box["xhi"] = float(m.group(1)), float(m.group(2))
        m = re.match(r"\s*([-\d.eE+]+)\s+([-\d.eE+]+)\s+ylo\s+yhi", line)
        if m:
            box["ylo"], box["yhi"] = float(m.group(1)), float(m.group(2))
        m = re.match(r"\s*([-\d.eE+]+)\s+([-\d.eE+]+)\s+zlo\s+zhi", line)
        if m:
            box["zlo"], box["zhi"] = float(m.group(1)), float(m.group(2))
        if re.match(r"^\s*Atoms", line):
            atoms_start = i + 2
            break
    for line in lines[atoms_start : atoms_start + n_atoms]:
        p = line.split()
        if len(p) >= 5:
            atom_ids.append(int(p[0]))
            types.append(int(p[1]))
            positions.append([float(p[2]), float(p[3]), float(p[4])])
    return np.array(atom_ids), np.array(types), np.array(positions), box


def generate_fcc_reference(box, n_cells):
    Lx = box["xhi"] - box["xlo"]
    Ly = box["yhi"] - box["ylo"]
    Lz = box["zhi"] - box["zlo"]
    ax, ay, az = Lx/n_cells, Ly/n_cells, Lz/n_cells
    basis = np.array([[0,0,0],[0.5,0.5,0],[0.5,0,0.5],[0,0.5,0.5]])
    pos = []
    for ix in range(n_cells):
        for iy in range(n_cells):
            for iz in range(n_cells):
                for b in basis:
                    pos.append([
                        box["xlo"] + (ix+b[0])*ax,
                        box["ylo"] + (iy+b[1])*ay,
                        box["zlo"] + (iz+b[2])*az,
                    ])
    return np.array(pos)


def wrap(pos, box):
    Lx = box["xhi"] - box["xlo"]
    Ly = box["yhi"] - box["ylo"]
    Lz = box["zhi"] - box["zlo"]
    w = pos.copy()
    w[:,0] = (w[:,0] - box["xlo"]) % Lx + box["xlo"]
    w[:,1] = (w[:,1] - box["ylo"]) % Ly + box["ylo"]
    w[:,2] = (w[:,2] - box["zlo"]) % Lz + box["zlo"]
    return w


def extract_defects(ref_pos, ref_box, equil_ids, equil_pos, cas_ids, cas_pos, cas_box):
    Lx = ref_box["xhi"] - ref_box["xlo"]
    Ly = ref_box["yhi"] - ref_box["ylo"]
    Lz = ref_box["zhi"] - ref_box["zlo"]
    boxsize = np.array([Lx, Ly, Lz])

    # CM kayması düzeltme
    ref_dict = {aid: pos for aid, pos in zip(equil_ids, equil_pos)}
    cas_dict = {aid: pos for aid, pos in zip(cas_ids, cas_pos)}
    disps = []
    for aid in ref_dict:
        if aid in cas_dict:
            d = cas_dict[aid] - ref_dict[aid]
            d -= boxsize * np.round(d / boxsize)
            disps.append(d)
    drift = np.median(disps, axis=0)

    cas_corrected = cas_pos - drift
    ref_shifted = wrap(ref_pos, ref_box) - np.array([ref_box["xlo"], ref_box["ylo"], ref_box["zlo"]])
    cas_shifted = (wrap(cas_corrected, cas_box) - np.array([cas_box["xlo"], cas_box["ylo"], cas_box["zlo"]])) % boxsize

    tree = KDTree(ref_shifted, boxsize=boxsize)
    _, assigned_site = tree.query(cas_shifted, k=1, workers=-1)

    # Her referans siteye kaç atom düştü?
    counts = np.bincount(assigned_site, minlength=len(ref_pos))

    # Vacancy: atom atanmamış siteler
    vac_indices = np.where(counts == 0)[0]
    vac_pos = ref_shifted[vac_indices]

    # Interstitial: 2+ atom atanan sitelerdeki "fazla" atomlar
    # Basit yaklaşım: fazla atom sayısı kadar interstitial, konumu kaskad yapısından
    int_positions = []
    for site_idx in np.where(counts > 1)[0]:
        atom_indices = np.where(assigned_site == site_idx)[0]
        # Site konumundan en uzak atom → interstitial
        site_pos = ref_shifted[site_idx]
        for ai in atom_indices[1:]:  # ilki normal, gerisindekiler interstitial
            int_positions.append(cas_shifted[ai])

    int_pos = np.array(int_positions) if int_positions else np.empty((0, 3))

    return vac_pos, int_pos


def main():
    run_file = os.path.join(CASCADE_DIR, "run10_final.data")
    if not os.path.exists(run_file):
        # Son mevcut koşumu bul
        for i in range(10, 0, -1):
            f = os.path.join(CASCADE_DIR, f"run{i}_final.data")
            if os.path.exists(f):
                run_file = f
                print(f"run10 yok, {f} kullanılıyor.")
                break

    print(f"Referans yükleniyor: {REFERENCE}")
    equil_ids, _, equil_pos, ref_box = read_lammps_data(REFERENCE)
    ref_pos = generate_fcc_reference(ref_box, N_CELLS)

    print(f"Kaskad yapısı yükleniyor: {run_file}")
    cas_ids, cas_types, cas_pos, cas_box = read_lammps_data(run_file)

    print("Wigner-Seitz analizi yapılıyor...")
    vac_pos, int_pos = extract_defects(ref_pos, ref_box, equil_ids, equil_pos,
                                       cas_ids, cas_pos, cas_box)

    print(f"  Vacancy    : {len(vac_pos)}")
    print(f"  Interstitial: {len(int_pos)}")

    # CSV'ye yaz
    os.makedirs("kmc_results", exist_ok=True)
    with open(OUTPUT, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["type", "x", "y", "z"])
        for p in vac_pos:
            w.writerow(["V", p[0], p[1], p[2]])
        for p in int_pos:
            w.writerow(["I", p[0], p[1], p[2]])

    print(f"Defektler kaydedildi: {OUTPUT}")
    print(f"Kutu boyutu: {ref_box['xhi']-ref_box['xlo']:.2f} Å")


if __name__ == "__main__":
    main()
