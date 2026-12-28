#!/usr/bin/env python3
"""
PKA atom seçici: LAMMPS data dosyasından kutu içinde belirli bölgede
bir atom seçer ve 1 keV kaskad için hız bileşenlerini hesaplar.

Kullanım:
  python3 find_pka.py <data_file> <bölge_indeksi 0-9> [enerji_eV=1000]

Çıktı (run_sequential.sh tarafından eval edilir):
  PKA_ID=<id> VX=<vx> VY=<vy> VZ=<vz>
"""

import sys
import numpy as np
import math
import re

# 10 farklı koşum için 10 farklı PKA yönü (kanallanmayı önlemek için)
# [1 1 0] ve [1 0 0] gibi tam simetrik yönlerden kaçınılır
DIRECTIONS = [
    ( 1.0,  1.0,  0.5),
    (-1.0,  1.0,  0.5),
    ( 1.0, -1.0,  0.5),
    (-1.0, -1.0,  0.5),
    ( 1.0,  0.5,  1.0),
    (-1.0,  0.5,  1.0),
    ( 1.0,  0.5, -1.0),
    (-1.0,  0.5, -1.0),
    ( 0.5,  1.0,  1.0),
    ( 0.5, -1.0,  1.0),
]

# Element kütleleri (amu): tip 1=Fe,2=Ni,3=Co,4=Cr,5=Cu
MASSES = {1: 55.845, 2: 58.693, 3: 58.933, 4: 51.996, 5: 63.546}

# LAMMPS metal birim dönüşümü: E(eV) = 0.5 * m(amu) * v²(Å/ps) * mvv2e
MVV2E = 1.03643e-4  # amu*(Å/ps)² → eV


def read_data(filename):
    """LAMMPS data dosyasını oku, (ids, types, positions, box) döndür."""
    ids, types, positions = [], [], []
    box = {}

    with open(filename) as f:
        lines = f.readlines()

    n_atoms = None
    atoms_start = None
    for i, line in enumerate(lines):
        if re.match(r'^\s*\d+\s+atoms\s*$', line.strip()):
            n_atoms = int(line.split()[0])
        m = re.match(r'\s*([-\d.eE+]+)\s+([-\d.eE+]+)\s+xlo\s+xhi', line)
        if m:
            box['xlo'], box['xhi'] = float(m.group(1)), float(m.group(2))
        m = re.match(r'\s*([-\d.eE+]+)\s+([-\d.eE+]+)\s+ylo\s+yhi', line)
        if m:
            box['ylo'], box['yhi'] = float(m.group(1)), float(m.group(2))
        m = re.match(r'\s*([-\d.eE+]+)\s+([-\d.eE+]+)\s+zlo\s+zhi', line)
        if m:
            box['zlo'], box['zhi'] = float(m.group(1)), float(m.group(2))
        if re.match(r'^\s*Atoms', line):
            atoms_start = i + 2
            break

    for line in lines[atoms_start: atoms_start + n_atoms]:
        parts = line.split()
        if len(parts) >= 5:
            ids.append(int(parts[0]))
            types.append(int(parts[1]))
            positions.append([float(parts[2]), float(parts[3]), float(parts[4])])

    return (np.array(ids), np.array(types),
            np.array(positions), box)


def find_atom_in_region(ids, types, positions, box, region_idx):
    """
    Kutuyu 2×5 bölgeye böler (x boyunca 2, yz boyunca 5 ızgara).
    region_idx 0-9 arasında değişir.
    Her bölgeden merkeze en yakın atom seçilir.
    """
    Lx = box['xhi'] - box['xlo']
    Ly = box['yhi'] - box['ylo']
    Lz = box['zhi'] - box['zlo']

    # 2×5 bölge merkezi hesaplama
    xi = region_idx % 2        # 0 veya 1
    yi = (region_idx // 2) % 5  # 0-4

    cx = box['xlo'] + (xi + 0.5) * Lx / 2.0
    cy = box['ylo'] + (yi + 0.5) * Ly / 5.0
    cz = box['zlo'] + Lz / 2.0  # z boyunca orta

    # Bu bölgenin içindeki atomlar
    mask_x = (positions[:, 0] > box['xlo'] + xi * Lx / 2.0) & \
             (positions[:, 0] < box['xlo'] + (xi + 1) * Lx / 2.0)
    mask_y = (positions[:, 1] > box['ylo'] + yi * Ly / 5.0) & \
             (positions[:, 1] < box['ylo'] + (yi + 1) * Ly / 5.0)
    mask = mask_x & mask_y

    if not np.any(mask):
        # Yedek: tüm kutudaki en merkeze yakın atom
        mask = np.ones(len(ids), dtype=bool)

    sub_pos = positions[mask]
    sub_ids = ids[mask]
    sub_types = types[mask]

    # Bölge merkezine en yakın atom
    dists = np.linalg.norm(sub_pos - np.array([cx, cy, cz]), axis=1)
    best = np.argmin(dists)
    return int(sub_ids[best]), int(sub_types[best])


def pka_velocity(mass_amu, energy_eV, direction):
    """
    Verilen kütle, enerji ve yön için hız bileşenlerini (Å/ps) hesaplar.
    E(eV) = 0.5 * m(amu) * v²(Å/ps) * MVV2E
    """
    dx, dy, dz = direction
    norm = math.sqrt(dx**2 + dy**2 + dz**2)
    dx, dy, dz = dx/norm, dy/norm, dz/norm

    v_sq = 2.0 * energy_eV / (mass_amu * MVV2E)
    v = math.sqrt(v_sq)
    return v * dx, v * dy, v * dz


def main():
    if len(sys.argv) < 3:
        print("Kullanim: python3 find_pka.py <data_file> <region_idx 0-9> [E_eV=1000]",
              file=sys.stderr)
        sys.exit(1)

    datafile   = sys.argv[1]
    region_idx = int(sys.argv[2]) % 10
    energy_eV  = float(sys.argv[3]) if len(sys.argv) >= 4 else 1000.0

    ids, types, positions, box = read_data(datafile)
    pka_id, pka_type = find_atom_in_region(ids, types, positions, box, region_idx)

    mass  = MASSES.get(pka_type, 55.845)
    direc = DIRECTIONS[region_idx]
    vx, vy, vz = pka_velocity(mass, energy_eV, direc)

    # Çıktı: bash eval için
    print(f"PKA_ID={pka_id} VX={vx:.4f} VY={vy:.4f} VZ={vz:.4f}")


if __name__ == "__main__":
    main()
