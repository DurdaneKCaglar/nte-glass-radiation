#!/usr/bin/env python3
"""
FeNiCoCrCu HEA — Element Bazında DPA Analizi
==============================================
Wigner-Seitz yöntemiyle her element için vacancy/interstitial sayar.
Tip eşlemesi: 1=Fe, 2=Ni, 3=Co, 4=Cr, 5=Cu
"""

import numpy as np
from scipy.spatial import KDTree
import os, re, csv

TYPE_MAP  = {1:"Fe", 2:"Ni", 3:"Co", 4:"Cr", 5:"Cu"}
REFERENCE = "equilibrated/hea_300K.data"
CASCADE_DIR = "cascade_data"
N_CELLS   = 25
OUTPUT    = "cascade_data/element_dpa_results.csv"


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
        if m: box["xlo"], box["xhi"] = float(m.group(1)), float(m.group(2))
        m = re.match(r"\s*([-\d.eE+]+)\s+([-\d.eE+]+)\s+ylo\s+yhi", line)
        if m: box["ylo"], box["yhi"] = float(m.group(1)), float(m.group(2))
        m = re.match(r"\s*([-\d.eE+]+)\s+([-\d.eE+]+)\s+zlo\s+zhi", line)
        if m: box["zlo"], box["zhi"] = float(m.group(1)), float(m.group(2))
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
                    pos.append([(ix+b[0])*ax, (iy+b[1])*ay, (iz+b[2])*az])
    return np.array(pos)


def analyze_run(equil_ids, equil_types, equil_pos, ref_pos, ref_box,
                cas_ids, cas_types, cas_pos, cas_box):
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

    # Her equilibrated atomun tipi
    equil_type_dict = {aid: t for aid, t in zip(equil_ids, equil_types)}

    cas_corrected = cas_pos - drift
    ref_shifted = equil_pos - np.array([ref_box["xlo"], ref_box["ylo"], ref_box["zlo"]])
    cas_shifted = ((cas_corrected - np.array([cas_box["xlo"], cas_box["ylo"], cas_box["zlo"]]))
                   % boxsize)

    tree = KDTree(ref_shifted, boxsize=boxsize)
    _, assigned_site = tree.query(cas_shifted, k=1, workers=-1)

    counts = np.bincount(assigned_site, minlength=len(ref_pos))

    # Vacancy: atom atanmamış siteler
    # Bu sitenin orijinal atom tipini equil veriden al
    vac_indices = np.where(counts == 0)[0]

    # Equil atomu referans siteye ata (ID ile)
    equil_ref_shift = ref_shifted  # Referans = equil kafes noktaları
    tree_eq = KDTree(equil_ref_shift, boxsize=boxsize)
    _, equil_at_site = tree_eq.query(ref_pos, k=1, workers=-1)

    vac_types = []
    for vi in vac_indices:
        eq_idx = equil_at_site[vi]
        if eq_idx < len(equil_ids):
            aid = equil_ids[eq_idx]
            vac_types.append(equil_type_dict.get(aid, 0))
        else:
            vac_types.append(0)

    # Interstitial: 2+ atom atanan sitelerdeki fazla atomlar
    int_types = []
    for site_idx in np.where(counts > 1)[0]:
        atom_indices = np.where(assigned_site == site_idx)[0]
        for ai in atom_indices[1:]:
            int_types.append(cas_types[ai])

    return np.array(vac_types), np.array(int_types)


def main():
    n_atoms_total = 62500

    print("Equilibrated yapı yükleniyor...")
    equil_ids, equil_types, equil_pos, ref_box = read_lammps_data(REFERENCE)
    ref_pos = generate_fcc_reference(ref_box, N_CELLS)
    print(f"  {len(equil_ids)} atom, referans: {len(ref_pos)} site")

    elements = list(TYPE_MAP.values())
    all_results = []

    with open(OUTPUT, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["run"] + [f"vac_{e}" for e in elements] +
                                  [f"int_{e}" for e in elements] +
                                  [f"dpa_{e}" for e in elements] +
                                  ["vac_total","int_total","dpa_total"])

        for run_id in range(1, 11):
            fn = os.path.join(CASCADE_DIR, f"run{run_id}_final.data")
            if not os.path.exists(fn):
                continue
            print(f"  Run {run_id}...", end="", flush=True)

            cas_ids, cas_types, cas_pos, cas_box = read_lammps_data(fn)
            vac_t, int_t = analyze_run(equil_ids, equil_types, equil_pos, ref_pos,
                                        ref_box, cas_ids, cas_types, cas_pos, cas_box)

            vac_counts = {e: 0 for e in elements}
            int_counts = {e: 0 for e in elements}
            for t in vac_t:
                if t in TYPE_MAP: vac_counts[TYPE_MAP[t]] += 1
            for t in int_t:
                if t in TYPE_MAP: int_counts[TYPE_MAP[t]] += 1

            dpa_counts = {e: (vac_counts[e]+int_counts[e])/(2*n_atoms_total)
                          for e in elements}

            # Element başına atom sayısı (~%20 her biri = 12500)
            n_el = n_atoms_total // 5
            dpa_el = {e: (vac_counts[e]+int_counts[e]) / (2*n_el) for e in elements}

            # Toplam düzeltme
            tot_vac = sum(vac_counts.values())
            tot_int = sum(int_counts.values())
            tot_dpa = (tot_vac + tot_int) / (2 * n_atoms_total)

            writer.writerow([run_id] +
                            [vac_counts[e] for e in elements] +
                            [int_counts[e] for e in elements] +
                            [f"{dpa_el[e]:.6e}" for e in elements] +
                            [tot_vac, tot_int, f"{tot_dpa:.6e}"])

            all_results.append({
                "run": run_id,
                **{f"vac_{e}": vac_counts[e] for e in elements},
                **{f"int_{e}": int_counts[e] for e in elements},
                **{f"dpa_{e}": dpa_el[e] for e in elements},
                "dpa_total": tot_dpa
            })
            print(f" Vac={tot_vac}, Int={tot_int}, DPA={tot_dpa:.4e}")

    # Ortalama tablo
    if all_results:
        print("\n══ Element Bazında Ortalama DPA (10 koşum) ══")
        print(f"{'Element':>8} {'Ort.Vac':>9} {'Ort.Int':>9} {'Ort.DPA':>12} {'Pay(%)':>8}")
        print("─"*50)
        avg_dpa_total = np.mean([r["dpa_total"] for r in all_results])
        for e in elements:
            avg_v = np.mean([r[f"vac_{e}"] for r in all_results])
            avg_i = np.mean([r[f"int_{e}"] for r in all_results])
            avg_d = np.mean([r[f"dpa_{e}"] for r in all_results])
            pct   = avg_d / avg_dpa_total * 100 if avg_dpa_total > 0 else 0
            print(f"{e:>8} {avg_v:>9.1f} {avg_i:>9.1f} {avg_d:>12.4e} {pct:>7.1f}%")
        print("─"*50)
        print(f"{'TOPLAM':>8} {'':>9} {'':>9} {avg_dpa_total:>12.4e} {'100.0%':>8}")
        print(f"\nSonuç: {OUTPUT}")


if __name__ == "__main__":
    main()
