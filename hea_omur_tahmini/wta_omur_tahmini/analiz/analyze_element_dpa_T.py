#!/usr/bin/env python3
"""
Sıcaklık bağımlı DPA analizi: 300K / 500K / 700K karşılaştırması.
Her sıcaklıkta 5 ardışık kaskad → Wigner-Seitz Frenkel çifti sayımı.
"""
import numpy as np
from scipy.spatial import KDTree
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import os, re

BASE = "/Users/durdane/Desktop/lit-agent/hea_omur_tahmini/lammps_notron_50keV_25x"
N_CELLS  = 25
N_ATOMS  = N_CELLS**3 * 4   # 62500
PKA_EV   = 50000.0
E_DISP   = 25.0
N_RUNS_T = 10

# ─── LAMMPS data reader ───────────────────────────────────────────────────────
def read_lammps_data(fname):
    pos, types, ids = [], [], []
    box = {}
    with open(fname) as f:
        lines = f.readlines()
    n_atoms = None; atoms_start = None
    for i, line in enumerate(lines):
        s = line.strip()
        if s.endswith("atoms"):
            try: n_atoms = int(s.split()[0])
            except: pass
        for tag, key in [("xlo xhi","x"),("ylo yhi","y"),("zlo zhi","z")]:
            if tag in line:
                p = line.split()
                box[f"{key}lo"]=float(p[0]); box[f"{key}hi"]=float(p[1])
        if s.startswith("Atoms"):
            atoms_start = i+2; break
    for line in lines[atoms_start:atoms_start+n_atoms]:
        p = line.split()
        if len(p) >= 5:
            ids.append(int(p[0])); types.append(int(p[1]))
            pos.append([float(p[2]),float(p[3]),float(p[4])])
    return np.array(ids), np.array(types), np.array(pos), box

def ideal_fcc(box, n=25):
    Lx=box["xhi"]-box["xlo"]; Ly=box["yhi"]-box["ylo"]; Lz=box["zhi"]-box["zlo"]
    ax=Lx/n; ay=Ly/n; az=Lz/n
    basis=np.array([[0,0,0],[.5,.5,0],[.5,0,.5],[0,.5,.5]])
    sites=[]
    for ix in range(n):
        for iy in range(n):
            for iz in range(n):
                for b in basis:
                    sites.append([box["xlo"]+(ix+b[0])*ax,
                                  box["ylo"]+(iy+b[1])*ay,
                                  box["zlo"]+(iz+b[2])*az])
    return np.array(sites)

def cm_drift(ref_ids,ref_pos,cas_ids,cas_pos,box):
    L=np.array([box["xhi"]-box["xlo"],box["yhi"]-box["ylo"],box["zhi"]-box["zlo"]])
    rd={a:p for a,p in zip(ref_ids,ref_pos)}; cd={a:p for a,p in zip(cas_ids,cas_pos)}
    disps=[]
    for a in rd:
        if a in cd:
            d=cd[a]-rd[a]; d-=L*np.round(d/L); disps.append(d)
    return np.median(disps,axis=0)

def wigner_seitz(ref_sites,ref_box,equil_ids,equil_pos,cas_ids,cas_pos,cas_box):
    L=np.array([ref_box["xhi"]-ref_box["xlo"],
                ref_box["yhi"]-ref_box["ylo"],ref_box["zhi"]-ref_box["zlo"]])
    lo=np.array([ref_box["xlo"],ref_box["ylo"],ref_box["zlo"]])
    drift=cm_drift(equil_ids,equil_pos,cas_ids,cas_pos,cas_box)
    ref_n=(ref_sites-lo)%L
    cas_n=((cas_pos-drift)-lo)%L
    tree=KDTree(ref_n,boxsize=L)
    _,sidx=tree.query(cas_n,k=1,workers=-1)
    occ=np.bincount(sidx,minlength=len(ref_sites))
    nv=int(np.sum(occ==0)); ni=int(np.sum(occ>1))
    return min(nv,ni)

# ─── Referanslar ─────────────────────────────────────────────────────────────
equil_ids,_,equil_pos,ref_box=read_lammps_data(f"{BASE}/equilibrated/hea_300K.data")
ref_sites=ideal_fcc(ref_box)
print(f"İdeal kafes: {len(ref_sites)} site")

results=[]
for temp in [300,500,700]:
    print(f"\n── {temp} K ──────────────────────────")
    if temp==300:
        run_fmt=f"{BASE}/cascade_data/run{{run}}_final.data"
        equil_file=f"{BASE}/equilibrated/hea_300K.data"
    else:
        run_fmt=f"{BASE}/cascade_data_T/run_T{temp}_{{run}}_final.data"
        equil_file=f"{BASE}/equilibrated/hea_{temp}K.data"

    if not os.path.exists(equil_file):
        print(f"  {equil_file} bulunamadı, atlanıyor"); continue

    eq_ids,_,eq_pos,_=read_lammps_data(equil_file)
    cum_dpa=0.0
    for run in range(1,N_RUNS_T+1):
        fpath=run_fmt.format(run=run)
        if not os.path.exists(fpath):
            print(f"  Run {run}: dosya yok"); continue
        cas_ids,_,cas_pos,cas_box=read_lammps_data(fpath)
        nF=wigner_seitz(ref_sites,ref_box,eq_ids,eq_pos,cas_ids,cas_pos,cas_box)
        md_dpa=nF/N_ATOMS
        cum_dpa+=md_dpa
        nrt_dpa=0.8*PKA_EV/(2*E_DISP*N_ATOMS)*run
        print(f"  Run {run}: Frenkel={nF:4d}  MD DPA={md_dpa:.4e}  Küm={cum_dpa:.4e}")
        results.append({"temp":temp,"run":run,"frenkel":nF,
                        "md_dpa":md_dpa,"cum_dpa":cum_dpa,"nrt_dpa":nrt_dpa})

if not results:
    print("Analiz edilecek veri yok."); exit()

df=pd.DataFrame(results)
csv_path=f"{BASE}/cascade_data_T/dpa_temperature_comparison.csv"
os.makedirs(f"{BASE}/cascade_data_T",exist_ok=True)
df.to_csv(csv_path,index=False)
print(f"\nCSV kaydedildi: {csv_path}")

# ─── Grafik ───────────────────────────────────────────────────────────────────
colors={300:"#1f77b4",500:"#ff7f0e",700:"#d62728"}
fig,axes=plt.subplots(1,2,figsize=(13,5))

ax=axes[0]
for t in df["temp"].unique():
    d=df[df["temp"]==t]
    ax.plot(d["run"],d["cum_dpa"],"o-",color=colors.get(t,"gray"),
            linewidth=2,label=f"{t} K (MD)")
ax.set_xlabel("Kaskad koşumu",fontsize=12)
ax.set_ylabel("Kümülatif DPA / atom",fontsize=12)
ax.set_title("Sıcaklık etkisi — kümülatif DPA",fontsize=11)
ax.legend(); ax.grid(True,alpha=0.3)

ax=axes[1]
for t in df["temp"].unique():
    d=df[df["temp"]==t]
    ax.bar([f"Run {r}" for r in d["run"]],d["frenkel"],
           color=colors.get(t,"gray"),alpha=0.7,label=f"{t} K")
ax.set_xlabel("Koşum",fontsize=12)
ax.set_ylabel("Frenkel çifti",fontsize=12)
ax.set_title("Sıcaklık etkisi — Frenkel çifti/kaskad",fontsize=11)
ax.legend(); ax.grid(True,alpha=0.3,axis="y")

fig.tight_layout()
png_path=f"{BASE}/cascade_data_T/dpa_temperature_comparison.png"
fig.savefig(png_path,dpi=150)
print(f"Grafik kaydedildi: {png_path}")

# ─── Özet ─────────────────────────────────────────────────────────────────────
print("\n── Özet ──────────────────────────────────────")
for t in df["temp"].unique():
    d=df[df["temp"]==t]
    print(f"  {t} K: ortalama Frenkel={d['frenkel'].mean():.1f}±{d['frenkel'].std():.1f}  "
          f"toplam DPA={d['cum_dpa'].iloc[-1]:.4e}")
