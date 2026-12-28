#!/usr/bin/env python3
"""
MACE-MP-0 hız testi — W35 Ta30 Re17.5 Cr17.5 BCC kutusu
25x25x25 → 31250 atom (BCC birim hücre 2 atom)
"""
import time
import numpy as np
from ase import Atoms
from ase.build import bulk
from ase.md.velocitydistribution import MaxwellBoltzmannDistribution
from ase.md.verlet import VelocityVerlet
from ase import units
from mace.calculators import mace_mp
import warnings
warnings.filterwarnings('ignore')

print("MACE-MP-0 yükleniyor...")
calc = mace_mp(model='medium', dispersion=False, default_dtype='float32', device='cpu')

# W BCC kafes (a=3.165 Å), 10x10x10 → 2000 atom (hız testi için)
print("Yapı kuruluyor (10x10x10 BCC, 2000 atom)...")
base = bulk('W', 'bcc', a=3.165, cubic=True)
atoms = base.repeat([10, 10, 10])  # 2000 atom

# Bileşimi W35 Ta30 Re17.5 Cr17.5 olarak ata
n = len(atoms)
symbols = (
    ['W'] * int(n * 0.35) +
    ['Ta'] * int(n * 0.30) +
    ['Re'] * int(n * 0.175) +
    ['Cr'] * (n - int(n*0.35) - int(n*0.30) - int(n*0.175))
)
np.random.shuffle(symbols)
atoms.symbols = symbols
print(f"  Toplam atom: {n}, bileşim: W={symbols.count('W')} Ta={symbols.count('Ta')} Re={symbols.count('Re')} Cr={symbols.count('Cr')}")

atoms.calc = calc

# İlk kuvvet hesabı (ısınma)
print("İlk kuvvet hesabı yapılıyor (ısınma)...")
t0 = time.time()
f = atoms.get_forces()
t1 = time.time()
print(f"  İlk hesap: {t1-t0:.1f} saniye")

# 5 adım NVE — adım başına süre
print("5 adım NVE çalışıyor...")
MaxwellBoltzmannDistribution(atoms, temperature_K=300)
dyn = VelocityVerlet(atoms, timestep=1.0*units.fs)
t2 = time.time()
dyn.run(5)
t3 = time.time()

dt_per_step = (t3-t2) / 5
print(f"\n--- Sonuç ---")
print(f"2000 atom, adım başına süre: {dt_per_step:.2f} saniye")
print(f"Tahmin (10000 adım cascade): {10000*dt_per_step/3600:.1f} saat")
print(f"Tahmin (200000 adım NVT)   : {200000*dt_per_step/3600:.1f} saat")

# 25x25x25 için ölçek tahmini (MACE O(N) değil, yaklaşık O(N^1.5))
scale = (31250/2000)**1.5
print(f"\n25x25x25 (31250 atom) için tahmin:")
print(f"  Cascade (10000 adım): {10000*dt_per_step*scale/3600:.1f} saat")
print(f"  NVT (200000 adım)   : {200000*dt_per_step*scale/3600:.1f} saat")
