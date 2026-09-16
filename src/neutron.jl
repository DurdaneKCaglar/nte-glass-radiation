module Neutron

export neutron_hvl, neutron_sigma_a, neutron_mfp, OXIDES

using CSV, DataFrames

const OXIDES = ["La2O3","Eu2O3","Gd2O3","Tb2O3","Dy2O3","Tm2O3","Yb2O3","Lu2O3","Y2O3"]

# ─── Atomik kütleler (g/mol) ─────────────────────────────────────────────────
const A = Dict(
    "B"  => 10.811,
    "Na" => 22.990,
    "O"  => 15.999,
    "La" => 138.905,
    "Eu" => 151.964,
    "Gd" => 157.250,
    "Tb" => 158.925,
    "Dy" => 162.500,
    "Tm" => 168.934,
    "Yb" => 173.045,
    "Lu" => 174.967,
    "Y"  =>  88.906,
)

# ─── Termik nötron soğurma tesir kesitleri (barn) — ENDF/B-VIII.0 ────────────
# Kaynak: Brookhaven National Nuclear Data Center, ENDF/B-VIII.0 (2018)
const SIGMA_A = Dict(
    "B"  => 767.0,
    "Na" =>   0.530,
    "O"  =>   0.000190,
    "La" =>   8.97,
    "Eu" => 4530.0,
    "Gd" => 49700.0,
    "Tb" =>  23.4,
    "Dy" =>  994.0,
    "Tm" =>  100.0,
    "Yb" =>   34.8,
    "Lu" =>   74.0,
    "Y"  =>    1.28,
)

# ─── NTE elementini oksit adından çıkar ──────────────────────────────────────
const OXIDE_TO_EL = Dict(
    "La2O3" => "La", "Eu2O3" => "Eu", "Gd2O3" => "Gd",
    "Tb2O3" => "Tb", "Dy2O3" => "Dy", "Tm2O3" => "Tm",
    "Yb2O3" => "Yb", "Lu2O3" => "Lu", "Y2O3"  => "Y",
)

# ─── Yoğunluk modeli (objective.jl ile aynı) ─────────────────────────────────
const M_B2O3  = 69.62;  const M_Na2O = 61.98
const M_RE2O3 = Dict("La2O3"=>325.818,"Eu2O3"=>351.925,"Gd2O3"=>362.498,
                     "Tb2O3"=>365.847,"Dy2O3"=>372.997,"Tm2O3"=>385.865,
                     "Yb2O3"=>394.078,"Lu2O3"=>397.932,"Y2O3" =>225.809)
const DVM     = Dict("La2O3"=>0.454,"Eu2O3"=>0.5508,"Gd2O3"=>0.561,
                     "Tb2O3"=>0.5626,"Dy2O3"=>0.5637,"Tm2O3"=>0.5675,
                     "Yb2O3"=>0.569,"Lu2O3"=>0.5698,"Y2O3" =>0.565)
const VM0     = 27.179

function _density(oxide::String, x::Float64)::Float64
    x = clamp(x, 0.5, 20.0)
    M_avg = (50*M_B2O3 + (50-x)*M_Na2O + x*M_RE2O3[oxide]) / 100
    Vm    = VM0 + x * DVM[oxide]
    return M_avg / Vm
end

# ─── Ağırlık fraksiyonları ────────────────────────────────────────────────────
# 50B₂O₃ - (50-x)Na₂O - xRE₂O₃  (mol%)
# Her bileşeni atomlarına ayır, toplam kütleye böl
function _weight_fractions(oxide::String, x::Float64)
    re = OXIDE_TO_EL[oxide]
    # mol başına atom sayıları (100 mol cam için)
    n_B  = 50 * 2          # B₂O₃ → 2B
    n_O  = 50 * 3 + (50-x)*1 + x*3   # tüm oksitlerden O
    n_Na = (50-x) * 2      # Na₂O → 2Na
    n_RE = x * 2           # RE₂O₃ → 2RE

    m_B  = n_B  * A["B"]
    m_O  = n_O  * A["O"]
    m_Na = n_Na * A["Na"]
    m_RE = n_RE * A[re]
    m_tot = m_B + m_O + m_Na + m_RE

    return Dict("B"=>m_B/m_tot, "O"=>m_O/m_tot, "Na"=>m_Na/m_tot, re=>m_RE/m_tot)
end

# ─── Makroskopik soğurma tesir kesiti (cm⁻¹) ─────────────────────────────────
const NA = 6.02214076e23   # Avogadro

"""
    neutron_sigma_a(oxide, x) → Float64

50B₂O₃-(50-x)Na₂O-xRE₂O₃ camı için termik nötron
makroskopik soğurma tesir kesiti Σ_a (cm⁻¹).
"""
function neutron_sigma_a(oxide::String, x::Float64)::Float64
    ρ  = _density(oxide, x)
    wf = _weight_fractions(oxide, x)
    re = OXIDE_TO_EL[oxide]
    elements = ["B", "Na", "O", re]
    Σ = sum(wf[el] * SIGMA_A[el] / A[el] for el in elements)
    return ρ * NA * 1e-24 * Σ
end

"""
    neutron_hvl(oxide, x) → Float64

Termik nötron HVL (cm) = ln(2) / Σ_a
"""
function neutron_hvl(oxide::String, x::Float64)::Float64
    return log(2) / neutron_sigma_a(oxide, x)
end

"""
    neutron_mfp(oxide, x) → Float64

Termik nötron ortalama serbest yolu MFP (cm) = 1 / Σ_a
"""
function neutron_mfp(oxide::String, x::Float64)::Float64
    return 1.0 / neutron_sigma_a(oxide, x)
end

end  # module
