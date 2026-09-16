using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))

include(joinpath(@__DIR__, "../src/neutron.jl"))
using .Neutron
using CSV, DataFrames

const CONCS = [0.5, 1.0, 3.0, 5.0, 10.0, 15.0, 20.0]

rows = NamedTuple[]
for oxide in OXIDES
    for x in CONCS
        σ   = neutron_sigma_a(oxide, x)
        hvl = neutron_hvl(oxide, x)
        mfp = neutron_mfp(oxide, x)
        push!(rows, (oxide=oxide, x_mol_pct=x, Sigma_a_cm=σ, HVL_n_cm=hvl, MFP_n_cm=mfp))
    end
end

df = DataFrame(rows)
out = joinpath(@__DIR__, "../data/processed/neutron_data.csv")
CSV.write(out, df)
println("Kaydedildi: $out")
println(df)
