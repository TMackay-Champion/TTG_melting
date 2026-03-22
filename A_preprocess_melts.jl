using MAGEMin_C
using CSV
using DataFrames
using Distributions
using Statistics
using CairoMakie
include("functions.jl")

# Load data
columns = ["SiO2","TiO2","Al2O3","Fe2O3t","MgO","CaO","Na2O","K2O","P2O5"]
sys_in = "wt"
mafic_xfe3 = 0.22
db = "ig"
file = "compositions.csv"
data = CSV.read(file, DataFrame);

# Normalize granite compositions
granites = filter(:Lithology => ==("G"), data)
granite_sample = granites[!, :Sample]
granite_comp = granites[:, columns]
granite_comp = correct_apatite!(granite_comp)
insertcols!(granite_comp, 1, :Sample => granite_sample)
CSV.write("preproc_granites_%wt.csv", granite_comp)

# Prepare mafic compositions
mafics = filter(:Lithology => ==("M"), data)
mafic_sample = mafics[!, :Sample]
mafics = mafics[:, columns]
mafics = correct_apatite!(mafics)
mafic_columns = names(mafics)
mafic_columns = replace.(mafic_columns, r"t$" => "")

bulk_data = Vector{Float64}[]
for (i,row) in enumerate(eachrow(mafics))
    # Get MAGEMin composition
    bulk_rock, ox = BulkXFe3(mafic_columns, collect(row), mafic_xfe3, db, sys_in)
    if i == 1
        global oxide_headers = ox 
    end
    push!(bulk_data, bulk_rock)
end
results_df = DataFrame(reduce(hcat, bulk_data)', oxide_headers)
insertcols!(results_df, 1, :Sample => mafic_sample)
results_df[!, :H2O] .= 0.0
CSV.write("preproc_mafics_%mol_0.22xfe3.csv", results_df)