using MAGEMin_C
using CSV
using DataFrames
using Distributions
using Statistics
using CairoMakie
include("functions.jl")

# Load data
columns = ["SiO2","TiO2","Al2O3","Fe2O3t","MgO","CaO","Na2O","K2O"]
sys_in = "wt"
mafic_xfe3 = 0.22
db = "ig"
file = "Halla_TTG.csv"
data = CSV.read(file, DataFrame);

# Normalize granite compositions
granites = filter(:Code => ==("G"), data)
granite_sample = granites[!, :Sample]
granite_code   = granites[!, :HallaSample]
granites = granites[:, columns]
normalize_rows!(granites)
insertcols!(granites, 1, :Sample => granite_sample)
insertcols!(granites, 2, :Code => granite_code)
CSV.write("preproc_granites_%wt.csv", granites)

# Prepare mafic compositions
mafics = filter(:Code => ==("M"), data)
mafic_columns = copy(columns)
mafic_columns = replace.(mafic_columns, r"t$" => "")
mafic_sample = mafics[!, :Sample]
mafic_code   = mafics[!, :HallaSample]
mafics = mafics[:, columns]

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
insertcols!(results_df, 2, :Code => mafic_code)
results_df[!, :H2O] .= 0.0
CSV.write("preproc_mafics_%mol_0.22xfe3.csv", results_df)