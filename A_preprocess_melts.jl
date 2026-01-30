using MAGEMin_C
using CSV
using DataFrames
using Distributions
using Statistics
using CairoMakie
include("functions.jl")

# Load data
columns = ["SiO2","TiO2","Al2O3","Fe2O3","MgO","CaO","Na2O","K2O"]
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
CSV.write("preproc_granites.csv", granites)

# Prepare mafic compositions
mafics = filter(:Code => ==("M"), data)
mafic_sample = mafics[!, :Sample]
mafic_code   = mafics[!, :HallaSample]
mafics = mafics[:, columns]
normalize_rows!(mafics)
insertcols!(mafics, 1, :Sample => mafic_sample)
insertcols!(mafics, 2, :Code => mafic_code)
