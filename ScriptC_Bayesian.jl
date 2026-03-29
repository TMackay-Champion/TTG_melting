using MAGEMin_C
using CSV
using DataFrames
using Distributions
using Statistics
using CairoMakie
using StatsBase
include("functions.jl")

# Import data
granites = CSV.read("preproc_granites_%wt.csv", DataFrame);
samples = granites[!,"Sample"]
oxides = ["SiO2","Al2O3","Fe2O3t","MgO","CaO","Na2O","K2O"]
minP = 4; # Minimum pressure to consider

# Data and data uncertainty
data = granites[:,oxides];

# Model (+ pressure filter)
oxides_melt = "melt_" .* oxides
model_dataframe = CSV.read("models/minimally_saturated_sample_AV.csv", DataFrame)
@assert ("melt_" .* names(data)) == names(model_dataframe[:, oxides_melt])
for col in oxides_melt # Replace both NaN and Inf with 0.0
    model_dataframe[!, col] .= ifelse.(isfinite.(model_dataframe[!, col]), model_dataframe[!, col], 0.0)
end
Pressure = model_dataframe[!, "P"]
model_dataframe = model_dataframe[Pressure .>= minP, :]

# Median absolute deviation, normalized to robust standard deviation
d_sigma = map(eachcol(data)) do col
    mad(col; normalize=true).*0.5
end
d_sigma[1] = max(d_sigma[1], 5)
println(d_sigma)

# Loop over samples
nSamples = nrow(data)
for i = 1:nSamples
    # Print progress
    println("Sample $(i)\n")

    # Assign data
    d = Float64.(Vector(data[i, :])) # Major elements

    # Fname
    s = samples[i]
    fname = "$(s)";

    # Calculate Bayesian Statistics
    runBayes(model_dataframe, oxides_melt, d, d_sigma, fname; verbose = ifelse(i == 1, true, false))

end
println("\nFinished")