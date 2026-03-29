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
    #0.05 .* mean(col)
end
#y_min = [-14.20, -5.89, -0.46, 0.28, -3.70, -1.15, -1.71]
#y_max = [5.30, 3.23, 3.07, 1.79, 1.41, 3.24, 4.55]
#d_sigma = max.(abs.(y_min), abs.(y_max))./2
d_sigma[1] = max(d_sigma[1], 5)
#d_sigma = [4.4, 3.1, 0.9, 1.1, 1.6, 1.1, 0.5]
#d_sigma = [5, 1.3, 1.2, 1.3, 1.2, 1.1, 0.4]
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