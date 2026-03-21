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
trace_elements = ["Th"]
include_trace = 0; # 1 = yes, else = no

# Data and data uncertainty
data = granites[:,oxides];
trace_data = granites[:,trace_elements]
TTGs = data[data.SiO2 .< 73, :]

# Median absolute deviation, normalized to robust standard deviation
d_sigma = map(eachcol(TTGs)) do col
    mad(collect(skipmissing(col));normalize=true)
end
println(d_sigma)


# Loop over samples
nSamples = nrow(data)
oxides_melt = "melt_" .* oxides
for i = 1:nSamples
    # Print progress
    println("Sample $(i)\n")
    
    # Load model
    model_dataframe = CSV.read("minimally_saturated/sample_$(i).csv", DataFrame)
    @assert ("melt_" .* names(data)) == names(model_dataframe[:, oxides_melt])
    for col in oxides_melt # Replace both NaN and Inf with 0.0 for specific columns
        model_dataframe[!, col] .= ifelse.(isfinite.(model_dataframe[!, col]), model_dataframe[!, col], 0.0)
    end
    trace_model = CSV.read("minimally_saturated/sample_$(i).csv", DataFrame)
    trace_model = trace_model[:,trace_elements]
    @assert (names(trace_data) == names(trace_model))
        for col in trace_elements # Replace both NaN and Inf with 0.0 for specific columns
        trace_model[!, col] .= ifelse.(isfinite.(trace_model[!, col]), trace_model[!, col], 0.0)
    end
    trace_model = Matrix(trace_model)

    # Filter
    Pressure = model_dataframe[!, "P"]
    model_dataframe = model_dataframe[Pressure .>= 4.0, :]
    trace_model = trace_model[Pressure .>= 4.0,:]

    # Assign data
    d = Float64.(Vector(data[i, :])) # Major elements
    trace_obs = Float64.(Vector(trace_data[i, :]))

    # Calculate Bayesian Statistics
    runBayes(model_dataframe, oxides_melt, d, d_sigma, trace_obs, trace_model, include_trace, i; verbose = ifelse(i == 1, true, false))

end

# From runBayes
    # # Select columns of interest and remove NaNs
    # melt_cols = names(df)[cols]
    # @assert melt_cols == col_names "Wrong columns" 
    # if verbose;
    #     println("Using melt columns: ", melt_cols)
    # end
    # M_all = Matrix(df[:, melt_cols])
    # M_all .= ifelse.(isfinite.(M_all), M_all, 0.0)
    # # Make sure it sums to 100
    # #s = sum(M_all, dims=2)
    # #valid = s .!= 0.0
    # #M_all[vec(valid), :] .= M_all[vec(valid), :] ./ s[vec(valid)] .* 100.0
    # M = Matrix(M_all)

# # Read in data
#     cols = vcat(4:6,7:10)
#     melt_cols = names(df_corrected)[cols]
#     d = CSV.read("melts_processed.csv", DataFrame)[:, melt_cols]
#     #d = normalize_rows!(d)
#     @assert names(d) == melt_cols "Melt columns in df and data do not match"
#     obs = [Float64(d[i, c]) for c in melt_cols]
#     obs_sigma = [1.07, 0.77, 0.93,1.88, 0.44, 1.59, 2.90, 0.26] # From population sigma
#     obs_sigma = obs_sigma[(cols .- 3)];
#rename!(df_corrected, Dict("H2O_molpct_rock" => "H2O_mol"))