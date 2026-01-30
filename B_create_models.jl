using MAGEMin_C
using CSV
using DataFrames
using Distributions
using Statistics
using CairoMakie
include("functions.jl")

# Run using julia --project=. --threads=10 create_models.jl

# Set-up T, P and XH2O ranges, MAGEMin parameters, and variables (query) of interest.
n = 40
T    = collect(range(600.0, 1250.0; length=n))
P    = collect(range(1.0, 25.0; length=n))
XH2O    = collect(range(0.0, 9.0; length=n))
db = "ig"
sys_in = "mol"
query = [
    (:melt, :K2O),
    (:melt, :Na2O),
    (:melt, :CaO),
    (:melt, :Fe2O3t),
    (:melt, :MgO),
    (:melt, :Al2O3),
    (:melt, :SiO2),
    (:melt, :TiO2),
    (:melt, :vol),
    (:g, :vol),
    (:cpx, :vol),
    (:amp, :vol),
    (:ru, :vol),
    (:ilm, :vol),
    (:H2O, :wt),
    (:H2O, :mol)
]

# Read in starting composition data
mafics = CSV.read("mafic_comps_%mol.csv", DataFrame);


# Create model grids and save as CSV
ox_flat = unique!(vec(reduce(vcat, oxides[1, :])))
for (i, bulk_rock) in enumerate(bulk_rocks)

    bulk = (oxides =  ox_flat,
                wt     = collect(bulk_rock))
    fname = "model_$(i).csv"
    outfname = "raw_melt_models/" * fname
    #df = grid3D(T, P, XH2O, bulk, sys_in, db, query, outfname)
    # Provide model correction for minimal saturation (1 mol% H2O in rock prior to melting)
    #df_corrected = calculate_H2O_molpct(df,0.01,fname)
    df_corrected = CSV.read("minimally_saturated/model_$(i).csv", DataFrame)
    rename!(df_corrected, Dict("H2O_molpct_rock" => "H2O_mol"))

    # Read in data
    cols = vcat(4:6,7:10)
    melt_cols = names(df_corrected)[cols]
    d = CSV.read("melts_processed.csv", DataFrame)[:, melt_cols]
    #d = normalize_rows!(d)
    @assert names(d) == melt_cols "Melt columns in df and data do not match"
    obs = [Float64(d[i, c]) for c in melt_cols]
    obs_sigma = [1.07, 0.77, 0.93,1.88, 0.44, 1.59, 2.90, 0.26] # From population sigma
    obs_sigma = obs_sigma[(cols .- 3)];
    # Calculate Bayesian Statistics
    runBayes(df_corrected, cols, melt_cols, obs, obs_sigma, i; verbose = ifelse(i == 1, true, false))

end

# You can run marginals over data variables (e.g., vol_g) to calculate the probability of each.
# p_volg_gt0 = sum(post[df.vol_g .> 0])
# Maybe display this as a histogram over all samples. Interesting to see if there are any trends. 

# This could be computed across all samples using a joint probabilities approach.
# So if the prior is flat (or constant across models), you can combine by 
# multiplying the per-sample posteriors elementwise then renormalizing
