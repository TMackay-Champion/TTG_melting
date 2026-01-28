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
P    = collect(range(2.0, 30.0; length=n))
XH2O    = collect(range(0.0, 9.0; length=n))
xfe3 = 0.22
db = "mb"
sys_in = "wt"
query = [
    (:melt, :K2O),
    (:melt, :Na2O),
    (:melt, :CaO),
    (:melt, :FeO),
    (:melt, :MgO),
    (:melt, :Al2O3),
    (:melt, :SiO2),
    (:melt, :vol),
    (:g, :vol),
    (:amp, :vol),
    (:ru, :vol),
    (:ilm, :vol),
    (:H2O, :wt),
    (:H2O, :mol)
]

# Read in composition data
data = CSV.read("Halla_TTG.csv", DataFrame);
mafics = filter(:Code => ==("M"), data);

# Convert to FeO
MFe = 55.845
MO  = 15.999
MFe2O3 = 2MFe + 3MO
MFeO   = MFe + MO
factor = 2*MFeO / MFe2O3        # ≈ 0.8998
mafics[!, :FeO] = mafics[!, :Fe2O3] .* factor;
select!(mafics, Not(:Fe2O3));      # remove Fe2O3 column

# Normalize to 100%
function normalize_to_100(df::DataFrame, cols::Vector{Symbol})
    for i in 1:nrow(df)
        s = sum(skipmissing(df[i, cols]))
        if s == 0 || ismissing(s); continue; end
        scale = 100 / s
        for c in cols
            v = df[i, c]
            if !ismissing(v); df[i, c] = v * scale; end
        end
    end
    return df
end
oxide_cols = [:SiO2, :TiO2, :Al2O3, :FeO, :MnO, :MgO, :CaO, :Na2O, :K2O];
mafics = normalize_to_100(mafics,oxide_cols);

# Fix XFe3+
bulk_rocks = []
oxides = []
for mafic in eachrow(mafics)
    comps = Float64.(collect(mafic[oxide_cols]))
    bulk_rock, ox = BulkXFe3(String.(oxide_cols),comps, xfe3, db, sys_in)
    push!(bulk_rocks, bulk_rock)
    push!(oxides, ox)
end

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
    cols = 4:10
    melt_cols = names(df_corrected)[cols]
    d = CSV.read("melts_processed.csv", DataFrame)[:, melt_cols]
    @assert names(d) == melt_cols "Melt columns in df and data do not match"
    obs = [Float64(d[i, c]) for c in melt_cols]
    #obs_sigma = 0.1 .* obs
    #obs_sigma = [0.75,0.75,0.75,0.75,0.75,2,2]
    #obs_sigma = [1.47, 0.22, 0.28, 3.62, 1.17, 6.52, 6.81] ./ 2 
    obs_sigma = [1.07, 0.77, 0.93, 1.88, 0.44, 1.59, 2.87]
    #"melt_K2O", "melt_Na2O", "melt_CaO", "melt_FeO", "melt_MgO", "melt_Al2O3", "melt_SiO2"
   # obs_sigma = [0.5,0.75,0.75,0.75,0.75,1.5,1.5]
    #rel_err_factors = [0.25, 0.25, 0.25, 0.25, 0.25, 0.25, 0.01]
    #obs_sigma = max.(obs .* rel_err_factors, 0.5)


    # Calculate Bayesian Statistics
    runBayes(df_corrected, cols, obs, obs_sigma, i; verbose = ifelse(i == 1, true, false))

end

# You can run marginals over data variables (e.g., vol_g) to calculate the probability of each.
# p_volg_gt0 = sum(post[df.vol_g .> 0])
# Maybe display this as a histogram over all samples. Interesting to see if there are any trends. 

# This could be computed across all samples using a joint probabilities approach.
# So if the prior is flat (or constant across models), you can combine by 
# multiplying the per-sample posteriors elementwise then renormalizing
