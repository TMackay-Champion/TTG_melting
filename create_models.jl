using MAGEMin_C
using CSV
using DataFrames
include("functions.jl")

# Set-up T, P and XH2O ranges, MAGEMin parameters, and variables (query) of interest.
n = 30
T    = collect(range(600.0, 2000.0; length=n))
P    = collect(range(4.0, 40.0; length=n))
XH2O    = collect(range(0.0, 10.0; length=n))
xfe3 = 0.3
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
    (:melt, :vol)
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

    outfname = "melt_models/model_$(i).csv"
    grid3D(T, P, XH2O, bulk, sys_in, db, query, outfname)
end
