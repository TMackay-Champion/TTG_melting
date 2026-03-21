using MAGEMin_C
using CSV
using DataFrames
using Distributions
using Statistics
using CairoMakie
include("functions.jl")

# Run using julia --project=. --threads=10 B_create_models.jl

# Set-up T, P and XH2O ranges, MAGEMin parameters, and variables (query) of interest.
# Read in starting composition data
mafics = CSV.read("preproc_mafics_%mol_0.22xfe3.csv", DataFrame);
samples = mafics[!,"Sample"]
oxides = ["SiO2","Al2O3","CaO","MgO","FeO","K2O","Na2O","TiO2","O","Cr2O3","H2O"]
db = "ig"
sys_in = "mol"

# Trace elements
Dvalues = (Rb = 0.45, Sr = 0.45, Ta = 1.37, Y = 2.7, Th = 0.01)
file = "Halla_TTG.csv"
data = CSV.read(file, DataFrame);
mafic_trace_comps = filter(:Code => ==("M"), data)

# Grid
n = 40
T    = collect(range(600.0, 1250.0; length=n))
P    = collect(range(2.0, 25.0; length=n))
XH2O    = collect(range(0.0, 9.0; length=n))

query = [
    (:melt, :K2O),
    (:melt, :Na2O),
    (:melt, :CaO),
    (:melt, :Fe2O3t),
    (:melt, :MgO),
    (:melt, :Al2O3),
    (:melt, :SiO2),
    (:melt, :TiO2),
    (:melt, :H2O),
    (:melt, :wt),
    (:melt, :vol),
    (:g, :vol),
    (:cpx, :vol),
    (:amp, :vol),
    (:plag, :vol),
    (:ru, :vol),
    (:ilm, :vol),
    (:H2O, :wt),
    (:H2O, :mol)
]

# Create model grids and save as CSV
bulk_rocks = mafics[:,oxides];
for (i, bulks) in enumerate(eachrow(bulk_rocks))

    # Bulk comp + sample number
    bulk = (oxides =  oxides,
                mol = collect(bulks))
    sample = samples[i]

    # Get trace element concentration
    mafic_trace = (Rb = mafic_trace_comps[sample,"Rb"],
        Sr = mafic_trace_comps[sample,"Sr"], 
        Ta = mafic_trace_comps[sample,"Ta"], 
        Y = mafic_trace_comps[sample,"Y"], 
        Th = mafic_trace_comps[sample,"Th"])

    # Outfile name
    fname = "sample_$(sample).csv"
    outfname = "raw_melt_models/" * fname

    # Run grid calculations
    df = grid3D(T, P, XH2O, bulk, db, query, outfname, Dvalues, mafic_trace)

    # Provide model correction for minimal saturation (1 mol% H2O in rock prior to melting)
    df_corrected = calculate_H2O_molpct(df,0.01,fname)

end