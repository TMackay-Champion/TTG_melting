# Load modules
using MAGEMin_C
using CSV
using DataFrames

# TMC functions
include("Fn_MAGEMin_variables.jl")


# Function to adjust bulk composition for a given XFe3+
function BulkXFe3(inputComp_oxides,inputComp,xfe3,db,sys_in)
    bulk_rock,ox = convertBulk4MAGEMin(inputComp,inputComp_oxides,sys_in,db);
    idFeO = findall(ox .== "FeO");
    idO = findall(ox .== "O");
    bulk_rock[idO] = (xfe3 * bulk_rock[idFeO])/2; # Correct XFe3+
    return bulk_rock, ox
end


# Function to create model grid and output as CSV
function grid3D(T,P,XH2O,composition,sys_in,db,query,csv_path)
"""
This function creates a 3-D grid over T, P, and XH2O. For each unique value of XH2O, the
function runs the corresponding P-T values in parallel. This is then looped over each value 
of XH2O, providing a modified bulk comp. for each loop.
Can be readily modified for other parameters e.g., XFe3+.
The variable "composition" is a tuple with the oxide names and corresponding wt%.
"""

    # Initialize MAGEMin        
    data  = Initialize_MAGEMin(db, verbose=false);

    # Initialize model grid
    pairs = collect(Iterators.product(T, P))
    Tvec = [t for (t, _) in pairs]; Tvec    = vec(float.(Tvec))
    Pvec = [p for (_, p) in pairs]; Pvec = vec(float.(Pvec))
    Xuniq = unique(XH2O)
    Ntp = length(Tvec)
    Nx  = length(Xuniq)
    N   = Ntp * Nx
    Q = length(query)
    Tcol    = Vector{eltype(T)}(undef, N)
    Pcol    = Vector{eltype(P)}(undef, N)
    Xcol    = Vector{eltype(XH2O)}(undef, N)
    grid       = Matrix{Float64}(undef, N, Q)

    # Calculate grid
    row = 0
    for H2Owt in Xuniq

        # Create bulk composition
        ox, wt = renormalize_bulk(composition, H2Owt)

        # Run in parallel
        M = multi_point_minimization(Pvec,Tvec, data, X=wt, Xoxides=ox, sys_in=sys_in,progressbar=false);

        # Assign to grid
        for i in 1:Ntp
            row += 1
            Tcol[row] = Tvec[i]
            Pcol[row] = Pvec[i]
            Xcol[row] = H2Owt
            d = run_query(M[i],query)
            grid[row,:] = d
        end
    end
    Finalize_MAGEMin(data)

    # Build DataFrame
    df = DataFrame(T=Tcol, P=Pcol, XH2O=Xcol)
    names = [string(a, "_", b) for (a, b) in query]
    for j in 1:Q
        colname = names === nothing ? "grid$(j)" : names[j]
        df[!, colname] = grid[:,j]
    end
    sort!(df, [:T, :P, :XH2O])
    CSV.write(csv_path, df)
    return df
end


# Function to re-calculate bulk composition with new H2Owt%.
function renormalize_bulk(bulk::NamedTuple, newH2O::Real)
    ox  = bulk.oxides
    wt  = copy(bulk.wt)   # don’t overwrite input
    idx = findfirst(==( "H2O" ), ox)  # locate H2O index

    # old non-H2O part
    others = setdiff(1:length(wt), [idx])
    sum_others = sum(wt[others])

    # rescale others to (100 - newH2O)
    scale = (100.0 - newH2O) / sum_others
    wt[others] .= wt[others] .* scale
    wt[idx] = newH2O

    return ox, wt
end