# This file contains functions to extract variables from the output of MAGEMin.
# Each function corresponds to a specific mineral phase and extracts the desired variables.
# Written by T. Mackay-Champion, University of Oxford, 2025

# --- Structure for phases ---
struct Phase
    aliases::Vector{String}
    endmembers::Vector{String}
    cations::Union{Nothing, Tuple{Any,Any}}   # (oxygens, water)
    variables::Vector{Symbol}
end

# --- Phase dictionary ---
phases = Dict{String,Phase}()
phases["g"] = Phase(["g"], ["py","alm","gr","spss","kho"], 
                    (12, true), [:XMg,:pyTOT,:vol])
phases["st"] = Phase(["st"], String[], 
                    (48, true), [:XMg,:vol])
phases["crd"] = Phase(["crd"], String[], 
                    (18, true), [:XMg,:vol])
phases["chl"] = Phase(["chl"], String[], 
                    (14, true), [:XMg,:vol])
phases["bi"] = Phase(["bi"], String[], 
                    (11, true), [:XMg,:vol])
phases["mu"] = Phase(["mu","pat"], ["cel"], 
                    (11, true), [:XMg,:Xpa,:vol])
phases["plag"] = Phase(["fsp","pl"], ["an","ab"], 
                    (8, true), [:vol])
phases["afs"] = Phase(["fsp","afs"], ["san","ab"], 
                    (8, true), [:vol])
phases["ep"] = Phase(["ep"], String[], 
                    (12.5, false), [:XFe,:vol])
phases["amp"] = Phase(["amp"], String[], 
                    (22, true), [:amp_sites,:vol])
phases["cpx"] = Phase(["cpx","pig","Na-cpx"], String[], 
                    (6, true), [:XMg,:Xjd,:vol])
phases["ol"] = Phase(["ol"], ["fo","fa"], 
                    (4, true), [:XMg,:vol])
phases["melt"] = Phase(["melt","liq"], String[],
                    nothing, [:vol,:anhydrous_oxides])
phases["ky"] = Phase(["ky"], String[],
                    nothing, [:vol])
phases["sill"] = Phase(["sill"], String[],
                    nothing, [:vol])
phases["and"] = Phase(["and"], String[],
                    nothing, [:vol])
phases["q"] = Phase(["q"], String[],
                    nothing, [:vol])
phases["ru"] = Phase(["ru"], String[],
                    nothing, [:vol])
# ...add more phases as needed

# ----------------------------------------------
# --- General functions to extract variables ---
# ----------------------------------------------
# Function to extract phase index from MAGEMin output
# If the phase is not present, it returns nothing.
# If there are two phases with the same name (e.g., two melt phases), 
# it returns the index of the most abundant phase.
function f_aliases(out, phase_names)
    indices = findall(x -> x in phase_names, out.ph)
    if isempty(indices)
        return nothing
    else
        # Return the index of the most abundant phase
        vol_fracs = out.ph_frac_vol[indices]
        max_index = indices[argmax(vol_fracs)]
        return max_index
    end
end

# Function to extract endmember fractions from MAGEMin output
function f_endmembers(out, index, endmembers::Vector{String})

    # Get list of endmembers from MAGEMin output
    endmember_list = out.SS_vec[index].emNames;

    # Extract fractions for specified endmembers.
    # If an endmember is not present, assign NaN.
    vals = [
        let i = findfirst(isequal(m), endmember_list)
            i === nothing ? NaN : out.SS_vec[index].emFrac[i]
        end
        for m in endmembers
    ]
    NamedTuple{Tuple(Symbol.(endmembers))}(Tuple(vals))
end

# Function to extract cation apfu from MAGEMin output
function f_cations(out, index, oxygens, include_H2O::Bool = true)
    phaseInfo = out.SS_vec[index]
    oxides = out.oxides;
    comp = phaseInfo.Comp;
    cations, oxygen_total = f_molesCation(oxides,comp,include_H2O)
    normalization_factor = oxygens / oxygen_total
    cations = (; (k => v * normalization_factor for (k, v) in pairs(cations))...)
    return cations
end

# Converts mol% in oxides to cation apfu.
function f_molesCation(oxides,comp,include_H2O::Bool = true)
    oxide_mol = vector_to_tuple(oxides, comp)
    if include_H2O == false
        oxide_mol = sum(values(oxide_wt)) - get(oxide_wt, :H2O, 0.0) # Make anhydrous
    end

    # Use get to safely access named tuple fields, falling back to 0.0
    get_nt(nt, field) = hasproperty(nt, field) ? getfield(nt, field) : 0.0

    # Cation moles
    FeO = get_nt(oxide_mol, :FeO) - 2 * get_nt(oxide_mol, :O)
    Fe2O3 = get_nt(oxide_mol, :O)
    moles_cation = (
        Si  = get_nt(oxide_mol, :SiO2),
        Ti  = get_nt(oxide_mol, :TiO2),
        Al  = 2 * get_nt(oxide_mol, :Al2O3),
        Mn  = get_nt(oxide_mol, :MnO),
        Fe2 = FeO,
        Fe3 = 2 * Fe2O3,
        Mg  = get_nt(oxide_mol, :MgO),
        Ca  = get_nt(oxide_mol, :CaO),
        Na  = 2 * get_nt(oxide_mol, :Na2O),
        K   = 2 * get_nt(oxide_mol, :K2O),
        H   = 2 * get_nt(oxide_mol, :H2O)
    )
    # Oxygen moles
    oxygens = moles_cation.Si * 2 + moles_cation.Ti * 2 + moles_cation.Al * 3/2 + moles_cation.Mn +
            moles_cation.Fe2 + moles_cation.Fe3 * 3/2 + moles_cation.Mg + moles_cation.Ca +
            moles_cation.Na / 2 + moles_cation.K / 2 + moles_cation.H / 2
    return moles_cation, oxygens
end

# Helper function to create labelled tuple
function vector_to_tuple(oxides, values)
    return (; (Symbol(oxides[i]) => values[i] for i in eachindex(oxides))...)
end

# Function to extract XMg from MAGEMin output
function f_XMg(cations)
    XMg = cations.Mg/(cations.Mg + cations.Fe2)
    return (XMg = XMg)
end

# Function to extract phase vol% from MAGEMin output
function f_vol(out, index)
    vol = out.ph_frac_vol[index]
    return (vol = vol,)
end

# Function to extract anhydrous oxide wt% from MAGEMin output
function f_oxidePercent_anhydrous(out,index)
        # wt% of oxides
        comp = out.SS_vec[index].Comp_wt
        oxides = out.oxides
        oxide_wt = vector_to_tuple(oxides, comp)

        # Remove H2O and normalize to total anhydrous
        total_anhydrous = sum(values(oxide_wt)) - get(oxide_wt, :H2O, 0.0)

        # Create a named tuple with normalized wt% for each oxide
        oxide_wt_percent = (
            (; (Symbol(oxide) => get(oxide_wt, Symbol(oxide), 0.0) / total_anhydrous * 100 for oxide in oxides)...)
        )
    return oxide_wt_percent
end

# --------------------------
# --- Specific functions ---
# --------------------------
# Function to find total pyrope in garnet
function f_pyTOT(endmembers)
    py = endmembers.py
    kho = endmembers.kho
    pyTOT = py + kho
    return (pyTOT = pyTOT)
end

# Function to find Xpa in muscovite
function f_Xpa(cations)
    Xpa = cations.Na./(cations.Na + cations.Ca +cations.K) 
    return (Xpa = Xpa)
end

# Function to find XFe in epidote
function f_XFe(out,index)
    var_names = out.SS_vec[index].siteFractionsNames
    var_values = out.SS_vec[index].siteFractions
    vars = (; (Symbol(name) => value for (name, value) in zip(var_names, var_values))...)
    xFeM1 = vars.xFeM1; xAlM1 = vars.xAlM1
    xFeM3 = vars.xFeM3; xAlM3 = vars.xAlM3        
    Fe_total = xFeM1 + xFeM3; Al_total = xAlM1 + xAlM3
    XFe = Fe_total / (Fe_total + Al_total)
    return (XFe = XFe)
end

# Function to Xjd in CPX
function f_Xjd(out,index)
    # Site fractions + vectors
    var_names = out.SS_vec[index].siteFractionsNames
    var_values = out.SS_vec[index].siteFractions
    vars = (; (Symbol(name) => value for (name, value) in zip(var_names, var_values))...)
    xCaM2 = vars.xCaM2
    xNaM2 = vars.xNaM2
    xAlM1 = vars.xAlM1
    Xjd = xAlM1 / (xNaM2 + xCaM2)
    return (Xjd = Xjd)
end

# Function to find site vectors in amphibole
function f_amph_sites(out,index)
    # Site fractions + vectors
    var_names = out.SS_vec[index].siteFractionsNames
    var_values = out.SS_vec[index].siteFractions
    vars = (; (Symbol(name) => value for (name, value) in zip(var_names, var_values))...)
    xAlT1 = vars.xAlT1
    xNaA = vars.xNaA
    xKA = vars.xKA
    xNaM4 = vars.xNaM4
    Ts = xAlT1 - xNaA - xKA
    Ed = xNaA + xKA
    Gln = xNaM4 
    return (Ts = Ts, Ed = Ed, Gln = Gln)
end

# -----------------------
# --- Query functions ---
# -----------------------

# --- Extra variables function dictionary ---
funcs = Dict{Symbol,NamedTuple}()
funcs[:XMg]        = (fn = f_XMg,   args = [:cations])
funcs[:vol]        = (fn = f_vol,   args = [:out, :index])
funcs[:anhydrous_oxides] = (fn = f_oxidePercent_anhydrous, args = [:out, :index])
funcs[:pyTOT] = (fn = f_pyTOT, args = [:endmembers])
funcs[:Xpa]        = (fn = f_Xpa,   args = [:cations])
funcs[:XFe]        = (fn = f_XFe,   args = [:out, :index])
funcs[:Xjd]        = (fn = f_Xjd,   args = [:out, :index])
funcs[:amp_sites]      = (fn = f_amph_sites, args = [:out, :index])
# ...add more functions as needed

# Function to return the concrete value corresponding to a symbolic argument token.
function resolve_arg_token(tok, env::Dict{Symbol,Any})
    if tok === :out || tok === :index || tok === :endmembers || tok === :cations
        return get(env, tok, nothing)
    else
        return tok
    end
end

# Function to extract information for a given phase from MAGEMin output.
function run_phase(out, phase_name::AbstractString; 
                    phases=phases, funcs=funcs,f_aliases=f_aliases, 
                    f_endmembers=f_endmembers, f_cations=f_cations)

    # Get phase index without MAGEMin output
    phase = phases[phase_name]
    aliases = phase.aliases
    index = f_aliases(out, aliases)
    if index === nothing
        return nothing
    end

    # Get endmember fractions.
    endmembers_out = nothing
    if !isempty(phase.endmembers)
        endmembers_out = f_endmembers(out, index, phase.endmembers)
    end

    # Get cations, using oxygen and H2O correction arguments.
    cations_out = nothing
    if phase.cations !== nothing
        c = phase.cations
        cations_out = f_cations(out, index, c[1], c[2])
    end

    # Create dictionary of environment variables for function evaluation.
    env = Dict{Symbol,Any}(
        :out => out,
        :index => index,
        :endmembers => endmembers_out,
        :cations => cations_out
    )

    # Loop over extra functions for each variable
    var_syms = Symbol.(phase.variables)
    var_keys = Symbol[]
    var_vals = Any[]
    for v in var_syms
        push!(var_keys, v)

        if !haskey(funcs, v)
            push!(var_vals, ErrorException("no function for $(v)"))
            continue
        end

        # Find functions name and arguments
        spec = funcs[v].args
        fn   = funcs[v].fn
        args = [resolve_arg_token(a, env) for a in spec]

        # Run function and store result
        try
            push!(var_vals, fn(args...))
        catch err
            push!(var_vals, err)
        end
    end
    var_results = reduce(merge, map(x -> x isa Tuple ? x[1] : x, var_vals))

    # Merge into results tuple
    final_tuple = merge(
        endmembers_out === nothing ? NamedTuple() : endmembers_out,
        cations_out    === nothing ? NamedTuple() : cations_out,
        var_results)

    return final_tuple
end

# Parent function to run query on MAGEMin output.
function run_query(out, query;
                            phases::Dict{String,Phase}=phases,
                            funcs::Dict{Symbol,NamedTuple}=funcs,
                            run_phase::Function=run_phase)

    # collect unique phase keys
    phase_keys = Set{String}()
    for (p, _) in query
        push!(phase_keys, isa(p, Symbol) ? string(p) : p)
    end

    # run each unique phase once and save its output
    phase_results = Dict{String,Any}()
    for pkey in phase_keys
        try
            phase_results[pkey] = run_phase(out, pkey)
        catch err
            phase_results[pkey] = err
        end
    end

    # extract values in original query order
    results = Vector{Any}(undef, length(query))
    for (i, (p, v)) in enumerate(query)
        pkey = isa(p, Symbol) ? string(p) : p
        vsym = isa(v, Symbol) ? v : Symbol(v)

        pres = get(phase_results, pkey, ErrorException("phase not run: $pkey"))
        if pres isa Exception
            results[i] = pres
            continue
        elseif pres === nothing
            results[i] = 0.0
            continue
        elseif pres isa NamedTuple
            if hasproperty(pres, vsym)
                results[i] = getproperty(pres, vsym)
            else
                results[i] = missing
            end
        else
            # phase returned something unexpected
            results[i] = missing
        end
    end

    return results
end

# Test scripts
# using MAGEMin_C
# include("src/Fn_MAGEMin_variables.jl")
# data    = Initialize_MAGEMin("mp", verbose=-1, solver=0);
# P,T     = 10.0, 650.0
# Xoxides = ["SiO2","Al2O3","CaO","MgO","FeO","K2O","Na2O","TiO2","O","MnO","H2O"];
# X       = [70.999,12.805,0.771,3.978,6.342,2.7895,1.481,0.758,0.72933,0.075,30.0];
# sys_in  = "mol"
# out     = single_point_minimization(P, T, data, X=X, Xoxides=Xoxides, sys_in=sys_in)
# query = [(:g, :XMg), (:g, :Si2), (:melt, :SiO2), (:bi, :Si)]
# data_vector = run_query(out, query)
# g_vector = run_phase(out,"g") # Get phase specific data