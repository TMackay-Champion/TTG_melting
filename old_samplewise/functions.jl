# Load modules
using MAGEMin_C
using CSV
using DataFrames
using LogExpFunctions
using LinearAlgebra

# Load MAGEMin_read module, written by TMC
include("/Users/pi25809/Library/CloudStorage/OneDrive-UniversityofBristol/software/MAGEMin_read/Fn_MAGEMin_read.jl")
using .MAGEMinUtils

# Function to normalize the rows of a dataframe to 100
function normalize_rows!(df::DataFrame)
    # select all numeric columns automatically
    cols = names(df, eltype.(eachcol(df)) .<: Number)
    # DataFrame → Matrix
    M = Matrix(df[:, cols])
    # row sums
    s = sum(M, dims=2)
    # normalize rows (NaNs propagate, zero rows become NaN)
    M .= M ./ s .* 100
    # write back
    df[:, cols] = M
    return df
end

# Function to create model grid and output as CSV
function grid3D(T,P,XH2O,composition,db,query,csv_path,D_values, mafic_trace)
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
    Q = length(query) + length(D_values)
    Tcol    = Vector{eltype(T)}(undef, N)
    Pcol    = Vector{eltype(P)}(undef, N)
    Xcol    = Vector{eltype(XH2O)}(undef, N)
    grid       = Matrix{Float64}(undef, N, Q)

    # Calculate grid
    row = 0
    for H2Omol in Xuniq

        # Create bulk composition
        ox, mol = renormalize_bulk(composition, H2Omol)

        # Run in parallel
        M = multi_point_minimization(Pvec,Tvec, data, X=mol, Xoxides=ox, sys_in="mol",name_solvus=true,progressbar=false);

        # Assign to grid
        for i in 1:Ntp
            row += 1
            Tcol[row] = Tvec[i]
            Pcol[row] = Pvec[i]
            Xcol[row] = H2Omol
            d = run_query(M[i],query)
            if any(x -> !(x isa AbstractFloat), d) # Helps with troubleshooting
                println(d)
            end
            grid[row,1:length(query)] = d

            # Find trace element concentrations
            target_index = findfirst(==((:melt, :wt)), query)
            F = d[target_index]
            Cl_results = map(keys(D_values)) do element
                batch_Cl(mafic_trace[element], F, D_values[element])
                end
            grid[row, (length(query) + 1):end] = collect(Cl_results)

            #Print to check
            if i == 1 && H2Omol == Xuniq[1]
                println("Data (run 1):", grid[row,:])
            end
            
        end
    end
    Finalize_MAGEMin(data)

    # Build DataFrame
    df = DataFrame(T=Tcol, P=Pcol, XH2O=Xcol)
    names = [string(a, "_", b) for (a, b) in query]
    trace_names = [string(k) for k in keys(D_values)]
    all_names = vcat(names, trace_names)
    for j in 1:Q
        colname = names === nothing ? "grid$(j)" : all_names[j]
        df[!, colname] = grid[:,j]
    end
    sort!(df, [:T, :P, :XH2O])
    CSV.write(csv_path, df)
    return df
end

# Function to re-calculate bulk composition with new H2Owt%.
function renormalize_bulk(bulk::NamedTuple, newH2O::Real)
    ox  = bulk.oxides
    mol  = copy(bulk.mol)
    idx = findfirst(==( "H2O" ), ox)  # locate H2O index

    # old non-H2O part
    others = setdiff(1:length(mol), [idx])
    sum_others = sum(mol[others])

    # rescale others to (100 - newH2O)
    scale = (100.0 - newH2O) / sum_others
    mol[others] .= mol[others] .* scale
    mol[idx] = newH2O
    mol = Vector{Float64}(mol)
    return ox, mol
end

# Corrects model for minimal saturation with H2O
function calculate_H2O_molpct(df,TARGET,filename)

    # If your column names differ, rename them here:
    rename!(df, Dict("melt_vol" => "melt_volpct", "H2O_mol" => "H2O_molpct_rock"))

    # Ensure numeric (CSV.read usually does this, but just in case)
    for c in (:T, :P, :XH2O, :melt_volpct, :H2O_molpct_rock)
        df[!, c] = Float64.(df[!, c])
    end

    # ============================================================
    # STEP 1: Extract solidus points
    # Definition used here:
    #   For each (P, XH2O), choose the *lowest T* where melt_volpct > 0
    # ============================================================
    df_melt = filter(:melt_volpct => >(0.0), df)

    sort!(df_melt, [:P, :XH2O, :T])

    solidus_sub = combine(groupby(df, [:P, :XH2O])) do g
        # g is sorted by T ascending within each (P, XH2O)
        melt = g.melt_volpct

        # index of first suprasolidus point
        i = findfirst(x -> x > 0, melt)

        if i === nothing
            # never melts in this column; choose highest T available (still subsolidus)
            g[end, [:T, :P, :XH2O, :melt_volpct, :H2O_molpct_rock]]
        elseif i == 1
            # already melting at the lowest T in the group; no subsolidus point exists
            DataFrame(T=missing, P=g.P[1], XH2O=g.XH2O[1],
                    melt_volpct=missing, H2O_molpct_rock=missing)
        else
            # the point immediately below onset
            g[i-1, [:T, :P, :XH2O, :melt_volpct, :H2O_molpct_rock]]
        end
    end

    # ============================================================
    # STEP 2: For each (T, P), find XH2O such that H2O_molpct_rock > 0.01
    # ============================================================
    minSat = combine(groupby(solidus_sub, :P)) do subdf
        # findfirst returns the index of the first row matching the condition
        idx = findfirst(x -> x > TARGET, subdf.H2O_molpct_rock)
        
        # Return the XH2O value at that index, or missing if not found
        return (
            XH2O_min = isnothing(idx) ? missing : subdf.XH2O[idx],
            T_min    = isnothing(idx) ? missing : subdf.T[idx]
        )

    end
    CSV.write("solidus_info/$(filename)", minSat)

    # ============================================================
    # STEP 3: Remove areas of P-T-XH2O for which XH2O > XH2O_min
    # ============================================================

    # 1. Join RESULTS with your target values summary
    df_merged = leftjoin(df, minSat, on = :P)

    # 2. Identify target columns (all except T, P, XH2O, and the threshold column)
    cols_to_update = setdiff(names(df), ["T", "P", "XH2O"])

    # 3. Create a boolean mask for rows where XH2O exceeds the target
    # Use coalesce to handle potential missing thresholds
    mask = coalesce.(df_merged.XH2O .> df_merged.XH2O_min, false)

    # 4. Apply the update only to selected columns
    for col in cols_to_update
        # Ensure column is a float type to support NaN
        if eltype(df_merged[!, col]) <: AbstractFloat
            df_merged[!, col] = ifelse.(mask, NaN, df_merged[!, col])
        end
    end

    # 5. Remove the temporary threshold column
    select!(df_merged, Not(:XH2O_min))
    CSV.write("minimally_saturated/$(filename)", df_merged)
    return df_merged
end

function log_likelihood_rows(pred_matrix, obs, sigma)
    # Expect obs to be positive and in the same units as model (we will normalize to proportions)
    if !(sum(obs) > 0)
        throw(ArgumentError("obs must have positive sum"))
    end
    obs_prop = obs./ sum(obs)                  # normalize once, outside loop
    sigma_prop = sigma ./ sum(obs)
    nmodels = size(pred_matrix, 1)
    likelihoods = Vector{Float64}(undef, nmodels)
    printed = false

    for (i, row) in enumerate(eachrow(pred_matrix))
        m = collect(row)                        # ensure a Vector (safe if you need to modify)
        if any(m .<= 0)
            likelihoods[i] = -Inf               # model has non-positive component(s) → impossible in log-space
            continue
        end

        # normalize to proportions
        m_prop = m ./ sum(m)

        # print first normalized pair (if desired)
        if !printed
            println(m_prop)
            println(obs_prop)
            println(sigma_prop)
            printed = true
        end

        # choose ILR vs Gaussian based on sum being ~1.0 (proportions)
        if isapprox(sum(m_prop), 1.0; atol = 1e-8)
            likelihoods[i] = ilr_log_likelihood(obs_prop, m_prop, sigma_prop)
        else
            likelihoods[i] = gaussian_loglike(obs_prop, m_prop, sigma_prop)
        end
    end

    return likelihoods
end

# Gaussian log-likelihood function
function gaussian_loglike(
    d_true::AbstractVector{<:Real},
    d_pred::AbstractVector{<:Real},
    σ::AbstractVector{<:Real})
    """
    Compute the log-likelihood of a Gaussian model given the true values, predicted values, and uncertainties. 
    Parameters:
    - `d_true`: Vector of true values.
    - `d_pred`: Vector of predicted values.
    - `σ`: Vector of uncertainties (standard deviations).
    Returns:
    - Log-likelihood value.
    """

    # Check dimensions
    @assert length(d_true) == length(d_pred) == length(σ) "Vectors must be same length"
    
    # Compute the log-likelihood
    if any(d_pred .== 0) 
        log_likelihood = -Inf
    else
        log_likelihood = sum(logpdf.(Normal.(d_pred, σ), d_true))
    end
    return log_likelihood
end

# Normalize the posterior
function normalize_logposterior(loglike)
    lse = logsumexp(loglike)
    log_posterior = loglike .- lse
    posterior = exp.(log_posterior)
    return posterior
end

# Run Bayes grid-search
function runBayes(df,cols,obs,obs_sigma,trace_obs, trace_model, include_trace, filename;verbose=false)
    
    # Convert model dataframe to matrix
    M = Matrix(df[:,cols])
    Nmodels, _ = size(M)

    # Calculate log-likelihoods and posteriors
    loglike = log_likelihood_rows(M, obs, obs_sigma)
    like = loglike
    if include_trace == 1
        like_trace = calc_trace_ll(trace_obs, trace_model; rsd=0.1)
        like = like + like_trace
    end
    post = normalize_logposterior(like)
    s = sum(post)
    @assert isapprox(s, 1.0; atol=1e-12) "posterior must sum to 1. Got $(s)"

    # 1-D marginalize over T, P, and XH2O
    # Here `post[i]` is already the posterior probability of model i.
    # Marginalization = summing posterior probabilities over models
    # that share the same parameter value(s).

    # Dictionaries for 1D posteriors
    T_vals = unique(df.T) |> sort; p_T = Dict(v => 0.0 for v in T_vals)
    P_vals = unique(df.P) |> sort; p_P = Dict(v => 0.0 for v in P_vals)
    X_vals = unique(df.XH2O) |> sort; p_X = Dict(v => 0.0 for v in X_vals)

    # Loop over all models and sum posterior probabilities
    # into the corresponding marginal bins
    for i in 1:Nmodels
        p_T[df.T[i]]    += post[i]
        p_P[df.P[i]]    += post[i]
        p_X[df.XH2O[i]] += post[i]
    end
    # Convert dictionaries into vectors aligned with the sorted grids
    pT_vec = [p_T[v] for v in T_vals]
    pP_vec = [p_P[v] for v in P_vals]
    pX_vec = [p_X[v] for v in X_vals]

    # 2D marginalization
    p_TP = zeros(length(T_vals), length(P_vals))
    p_TX = zeros(length(T_vals), length(X_vals))
    p_PX = zeros(length(P_vals), length(X_vals))

    # Maps from parameter values to array indices
    T_idx = Dict(v => i for (i,v) in enumerate(T_vals))
    P_idx = Dict(v => i for (i,v) in enumerate(P_vals))
    X_idx = Dict(v => i for (i,v) in enumerate(X_vals))

    # Loop again over models and accumulate posterior probability
    # into the appropriate 2D joint bins
    for i in 1:Nmodels
        t = T_idx[df.T[i]]
        p = P_idx[df.P[i]]
        x = X_idx[df.XH2O[i]]

        p_TP[t, p] += post[i]
        p_TX[t, x] += post[i]
        p_PX[p, x] += post[i]
    end

    # Save posterior table
    df_post = copy(df)
    df_post[!, :posterior] = post
    CSV.write("posterior/posterior_sample$(filename).csv", df_post)

    # Plot
    fig = Figure(size = (1100, 1500))
    ε = 1e-16
    p_TP[abs.(p_TP) .< ε] .= NaN
    p_TX[abs.(p_TX) .< ε] .= NaN
    p_PX[abs.(p_PX) .< ε] .= NaN

    ax1 = Axis(fig[1,1], xlabel="T", ylabel="p(T)", title="p(T)")
    lines!(ax1, T_vals, pT_vec)

    ax2 = Axis(fig[1,2], xlabel="P", ylabel="p(P)", title="p(P)")
    lines!(ax2, P_vals, pP_vec)

    ax3 = Axis(fig[2,1], xlabel="XH2O", ylabel="p(XH2O)", title="p(XH2O)")
    lines!(ax3, X_vals, pX_vec)

    ax4 = Axis(fig[2,2], xlabel="T", ylabel="P", title="p(T,P)")
    heatmap!(ax4, T_vals, P_vals, p_TP)
    
    ax5 = Axis(fig[3,1], xlabel="XH2O", ylabel="T", title="p(T,X)")
    heatmap!(ax5, X_vals, T_vals, p_TX')

    ax6 = Axis(fig[3,2], xlabel="XH2O", ylabel="P", title="p(P,X)")
    heatmap!(ax6, X_vals, P_vals, p_PX')

    save("posterior/posterior_sample$(filename).png", fig)
end

# Generates an orthonormal Helmert basis for ILR.
function ilr_basis(D)
    V = zeros(D, D-1)
    for j in 1:D-1
        V[1:j, j] .= 1.0 / sqrt(j * (j + 1))
        V[j+1, j] = -j / sqrt(j * (j + 1))
    end
    return V
end

# Performs the ILR transformation using a provided basis V.
function ilr_transform(x, V)
    # Project the log of the composition onto the basis
    return V' * log.(x)
end

# Calculates log-likelihood in ILR space with uncertainty propagation.
function ilr_log_likelihood(data, model, uncertainty)
    # 1. Basic checks & handling zeros
    if any(model .<= 0) || any(data .<= 0)
        return -Inf 
    end

    D = length(data)
    V = ilr_basis(D)
    
    # 2. Transform (Work in proportions for stability)
    z_data  = V' * log.(data)
    z_model = V' * log.(model)
    
    # 3. Propagate Uncertainty (The Delta Method)
    # We use x_data (proportions) for the Jacobian
    J = V' * diagm(1.0 ./ data)
    
    # Uncertainty
    Σx = diagm(uncertainty .^ 2)
    Σz = J * Σx * J'

    # 4. Correct Multivariate Likelihood
    # Symmetric helps ensure numerical positive-definiteness for MvNormal
    try
        dist = MvNormal(z_model, Symmetric(Σz + 1e-9*I))
        return logpdf(dist, z_data)
    catch
        return -Inf
    end
end

# Calculate TTG concentation of element using bulk melting model
function batch_Cl(C0, F, D)
    if F <= 0
        return 0.0
    end
    return C0 / (F + D * (1 - F))
end


"""
    calc_trace_ll(obs, model_mat; rsd=0.1)

Computes the log-likelihood for a matrix of model predictions against 
an observed vector using a Log-Normal distribution.

- `obs`: Vector (N elements)
- `model_mat`: Matrix (M rows/steps x N elements)
"""
function calc_trace_ll(obs, model_mat; rsd=0.1)
    # 1. Convert 10% RSD to log-space standard deviation
    # This is roughly 0.0995 for a 10% RSD
    σ_log = sqrt(log(1 + rsd^2))
    
    # 2. Get dimensions
    n_rows, n_cols = size(model_mat)
    ll_results = zeros(n_rows)

    # 3. Pre-calculate log of observed data
    log_obs = log.(obs)

    for i in 1:n_rows
        model_row = model_mat[i, :]
        
        # Safety check: if any model value is 0 or negative, likelihood is -Inf
        if any(model_row .<= 0)
            ll_results[i] = -Inf
            continue
        end

        # Calculate log-residuals (Log-Normal approach)
        residuals = log_obs .- log.(model_row)
        
        # Gaussian log-pdf formula
        # sum(-0.5 * (resid/sigma)^2 - log(sigma * sqrt(2π)))
        ll_results[i] = sum(-0.5 .* (residuals ./ σ_log).^2 .- log(σ_log * sqrt(2π)))
    end

    return ll_results
end


"""
    correct_apatite!(df::DataFrame; factor=1.31)

Corrects the CaO content in a DataFrame by subtracting the CaO hosted in apatite 
based on P2O5 concentration, then removes the P2O5 column.
"""
function correct_apatite!(df::DataFrame; factor=1.31)
    # 1. Stoichiometric subtraction: CaO_corrected = CaO_total - (1.31 * P2O5)
    # Use .-= for in-place broadcasted subtraction
    normalize_rows!(df)
    df.CaO .-= (df.P2O5 .* factor)
    
    # 2. Safety check: Ensure CaO doesn't go negative (common in high-P/low-Ca granites)
    df.CaO .= max.(df.CaO, 0.0)
    
    # 3. Drop the P2O5 column from the DataFrame
    select!(df, Not(:P2O5))
    normalize_rows!(df)
    
    return df
end
