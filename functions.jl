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
        M = multi_point_minimization(Pvec,Tvec, data, X=wt, Xoxides=ox, sys_in="mol",progressbar=false);

        # Assign to grid
        for i in 1:Ntp
            row += 1
            Tcol[row] = Tvec[i]
            Pcol[row] = Pvec[i]
            Xcol[row] = H2Owt
            d = run_query(M[i],query)
            if i == 1 && H2Owt == Xuniq[1]
                println("Data (run 1):", d)
            end
            if any(x -> !(x isa AbstractFloat), d) # Helps with troubleshooting
                println(d)
            end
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

# Compute log-likelihood over predicted matrix
function log_likelihood_rows(pred_matrix, obs, sigma)
    Nmodels, _ = size(pred_matrix)
    likelihoods = zeros(Nmodels)
    for i = 1:Nmodels
        m = pred_matrix[i, :]
        if sum(m) == 100
            likelihoods[i] = ilr_log_likelihood(obs, m, sigma)
        else
            likelihoods[i] = gaussian_loglike(obs, m, sigma)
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
function runBayes(df,cols,col_names,obs,obs_sigma,filename;verbose=false)
    
    # Select columns of interest and remove NaNs
    melt_cols = names(df)[cols]
    @assert melt_cols == col_names "Wrong columns" 
    if verbose;
        println("Using melt columns: ", melt_cols)
    end
    M_all = Matrix(df[:, melt_cols])
    M_all .= ifelse.(isfinite.(M_all), M_all, 0.0)
    # Make sure it sums to 100
    #s = sum(M_all, dims=2)
    #valid = s .!= 0.0
    #M_all[vec(valid), :] .= M_all[vec(valid), :] ./ s[vec(valid)] .* 100.0
    M = Matrix(M_all)
    Nmodels, _ = size(M)

    # Calculate log-likelihoods and posteriors
    loglike = log_likelihood_rows(M, obs, obs_sigma)
    post = normalize_logposterior(loglike)
    @assert isapprox(sum(post), 1.0; atol=1e-12) "posterior must sum to 1 (within atol)"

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
    CSV.write("posterior/posterior_model$(filename).csv", df_post)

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

    save("posterior/posterior_model$(filename).png", fig)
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
    if any(model .== 0)
        return -Inf
    end
    @assert isapprox(sum(data), 100, atol=1e-8) "Data must sum to 100, got $(sum(data))"
    @assert isapprox(sum(model), 100, atol=1e-8) "Model must sum to 100, got $(sum(model))"
    D = length(data)
    V = ilr_basis(D)
    
    # 1. Transform data and model using the same basis
    z_data  = ilr_transform(data, V)
    z_model = ilr_transform(model, V)
    
    # 2. Propagate independent uncertainties (sigma) to ILR space
    # Jacobian of ILR transform
    J = V' * diagm(1 ./ data)

    # Covariance propagation
    Σx = diagm(uncertainty.^2)
    Σz = J * Σx * J'

    # ILR-space uncertainties
    sigma_z = sqrt.(diag(Σz))

    # 3. Compute Gaussian Log-Likelihood
    # sum(logpdf(Normal(μ, σ), x))
    dist = Normal.(z_model, sigma_z)
    return sum(logpdf.(dist, z_data))
end