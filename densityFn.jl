# Plot heatmaps
# Load MAGEMin_read module, written by TMC
include("/Users/pi25809/Library/CloudStorage/OneDrive-UniversityofBristol/software/MAGEMin_read/Fn_MAGEMin_read.jl")
using .MAGEMinUtils

function plot_densities(T_range, P_range, data, samples, grad1, grad2; filename = "densityHeatmap.pdf", density_limit = nothing)

    # Coordinates: convert kbar to GPa
    T = T_range
    P = P_range ./ 10

    # Check array dimensions
    expected_size = (length(P), length(T))

    for (name, values) in pairs(data)
        size(values) == expected_size || throw(DimensionMismatch("Incorrect dimensions for $name"))
    end

    # Figure and axes
    fig = Figure(size = (1400, 1200))

    axA = create_PT_axis(fig[1,1], T, P, "A")
    axB = create_PT_axis(fig[1,3], T, P, "B")
    axC = create_PT_axis(fig[2,1], T, P, "C")
    axD = create_PT_axis(fig[2,3], T, P, "D")


    # --------------------------------------------------
    # A: Bulk system density contrast
    # --------------------------------------------------

    hmA = plot_density_contrast!(axA, T, P, data.density_contrast_sys; density_limit = density_limit)

    if !isnothing(hmA)
        Colorbar(fig[1,2], hmA; label = "ρ(System) − ρ(Mantle) (kg/m³)")
    end


    # --------------------------------------------------
    # B: Restite density contrast
    # --------------------------------------------------

    hmB = plot_density_contrast!(axB, T, P, data.density_contrast_restite; density_limit = density_limit)

    if !isnothing(hmB)
        Colorbar(fig[1,4], hmB; label = "ρ(Restite) − ρ(Mantle) (kg/m³)")
    end

    # Mineral abundance contours
    elementsB, labelsB = add_mineral_contours!(axB, T, P, data)

    push!(elementsB, LineElement(color = :black, linewidth = 2))
    push!(labelsB, "Neutral buoyancy")

    push!(elementsB, LineElement(color = :teal, linestyle = :dash, linewidth = 3))
    push!(labelsB, "Continent stability field")

    axislegend(axB, elementsB, labelsB; position = :lt)


    # --------------------------------------------------
    # C: Melt composition
    # --------------------------------------------------

    # Na2O heatmap
    if any(isfinite, data.Na2Omelt)
        hmC = heatmap!(axC, T, P, data.Na2Omelt'; colormap = :magma)
        Colorbar(fig[2,2], hmC; label = "Na₂O wt% (melt)")
    end

    # Initialise legend
    elementsC = Any[]
    labelsC = String[]

    # Melt composition contours
    composition_contours = (
        (data.KNa_melt, :black, :solid, "K₂O/Na₂O (melt)", get_contour_levels(data.KNa_melt; nlevels = 10)),
        (data.SiO2melt, :white, :dash, "SiO₂ wt% (melt)", [50, 55, 60, 64, 70, 75, 80])
    )

    for (values, color, style, label, levels) in composition_contours

        isnothing(levels) && continue

        # Only retain contour levels within the calculated range
        valid = filter(isfinite, values)
        isempty(valid) && continue

        lower, upper = extrema(valid)
        levels = filter(x -> lower < x < upper, levels)
        isempty(levels) && continue

        contour!(axC, T, P, values'; color = color, linestyle = style, labels = true, levels = levels, labelsize = 12, linewidth = 1.8)

        push!(elementsC, LineElement(color = color, linestyle = style, linewidth = 1.8))
        push!(labelsC, label)
    end

    # Physical stability field legend
    push!(elementsC, LineElement(color = :teal, linestyle = :dash, linewidth = 3))
    push!(labelsC, "Outline (D)")

    axislegend(axC, elementsC, labelsC; position = :lt, backgroundcolor = :gray80)


    # --------------------------------------------------
    # D: Physical and compositional stability fields
    # --------------------------------------------------

    # Physical stability field
    heatmap!(axD, T, P, data.physical_mask'; colormap = [:blue, :blue], colorrange = (0, 1), nan_color = :transparent, alpha = 0.5)

    # TTG compositional field
    heatmap!(axD, T, P, data.TTG_mask'; colormap = [:yellow, :yellow], colorrange = (0, 1), nan_color = :transparent, alpha = 0.5)

    # Melt volume fraction contours
    contour!(axD, T, P, data.meltVol'; levels = [0.01; collect(0.1:0.1:0.9); 0.99; 0.9999], color = :gray, labels = true, labelsize = 12, linewidth = 1.8)
    
    # Legend
    elementsD = [
        PolyElement(color = :blue, alpha = 0.5),
        PolyElement(color = :yellow, alpha = 0.5),
        LineElement(color = :gray, linewidth = 1.8)
    ]

    labelsD = [
        "Conditions for stable continental crust",
        "TTG compositional field",
        "Melt volume fraction"
    ]

    axislegend(axD, elementsD, labelsD; position = :lt)


    # --------------------------------------------------
    # Shared overlays
    # --------------------------------------------------

    # Physical stability field outline
    for ax in (axA, axB, axC)
        add_mask_outline!(ax, T, P, data.physical_mask)
    end

    # Geotherms, experimental regions and sample P-T points
    for ax in (axA, axB, axC, axD)
        add_geotherms!(ax, P, grad1, grad2)
        add_regions!(ax, samples)
    end


    # --------------------------------------------------
    # Panel A legend
    # --------------------------------------------------

    elementsA = [
        LineElement(color = :black, linewidth = 2),
        LineElement(color = :teal, linestyle = :dash, linewidth = 3),
        LineElement(color = :blue, linewidth = 2),
        LineElement(color = :red, linewidth = 2),
        LineElement(color = :red, linestyle = :dash, linewidth = 3),
        LineElement(color = :green, linestyle = :dash, linewidth = 3)
    ]

    labelsA = [
        "Neutral buoyancy",
        "Outline (D)",
        "$(grad1) °C GPa⁻¹",
        "$(grad2) °C GPa⁻¹",
        "Palin et al. source conditions",
        "Moyen & Stevens source conditions"
    ]

    axislegend(axA, elementsA, labelsA; position = :lt)

    # --------------------------------------------------
    # Buoyancy legends for panels A and B
    # --------------------------------------------------

    # Extract representative colours from the density colormap
    cmap = Makie.to_colormap(:balance)

    dense_swatch = PolyElement(color = cmap[Int(round(0.75 * length(cmap)))], strokecolor = :transparent)
    light_swatch = PolyElement(color = cmap[Int(round(0.25 * length(cmap)))], strokecolor = :transparent)

    # Panel A: Bulk system buoyancy
    axislegend(axA,
        [dense_swatch, light_swatch],
        ["Negative buoyancy: source sinks", "Positive buoyancy: source stable"];
        position = :cb, orientation = :horizontal, framevisible = true, backgroundcolor = :white, labelsize = 11)

    # Panel B: Restite buoyancy
    axislegend(axB,
        [dense_swatch, light_swatch],
        ["Negative buoyancy: restite sinks", "Positive buoyancy: restite retained"];
        position = :cb, orientation = :horizontal, framevisible = true, backgroundcolor = :white, labelsize = 11)


    # --------------------------------------------------
    # Save and display
    # --------------------------------------------------

    mkpath("RESULTS")
    save(joinpath("RESULTS", filename), fig)
    display(fig)

    return fig
end


# Compiles plotting data for use in plotting functions
function get_plotting_data(ρ_mantle, ρ_sys, ρ_restite, physical_mask,
                           TTG_mask, meltComps, oxide_list, meltVol,
                           g_wt, amp_wt)

    # Density contrasts
    density_contrast_sys = ρ_sys .- ρ_mantle
    density_contrast_restite = ρ_restite .- ρ_mantle

    # Extract melt compositions
    SiO2 = meltComps[:,:,findfirst(==("SiO2"), oxide_list)]
    Na2O = meltComps[:,:,findfirst(==("Na2O"), oxide_list)]
    K2O  = meltComps[:,:,findfirst(==("K2O"), oxide_list)]

    # Calculate K2O/Na2O, masking undefined ratios
    KNa_ratio = ifelse.(Na2O .> 0.0, K2O ./ Na2O, NaN)

    # Return labelled plotting data
    return (
        density_contrast_sys = density_contrast_sys,
        density_contrast_restite = density_contrast_restite,
        SiO2melt = SiO2,
        Na2Omelt = Na2O,
        KNa_melt = KNa_ratio,
        g_wt = g_wt,
        amp_wt = amp_wt,
        meltVol = meltVol,
        physical_mask = physical_mask,
        TTG_mask = TTG_mask,
        combined_mask = physical_mask .* TTG_mask
    )
end


# Provides a mask for physical stability
function get_physical_mask(F, ρ_sys, ρ_restite, ρ_mantle; critical_melt = 0.1, max_melt = 0.6)

    # Reject invalid model outputs
    all(isfinite, (F, ρ_sys, ρ_restite, ρ_mantle)) || return NaN
    all(>(0.0), (ρ_sys, ρ_restite, ρ_mantle)) || return NaN

    # Physical criteria
    valid_melt = 0.0 < F <= max_melt
    valid_restite = ρ_restite > ρ_mantle
    valid_system = (ρ_sys < ρ_mantle) && (F > critical_melt)

    return (valid_melt && valid_restite && valid_system) ? 1.0 : NaN
end

# Thermal accessibility mask using minimum geothermal gradient
function get_thermal_mask(T, P, grad_min)
    return T >= grad_min * (P / 10) ? 1.0 : NaN
end

# Provides a mask for TTG compositional criteria
function get_TTG_mask(meltComps;
                      ox_list = ["SiO2", "Na2O", "K2O"],
                      SiO2_min = 64.0,
                      Na2O_min = 4.0,
                      KNa_max = 0.8)

    # Extract oxide concentrations
    SiO2 = meltComps[findfirst(==("SiO2"), ox_list)]
    Na2O = meltComps[findfirst(==("Na2O"), ox_list)]
    K2O  = meltComps[findfirst(==("K2O"),  ox_list)]

    # Reject invalid model outputs
    if !all(isfinite, (SiO2, Na2O, K2O))
        return NaN
    end

    # Check compositional units
    if 0.0 < SiO2 <= 1.0
        throw(ArgumentError("Melt composition must be in wt%, not mass fractions."))
    end

    # Check physically valid concentrations
    if any(x -> x < 0.0 || x > 100.0, (SiO2, Na2O, K2O))
        throw(ArgumentError("Oxide concentrations must be between 0 and 100 wt%."))
    end

    # Check TTG compositional criteria
    valid_TTG = (SiO2 > SiO2_min) &&
            (Na2O > Na2O_min) &&
            (K2O / Na2O < KNa_max)

    return valid_TTG ? 1.0 : NaN

end


# Contour level generation for plotting
function get_contour_levels(data; nlevels = 7, positive_only = false)

    valid = filter(isfinite, data)

    if positive_only
        valid = filter(>(0.0), valid)
    end

    isempty(valid) && return nothing

    lower = positive_only ? 0.0 : minimum(valid)
    upper = maximum(valid)

    lower >= upper && return nothing

    return range(lower, upper, length = nlevels)
end


# Read sample P-T estimates
function get_sample_data(; filename = "RESULTS/model_summaries.csv")

    df = CSV.read(filename, DataFrame)
    df = df[df.Accepted, :]

    return (
        sample_numbers = df.Sample,
        T_med = df.T_q2,
        T_q1 = df.T_q1,
        T_q3 = df.T_q3,
        P_med = df.P_q2 ./ 10,
        P_q1 = df.P_q1 ./ 10,
        P_q3 = df.P_q3 ./ 10
    )
end


# Add experimental regions and sample P-T estimates
function add_regions!(ax, samples)

    regions = [
        (800, 950, 1.0, 1.8, :red, "Palin et al. source conditions"),
        (850, 1100, 1.0, 2.5, :green, "Moyen & Stevens source conditions")
    ]

    # Experimental regions
    for (Tmin, Tmax, Pmin, Pmax, color, label) in regions
        Ta = [Tmin, Tmin, Tmax, Tmax]
        Pa = [Pmin, Pmax, Pmax, Pmin]

        poly!(ax, Ta, Pa; color = :transparent, strokecolor = color, strokewidth = 3, linestyle = :dash)
    end

    # Sample P-T estimates
    rangebars!(ax, samples.T_med, samples.P_q1, samples.P_q3; color = (:black, 0.4))
    rangebars!(ax, samples.P_med, samples.T_q1, samples.T_q3; direction = :x, color = (:black, 0.4))
    scatter!(ax, samples.T_med, samples.P_med; color = :black, markersize = 12)
    text!(ax, samples.T_med, samples.P_med; text = string.(samples.sample_numbers), color = :white, fontsize = 10, offset = (4, 4))
end

# Create standard P-T axis
function create_PT_axis(position, T, P, title)

    ax = Axis(position; xlabel = "Temperature (°C)", ylabel = "Pressure (GPa)", title = title, titlealign = :left, titlesize = 20)

    xlims!(ax, extrema(T)...)
    ylims!(ax, extrema(P)...)

    return ax
end


# Add geotherms
function add_geotherms!(ax, P, grad1, grad2)

    for (grad, color) in ((grad1, :blue), (grad2, :red))
        lines!(ax, grad .* P, P; color = color, linewidth = 2)
    end
end


# Add physical stability field outline
function add_mask_outline!(ax, T, P, mask)

    valid = Float64.(isfinite.(mask))

    # Skip if all points are accepted or rejected
    minimum(valid) == maximum(valid) && return nothing

    return contour!(ax, T, P, valid'; color = :teal, linestyle = :dash, linewidth = 3, levels = [0.5])
end


# Plot density contrast and neutral buoyancy contour
function plot_density_contrast!(ax, T, P, density_contrast; density_limit = nothing)

    valid = filter(isfinite, density_contrast)

    isempty(valid) && return nothing

    max_abs = isnothing(density_limit) ? maximum(abs, valid) : density_limit
    max_abs = max(max_abs, 1.0)

    hm = heatmap!(ax, T, P, density_contrast'; colormap = :balance, colorrange = (-max_abs, max_abs))

    # Neutral buoyancy contour
    if minimum(valid) < 0.0 < maximum(valid)
        contour!(ax, T, P, density_contrast'; color = :black, linewidth = 2, levels = [0.0])
    end

    return hm
end


# Add mineral abundance contours and corresponding legend elements
function add_mineral_contours!(ax, T, P, data)

    elements = Any[]
    labels = String[]

    minerals = (
        (data.g_wt, :orange, "Garnet (wt%)"),
        (data.amp_wt, :green, "Amphibole (wt%)")
    )

    for (abundance, color, label) in minerals

        levels = get_contour_levels(abundance; positive_only = true)

        isnothing(levels) && continue

        contour!(ax, T, P, abundance'; color = color, labels = true, levels = levels, labelsize = 12, linewidth = 1.8)

        push!(elements, LineElement(color = color, linewidth = 1.8))
        push!(labels, label)
    end

    return elements, labels
end


# Save plotting data to CSV
function save_plotting_data(T_range, P_range, plotting_data; filename = "plotting_data.csv")

    nP = length(P_range)
    nT = length(T_range)

    # Flatten coordinates in Julia's column-major order
    df = DataFrame(
        P_kbar = repeat(P_range, outer = nT),
        T_C = repeat(T_range, inner = nP)
    )

    # Add all labelled plotting arrays
    for (name, values) in pairs(plotting_data)
        size(values) == (nP, nT) || throw(DimensionMismatch("Incorrect dimensions for $name"))
        df[!, name] = vec(values)
    end

    # Save CSV
    mkpath("RESULTS")
    filepath = joinpath("RESULTS", filename)
    CSV.write(filepath, df)

    println("Plotting data saved to $filepath")

    return filepath
end


# Run thermodynamic density calculations
function run_models(ρ_mantle, T_range, P_range, X, Xoxides, sys, grad1, grad2, db; filename = "densityHeatmap.pdf")

    # Grid dimensions: pressure × temperature
    nP = length(P_range)
    nT = length(T_range)
    dims = (nP, nT)

    @assert size(ρ_mantle) == dims "Incorrect mantle density dimensions"

    # Melt composition queries
    ox_list = ["SiO2", "Na2O", "K2O"]
    query_melt = [(:melt, Symbol(ox)) for ox in ox_list]

    # Initialise arrays
    ρ_restite = fill(NaN, dims)
    ρ_sys = fill(NaN, dims)
    meltVol = fill(NaN, dims)
    g_wt = fill(NaN, dims)
    amp_wt = fill(NaN, dims)

    meltComps = fill(NaN, nP, nT, length(ox_list))

    physical_mask = fill(NaN, dims)
    TTG_mask = fill(NaN, dims)
    thermal_mask = fill(NaN, dims)
    grad_min = min(grad1, grad2)

    # Initialise MAGEMin
    data = Initialize_MAGEMin(db, verbose = false)

    # Progress tracking
    total = nP * nT
    count = 0
    start_time = time()
    label = splitext(basename(filename))[1]

    try

        for i in eachindex(P_range), j in eachindex(T_range)

            # Equilibrium calculation
            out = single_point_minimization(P_range[i], T_range[j], data; X = X, Xoxides = Xoxides, sys_in = sys)

            # Densities and melt volume fraction
            ρ_sys[i,j] = out.rho
            ρ_restite[i,j] = out.frac_S_wt > 0.0 ? out.rho_S : NaN
            meltVol[i,j] = out.frac_M_vol

            # Mineral abundances in wt%
            g_wt[i,j] = 100 * MAGEMinUtils.run_query(out, [(:g, :wt)])
            amp_wt[i,j] = 100 * MAGEMinUtils.run_query(out, [(:amp, :wt)])

            # Physical stability mask
            physical_mask[i,j] = get_physical_mask(meltVol[i,j], ρ_sys[i,j], ρ_restite[i,j], ρ_mantle[i,j])
            # Thermal accessibility mask
            thermal_mask[i,j] = get_thermal_mask(T_range[j], P_range[i], grad_min)

            # Melt composition and TTG compositional mask
            if out.frac_M_wt > 0.0
                meltComps[i,j,:] = MAGEMinUtils.run_query(out, query_melt)
                TTG_mask[i,j] = get_TTG_mask(meltComps[i,j,:]; ox_list = ox_list)
            end

            # Print progress
            count += 1
            progress = round(100 * count / total; digits = 1)
            elapsed = time() - start_time
            remaining = elapsed / count * (total - count)

            print("\r$label: $count/$total ($progress%)")
            flush(stdout)

        end

    finally
        Finalize_MAGEMin(data)
        println()
    end

    # Compile labelled plotting arrays
    combined_mask = physical_mask .* thermal_mask
    plotting_data = get_plotting_data(ρ_mantle, ρ_sys, ρ_restite, combined_mask, TTG_mask, meltComps, ox_list, meltVol, g_wt, amp_wt)

    # Save plotting data using the same filename as the figure
    csv_filename = splitext(filename)[1] * ".csv"
    csv_path = save_plotting_data(T_range, P_range, plotting_data; filename = csv_filename)

    # Read sample P-T estimates
    samples = get_sample_data()

    # Plot results
    fig = plot_densities(T_range, P_range, plotting_data, samples, grad1, grad2; filename = filename)

    # Return labelled results
    return (
        T_range = T_range,
        P_range = P_range,
        plotting_data = plotting_data,
        samples = samples,
        meltComps = meltComps,
        oxide_list = ox_list,
        meltComps_mask = meltComps .* reshape(physical_mask, nP, nT, 1),
        ρ_sys = ρ_sys,
        ρ_restite = ρ_restite,
        ρ_mantle = ρ_mantle,
        csv_path = csv_path,
        figure = fig
    )
end

# Calculate mantle solid density over P-T space
function get_mantle_density(T_range, P_range, X, Xoxides; db = "ig", sys = "mol")

    # Check bulk composition dimensions
    @assert length(X) == length(Xoxides) "Bulk composition and oxide list must have the same length"

    nP = length(P_range)
    nT = length(T_range)
    total = nP * nT
    count = 0

    ρ_mantle = fill(NaN, nP, nT)

    # Initialise MAGEMin
    data = Initialize_MAGEMin(db, verbose = false)

    try
        for i in eachindex(P_range), j in eachindex(T_range)

            # Equilibrium calculation using supplied bulk composition
            out = single_point_minimization(P_range[i], T_range[j], data; X = X, Xoxides = Xoxides, sys_in = sys)

            # Solid mantle density
            ρ_mantle[i,j] = out.frac_S_wt > 0.0 && out.rho_S > 0.0 ? out.rho_S : NaN

            # Print progress
            count += 1
            progress = round(100 * count / total; digits = 1)

            print("\rCalculating mantle density: $count/$total ($progress%)")
            flush(stdout)
        end

    finally
        Finalize_MAGEMin(data)
        println()
    end

    return ρ_mantle
end