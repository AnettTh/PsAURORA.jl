using AURORA
using CairoMakie
using Dates
using JLD2
using Printf

## Load the file
file = "data/EnergyTimePosition/2026-12-11_082907.jld2"
data = load(file)

TOF = data["TOF"]                  # [E, α0, ω, Ψ0, φ0]
FP = data["FP"]                    # [xyz, E, α0, ω, Ψ0, φ0]
E_grid = data["E_grid"]            # [eV]
α0_grid = data["α0_grid"]          # [°]
params = data["params"]
n_α = length(α0_grid)

# Which dimension of TOF to colour by within each row: 2 = α₀, 3 = ω, 4 = Ψ₀, 5 = φ₀
color_by = 3

# Values along that dimension, and a label for each
if color_by == 2
    group_values = data["α0_grid"]
    group_label(v) = @sprintf("α₀ = %.1f°", v)
elseif color_by == 3
    group_values = data["ω_fracs"]
    group_label(v) = @sprintf("ω = %.2f Ωₑ", v)
elseif color_by == 4
    group_values = rad2deg.(data["Ψ0_grid"])
    group_label(v) = @sprintf("Ψ₀ = %.0f°", v)
elseif color_by == 5
    group_values = rad2deg.(data["φ0_grid"])
    group_label(v) = @sprintf("φ₀ = %.0f°", v)
else
    error("color_by must be 2 (α₀), 3 (ω), 4 (Ψ₀) or 5 (φ₀)")
end
n_groups = length(group_values)

## Colours: your six for up to 6 groups, otherwise a sampled colour map
if n_groups ≤ length(my_6_favorite_colors)
    group_colors = my_6_favorite_colors[1:n_groups]
else
    group_colors = cgrad(:turbo, n_groups; categorical=true)
end

# Things that are the same for every point, computed once
ref = LTPReference(params.station)
t_sim = DateTime(params.t)
t_ref = global_time_reference(data)

# Settings for the fits
n_E_bins = 100                        # pooled energy bins for the fits (nothing = no pooling)

##
fig = Figure(size=(800, 225 * n_α))
Label(fig[0, 1:3], text="Time and position as a function of energy for $(params.station) $(params.t)", font=:bold, fontsize=16)

axes_t = Axis[]
axes_x = Axis[]

east_min = Inf                                                                                      # <<< NEW
for idx in CartesianIndices(TOF)                                                                    # <<< NEW
    tof = TOF[idx]                                                                                  # <<< NEW
    (isfinite(tof) && tof > 0) || continue                                                          # <<< NEW
    enu = FP_to_ENU(FP[:, Tuple(idx)...], ref, t_sim)                                               # <<< NEW
    global east_min = min(east_min, enu[1] / 1e3)                                                   # <<< NEW
end

for (iα, α0) in enumerate(α0_grid)
    ax_t = Axis(fig[iα, 1]; ylabel="E [keV]", title=iα == 1 ? "Time of arrival" : "")
    ax_x = Axis(fig[iα, 2]; title=iα == 1 ? "Drift East of station field line footpoint" : "")
    text!(ax_t, 0.02, 0.95; text="α₀ = $(α0)°", space=:relative, align=(:left, :top))
    push!(axes_t, ax_t)
    push!(axes_x, ax_x)

    #------------------------------- Samples of this angle -------------------------------
    for i_group in 1:n_groups
        E_points = Float64[]
        t_points = Float64[]
        east_points = Float64[]

        for idx in CartesianIndices(TOF)
            # Only this pitch angle, and only samples in this colour group
            idx[2] == iα || continue
            idx[color_by] == i_group || continue

            tof = TOF[idx]
            (isfinite(tof) && tof > 0) || continue

            fp = FP[:, Tuple(idx)...]
            enu = FP_to_ENU(fp, ref, t_sim)

            push!(E_points, E_grid[idx[1]] / 1e3)
            push!(t_points, tof - t_ref)
            push!(east_points, enu[1] / 1e3 - east_min)
        end

        isempty(E_points) && continue
        scatter!(ax_t, t_points, E_points; color=group_colors[i_group], alpha=0.7,
                 markersize=6, label=group_label(group_values[i_group]))
        scatter!(ax_x, east_points, E_points; color=group_colors[i_group], alpha=0.7,
                 markersize=6)
    end

    #--------------------------------- Fits of this angle --------------------------------
    for (edge_here, line_style) in [(:west, :solid), (:east, :solid)]
        fits = try
            EdgeFits(file; q_t=0.1, α_deg=α0, edge=edge_here, n_E_bins=n_E_bins)
        catch err
            @warn "No $(edge_here) fit for α₀ = $(α0)°" exception=err
            continue
        end

        E_fit = range(fits.dx_fit.x0, fits.dx_fit.x1, length=200)

        # Edge position: one curve per edge
        lines!(ax_x, fits.dx_fit.(E_fit) .- east_min, E_fit; color=:black, linewidth=2,
               linestyle=line_style)

        # Onset: the same for both edges (same q_t), so draw it once
        if edge_here == :west
            lines!(ax_t, fits.t0_fit.(E_fit), E_fit; color=:black, linewidth=2)
        end
    end
end
## Shared axes: one x-axis per column, the same energy axis everywhere
linkxaxes!(axes_t...)
linkxaxes!(axes_x...)
linkyaxes!(axes_t..., axes_x...)

# x labels only on the bottom row, y labels only on the left column
for row in 1:(n_α - 1)
    hidexdecorations!(axes_t[row]; grid=false)
    hidexdecorations!(axes_x[row]; grid=false)
end
axes_t[end].xlabel = "t₀ [s]"
axes_x[end].xlabel = "dx [km]"
for ax in axes_x
    hideydecorations!(ax; grid=false)
end

## Colour key: legend for up to 6 groups, continuous colorbar for more
legend_markers = []
legend_labels = String[]

if color_by != 2 && n_groups ≤ length(my_6_favorite_colors)
    # Few groups: markers in the legend
    for (c, v) in zip(group_colors, group_values)
        push!(legend_markers, MarkerElement(marker=:circle, color=c))
        push!(legend_labels, group_label(v))
    end
elseif color_by != 2
    # Many groups: a continuous colorbar over the values
    colorbar_label = color_by == 3 ? "ω [Ωₑ]" : color_by == 4 ? "Ψ₀ [°]" : "φ₀ [°]"
    Colorbar(
        fig[1:n_α, 3];
        colormap=:turbo,
        limits=(v_min, v_max),
        label=colorbar_label,
    )
end

save("src/WPI/test_scripts/input_flux/figures/12142026_DriftAndTimeVsEnergy.png", fig)
