using AURORA
using CairoMakie
using Dates
using JLD2
using Printf
using Statistics

## Load the file
file = "data/EnergyTimePosition/2026-12-11_082907.jld2"
data = load(file)

TOF = data["TOF"]                  # [E, α0, ω, Ψ0, φ0]
FP = data["FP"]                    # [xyz, E, α0, ω, Ψ0, φ0]
E_grid = data["E_grid"]            # [eV]
α0_grid = data["α0_grid"]          # [°]
params = data["params"]
n_α = length(α0_grid)

# Things that are the same for every point, computed once
ref = LTPReference(params.station)
t_sim = DateTime(params.t)
t_ref = global_time_reference(data)

# Onset quantile, the same for the fits and the coloured points
q_t = 0.1

# Colours of the points the fits are made from
color_onset = my_6_favorite_colors[1]
color_west = my_6_favorite_colors[2]
color_east = my_6_favorite_colors[3]

## Westernmost precipitated sample over all angles [km], used as the zero of the position axis
east_min = Inf
for idx in CartesianIndices(TOF)
    tof = TOF[idx]
    (isfinite(tof) && tof > 0) || continue
    enu = FP_to_ENU(FP[:, Tuple(idx)...], ref, t_sim)
    global east_min = min(east_min, enu[1] / 1e3)
end

##
fig = Figure(size=(800, 225 * n_α))
Label(
    fig[0, 1:2],
    text="Time and drift as a function of energy for $(params.station) $(params.t)",
    font=:bold,
    fontsize=16,
)

axes_t = Axis[]
axes_x = Axis[]

for (iα, α0) in enumerate(α0_grid)
    ax_t = Axis(fig[iα, 1]; ylabel="E [keV]",
                title=iα == 1 ? "Time of arrival" : "")
    ax_x = Axis(fig[iα, 2];
                title=iα == 1 ? "Drift east of station field line footpoint" : "")
    text!(ax_t, 0.02, 0.95; text="α₀ = $(α0)°", space=:relative, align=(:left, :top))
    push!(axes_t, ax_t)
    push!(axes_x, ax_x)

    #------------------------------- Samples of this angle -------------------------------
    # All precipitated samples of this angle, pooled over ω, Ψ₀ and φ₀
    E_points = Float64[]
    t_points = Float64[]
    east_points = Float64[]

    for idx in CartesianIndices(TOF)
        idx[2] == iα || continue

        tof = TOF[idx]
        (isfinite(tof) && tof > 0) || continue

        enu = FP_to_ENU(FP[:, Tuple(idx)...], ref, t_sim)

        push!(E_points, E_grid[idx[1]] / 1e3)
        push!(t_points, tof - t_ref)
        push!(east_points, enu[1] / 1e3 - east_min)
    end

    # All samples in grey
    scatter!(ax_t, t_points, E_points; color=:grey70, alpha=0.5, markersize=8)
    scatter!(ax_x, east_points, E_points; color=:grey70, alpha=0.5, markersize=8)

    #----------------------- Points the fits are made from, per energy -----------------------
    E_fit_points = Float64[]
    t_onset = Float64[]
    east_west = Float64[]
    east_east = Float64[]
    for E in E_grid ./ 1e3
        at_E = E_points .== E
        any(at_E) || continue
        push!(E_fit_points, E)
        push!(t_onset, quantile(t_points[at_E], q_t))
        push!(east_west, minimum(east_points[at_E]))
        push!(east_east, maximum(east_points[at_E]))
    end

    scatter!(ax_t, t_onset  , E_fit_points; color=color_onset, markersize=12)
    scatter!(ax_x, east_west, E_fit_points; color=color_west , markersize=12)
    scatter!(ax_x, east_east, E_fit_points; color=color_east , markersize=12)

    #--------------------------------- Fits of this angle --------------------------------
    for edge_here in (:west, :east)
        fits = try
            EdgeFits(file; q_t=q_t, α_deg=α0, edge=edge_here)
        catch err
            @warn "No $(edge_here) fit for α₀ = $(α0)°" exception=err
            continue
        end

        E_fit = range(fits.dx_fit.x0, fits.dx_fit.x1, length=200)

        # Edge position: one curve per edge
        lines!(ax_x, fits.dx_fit.(E_fit) .- east_min, E_fit; color=:black, linewidth=2)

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

save("src/WPI/test_scripts/input_flux/figures/12142026_DriftAndTimeVsEnergy.png", fig)
