using AURORA
using JLD2
using Dates
using CairoMakie
using Printf

## Load the file
file = "data/EnergyTimePosition/2026-12-16_124511_DENTON.jld2"
data = load(file)

TOF = data["TOF"]                  # [E, α0, ω, Ψ0, φ0]
FP = data["FP"]                    # [xyz, E, α0, ω, Ψ0, φ0]
E_grid = data["E_grid"]            # [eV]
α0_grid = data["α0_grid"]          # [°]
params = data["params"]

## Notes
println(params.notes)

## Size
println("size[TOF(E, α0, ω, Ψ0, φ0)] = $(size(TOF))")

## Overall counts
n_total = length(TOF)
n_no_resonance = count(isnan, TOF)
n_bounced = count(==(0.0), TOF)
n_timed_out = count(isinf, TOF)
n_precipitated = count(x -> isfinite(x) && x > 0, TOF)

@printf("\nTotal %d: no resonance %d, bounced %d, timed out %d, precipitated %d (%.1f %%)\n",
        n_total, n_no_resonance, n_bounced, n_timed_out, n_precipitated,
        100 * n_precipitated / n_total)


##---------------------------------------Quick-plot---------------------------------------
# Which dimension of TOF to colour by: 2 = α₀, 3 = ω, 4 = Ψ₀, 5 = φ₀
color_by = 2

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

# Colours: your six for up to 6 groups, otherwise a sampled colour map
if n_groups ≤ length(my_6_favorite_colors)
    group_colors = my_6_favorite_colors[1:n_groups]
else
    group_colors = cgrad(:viridis, n_groups; categorical=true)
end

# Things that are the same for every point, computed once
ref = LTPReference(params.station)
t_sim = DateTime(params.t)
t_ref = global_time_reference(data)

##
fig = Figure(size=(900, 400))
ax_t = Axis(fig[1, 1]; xlabel="Arrival time t − t₀ [s]", ylabel="E [keV]")
ax_x = Axis(fig[1, 2]; xlabel="East of station [km]", ylabel="E [keV]")

for i_group in 1:n_groups
    E_points = Float64[]
    t_points = Float64[]
    east_points = Float64[]

    for idx in CartesianIndices(TOF)
        # Only samples in this group
        idx[color_by] == i_group || continue

        tof = TOF[idx]
        (isfinite(tof) && tof > 0) || continue

        fp = FP[:, Tuple(idx)...]
        enu = FP_to_ENU(fp, ref, t_sim)

        push!(E_points, E_grid[idx[1]] / 1e3)
        push!(t_points, tof - t_ref)
        push!(east_points, enu[1] / 1e3)
    end

    scatter!(
        ax_t,
        t_points,
        E_points;
        color=group_colors[i_group],
        alpha=0.7,
        markersize=6,
        label=group_label(group_values[i_group]),
    )
    scatter!(
        ax_x,
        east_points,
        E_points;
        color=group_colors[i_group],
        alpha=0.7,
        markersize=6,
    )
end

## Fitted curves from EdgeFits, one per pitch angle
edge = :west                                     # :west or :east
for (iα, α0) in enumerate(α0_grid)
    fits = try
        EdgeFits(file; α_deg=α0, edge=edge, degree=3)
    catch err
        @warn "No fit for α₀ = $(α0)°" exception=err
        continue
    end

    # Evaluate only over the energies the fits were made from [keV]
    E_fit = range(fits.dx_fit.x0, fits.dx_fit.x1, length=200)

    # Same colour as the scatter when colouring by α₀, otherwise black
    line_color = color_by == 2 ? group_colors[iα] : :black

    lines!(ax_t, fits.t0_fit.(E_fit), E_fit; color=line_color, linewidth=1)
    lines!(ax_x, fits.dx_fit.(E_fit), E_fit; color=line_color, linewidth=1)
end

linkyaxes!(ax_t, ax_x)
hideydecorations!(ax_x; grid=false)
axislegend(ax_t; position=:lt, framevisible=false)
fig
