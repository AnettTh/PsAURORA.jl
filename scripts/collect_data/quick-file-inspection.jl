using AURORA
using JLD2
using Dates
using Printf

## Load the file
file = "data/EnergyTimePosition/2026-12-09_122419.jld2"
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
fig = Figure(size=(900, 400))
ax_t = Axis(fig[1, 1]; xlabel="E [keV]", ylabel="Arrival time t − t₀ [s]")
ax_x = Axis(fig[1, 2]; xlabel="E [keV]", ylabel="East of station [km]")

for (iα, α0) in enumerate(α0_grid)
    E_points = Float64[]
    t_points = Float64[]
    east_points = Float64[]

    for idx in CartesianIndices(TOF)
        iE, iα_here = idx[1], idx[2]
        iα_here == iα || continue

        tof = TOF[idx]
        (isfinite(tof) && tof > 0) || continue

        fp = FP[:, Tuple(idx)...]
        enu = FP_to_ENU(fp, LTPReference(params.station), DateTime(params.t))

        push!(E_points, E_grid[iE] / 1e3)
        push!(t_points, tof - global_time_reference(data))
        push!(east_points, enu[1] / 1e3)
    end

    color = my_6_favorite_colors[mod1(iα, length(my_6_favorite_colors))]
    scatter!(
        ax_t,
        E_points,
        t_points;
        color=color,
        alpha=0.7,
        markersize=12,
        label="α₀ = $(α0)°"
    )
    scatter!(ax_x, E_points, east_points; color=color, alpha=0.7, markersize=12)
end

axislegend(ax_t; position=:lt, framevisible=false)
fig
