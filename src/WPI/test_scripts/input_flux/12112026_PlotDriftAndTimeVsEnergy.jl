using AURORA
using CairoMakie
using Statistics

## Load the precipitated samples, grouped by energy and pitch angle
file = "data/EnergyTimePosition/2026-12-10_082844.jld2"
precipitated = load_precipitated(file; keep=(:E, :α0))

iα = 4
α = precipitated.grids.α0[iα]                     # [°]
E_keV = precipitated.grids.E ./ 1e3               # [keV]
n_E = length(E_keV)
E_min_keV = 10
## Per-energy statistics for this pitch angle (NaN where nothing precipitated)
dx_med = fill(NaN, n_E)
t_min = fill(NaN, n_E)
for iE in 1:n_E
    E_keV[iE] < E_min_keV && continue                                                   # <<< NEW
    dx_samples = precipitated.east[iE, iα]        # [km]
    t_samples = precipitated.t[iE, iα]            # [s]
    isempty(t_samples) && continue

    dx_med[iE] = median(dx_samples)
    t_min[iE] = minimum(t_samples)
end

## All samples of this pitch angle, as plain vectors for the scatter
kept_E = findall(E_keV .≥ E_min_keV)                                                    # <<< NEW
dx = reduce(vcat, precipitated.east[kept_E, iα]; init=Float64[])                       # <<< CHANGED
t = reduce(vcat, precipitated.t[kept_E, iα]; init=Float64[])                           # <<< CHANGED
E = reduce(vcat, precipitated.E[kept_E, iα]; init=Float64[]) ./ 1e3

## Polynomial fits (the same function EdgeFits uses)
degree = 2
dx_fit = AURORA.polynomial_fit(E_keV, dx_med; degree=degree)
tmin_fit = AURORA.polynomial_fit(E_keV, t_min; degree=degree)

# Evaluate the fits only over the energies they were made from
E_fit = range(tmin_fit.x0, tmin_fit.x1, length=200)

## Plots
fig = Figure(size=(750, 350))

ax1 = Axis(fig[1, 1]; xlabel="dx [km]", ylabel="E [keV]", title="East drift (α₀ = $(α)°)")
scatter!(ax1, dx, E; markersize=6, label="Samples", color=:grey, alpha=0.5)
scatter!(ax1, dx_med, E_keV; color="#E69F00", label="Median")
lines!(ax1, dx_fit.(E_fit), E_fit; color=:black, linewidth=2)
axislegend(ax1; position=:lt)

ax2 = Axis(fig[1, 2]; xlabel="t [s]", ylabel="E [keV]", title="Arrival time for onset")
scatter!(ax2, t, E; markersize=6, label="Samples", color=:grey, alpha=0.5)
scatter!(ax2, t_min, E_keV; color="#56B4E9", label="Minimum")
lines!(ax2, tmin_fit.(E_fit), E_fit; color=:black, linewidth=2)
axislegend(ax2; position=:lt)

linkyaxes!(ax1, ax2)
hideydecorations!(ax2, grid=false)

ylims!(ax1, 7, 40)
xlims!(ax1, 0, maximum(dx))
xlims!(ax2, 0, maximum(t))
fig
