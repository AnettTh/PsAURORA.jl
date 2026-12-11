using AURORA
using CairoMakie
using JLD2

## Load the wanted data
file = "data/EnergyTimePosition/2026-12-10_082844.jld2"
params = load(file, "params")

## Load with φ₀ kept, so the grid holds every gyrophase
precipitated_φ = load_precipitated(file; keep=(:E, :φ0), flatten=true)

φ0_values = precipitated_φ.grids.φ0            # gyrophases in the file [rad]
n_φ = length(φ0_values)

# Same colour range in every panel, so the colours mean the same energy everywhere
E_keV = precipitated_φ.E ./ 1e3
E_range = (minimum(E_keV), maximum(E_keV))
##
fig = Figure(size=(500, 140 * n_φ))
Label(fig[0, 1], "Footpoints at $(params.station) $(params.t)"; font=:bold)

axes = Axis[]
for (row, φ0) in enumerate(φ0_values)
    ax = Axis(
        fig[row, 1],
        xlabel="East [km]",
        ylabel="North [km]",
    )

    # Only the samples with this gyrophase
    mask = precipitated_φ.φ0 .== φ0
    scatter!(
        ax,
        precipitated_φ.east[mask],
        precipitated_φ.north[mask];
        color=E_keV[mask],
        colormap=:turbo,
        colorrange=E_range,
        alpha=0.7,
    )

    # Gyrophase label inside the panel
    text!(ax, 0.02, 0.95; text="φ₀ = $(round(rad2deg(φ0), digits=0))°", space=:relative,
          align=(:left, :top))

    xlims!(ax, 0, 4.5)
    ylims!(ax, -1.2, 0)
    push!(axes, ax)
end

# Shared x-axis: x labels only on the bottom panel
linkxaxes!(axes...)
for ax in axes[1:end-1]
    hidexdecorations!(ax; grid=false)
end

# One colorbar for all panels
Colorbar(fig[1:n_φ, 2]; colormap=:turbo, limits=E_range, label="E [keV]")

# Each panel shows 4.5 km × 1.2 km, so width/height = 3.75
colsize!(fig.layout, 1, Aspect(1, 3.75))
resize_to_layout!(fig)
save("src/WPI/test_scripts/footpoint/figures/12112026_GyroPhaseAndFP.png",fig)
