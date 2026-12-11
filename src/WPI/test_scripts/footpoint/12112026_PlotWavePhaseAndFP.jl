using AURORA
using CairoMakie
using JLD2

## Load the wanted data
file = "data/EnergyTimePosition/2026-12-10_082844.jld2"
params = load(file, "params")

## Load with Ψ₀ kept, so the grid holds every wave phase
precipitated_Ψ = load_precipitated(file; keep=(:E, :Ψ0), flatten=true)

Ψ0_values = precipitated_Ψ.grids.Ψ0            # wave phases in the file [rad]
n_Ψ = length(Ψ0_values)

# Same colour range in every panel, so the colours mean the same energy everywhere
E_keV = precipitated_Ψ.E ./ 1e3
E_range = (minimum(E_keV), maximum(E_keV))
##
fig = Figure(size=(500, 140 * n_Ψ))
Label(fig[0, 1], "Footpoints at $(params.station) $(params.t)"; font=:bold)

axes = Axis[]
for (row, Ψ0) in enumerate(Ψ0_values)
    ax = Axis(
        fig[row, 1],
        xlabel="East [km]",
        ylabel="North [km]",
    )

    # Only the samples with this wave phase
    mask = precipitated_Ψ.Ψ0 .== Ψ0
    scatter!(
        ax,
        precipitated_Ψ.east[mask],
        precipitated_Ψ.north[mask];
        color=E_keV[mask],
        colormap=:turbo,
        colorrange=E_range,
        alpha=0.7,
    )

    # Wave-phase label inside the panel
    text!(ax, 0.02, 0.95; text="Ψ₀ = $(round(rad2deg(Ψ0), digits=0))°", space=:relative,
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
Colorbar(fig[1:n_Ψ, 2]; colormap=:turbo, limits=E_range, label="E [keV]")

# Each panel shows 4.5 km × 1.2 km, so width/height = 3.75
colsize!(fig.layout, 1, Aspect(1, 3.75))
resize_to_layout!(fig)
save("src/WPI/test_scripts/footpoint/figures/12112026_WavePhaseAndFP.png",fig)
