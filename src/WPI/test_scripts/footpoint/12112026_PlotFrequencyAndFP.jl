using AURORA
using CairoMakie
using JLD2

## Load the wanted data
file = "data/EnergyTimePosition/2026-12-10_082844.jld2"
params = load(file, "params")

precipitated = load_precipitated(file; keep=(:E, :ω), flatten=true)

##
ω_values = precipitated.grids.ω
n_ω = length(ω_values)

# Same colour range in every panel, so the colours mean the same energy everywhere
E_keV = precipitated.E ./ 1e3
E_range = (minimum(E_keV), maximum(E_keV))
##
fig = Figure(size=(500, 140 * n_ω))
Label(fig[0, 1], "Footpoints at $(params.station) $(params.t)"; font=:bold)

axes = Axis[]
for (row, ω_frac) in enumerate(ω_values)
    ax = Axis(
        fig[row, 1],
        xlabel="East [km]",
        ylabel="North [km]",
    )

    # Only the samples with this frequency
    mask = precipitated.ω_frac .== ω_frac
    scatter!(
        ax,
        precipitated.east[mask],
        precipitated.north[mask];
        color=E_keV[mask],
        colormap=:turbo,
        colorrange=E_range,
        alpha=0.7,
    )

    # Frequency label inside the panel
    text!(
        ax,
        0.02,
        0.95;
        text="ω = $(round(ω_frac, digits=2)) Ωₑ",
        space=:relative,
        align=(:left, :top),
        )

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
Colorbar(fig[1:n_ω, 2]; colormap=:turbo, limits=E_range, label="E [keV]")

# Each panel shows 4.5 km × 1.2 km, so width/height = 3.75
colsize!(fig.layout, 1, Aspect(1, 3.75))
resize_to_layout!(fig)
save("src/WPI/test_scripts/footpoint/figures/12112026_FrequencyAndFP.png",fig)
