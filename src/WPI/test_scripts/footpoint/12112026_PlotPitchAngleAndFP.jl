using AURORA
using CairoMakie
using JLD2

## Load the wanted data
file = "data/EnergyTimePosition/2026-12-10_082844.jld2"
params = load(file, "params")

precipitated = load_precipitated(file; keep=(:E, :α0), flatten=true)

##
fig = Figure(size=(600, 300))
ax = Axis(
    fig[1,1],
    xlabel="East [km]",
    ylabel="North [km]",
    aspect=DataAspect(),
    title="Footpoints at $(params.station) $(params.t)"
)

    sc = scatter!(
    ax,
    precipitated.east,
    precipitated.north;
    color=precipitated.E ./ 1e3,
    colormap=:turbo,
    alpha=0.7
)

Colorbar(fig[1,2], sc; label="E [keV]", height = @lift Fixed($(pixelarea(ax.scene)).widths[2]))

xlims!(ax, 0, 4.5)
ylims!(ax, -1.5, 0)
fig


##
α0_values = precipitated.grids.α0              # angles in the file [°]
n_α = length(α0_values)

# Same colour range in every panel, so the colours mean the same energy everywhere
E_keV = precipitated.E ./ 1e3
E_range = (minimum(E_keV), maximum(E_keV))
##
fig = Figure(size=(500, 140 * n_α))
Label(fig[0, 1], "Footpoints at $(params.station) $(params.t)"; font=:bold)

axes = Axis[]
for (row, α0) in enumerate(α0_values)
    ax = Axis(
        fig[row, 1],
        xlabel="East [km]",
        ylabel="North [km]",
    )

    # Only the samples with this pitch angle
    mask = precipitated.α0 .== α0
    scatter!(
        ax,
        precipitated.east[mask],
        precipitated.north[mask];
        color=E_keV[mask],
        colormap=:turbo,
        colorrange=E_range,
        alpha=0.7,
    )

    # Angle label inside the panel
    text!(ax, 0.02, 0.95; text="α₀ = $(α0)°", space=:relative, align=(:left, :top))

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
Colorbar(fig[1:n_α, 2]; colormap=:turbo, limits=E_range, label="E [keV]")
colsize!(fig.layout, 1, Aspect(1, 3.0))
resize_to_layout!(fig)
#save("src/WPI/test_scripts/footpoint/figures/12112026_PitchAngleAndFP.png", fig)

##
