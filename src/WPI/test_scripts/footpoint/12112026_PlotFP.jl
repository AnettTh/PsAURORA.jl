using AURORA
using CairoMakie
using JLD2

## Load the wanted data
file = "data/EnergyTimePosition/2026-12-10_082844.jld2"
params = load(file, "params")

precipitated = load_precipitated(file; keep=(:E, α0), flatten=true)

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
