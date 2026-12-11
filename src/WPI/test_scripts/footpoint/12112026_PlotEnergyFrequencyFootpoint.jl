using AURORA
using JLD2
using CairoMakie
using Dates

## Load the wanted data
file = "data/EnergyTimePosition/2026-12-10_082844.jld2"
params = load(file, "params")

precipitated = load_precipitated(file; keep=(:E, :α0), flatten=true)

α_values = precipitated.grids.α0                   # angles in the file [°]
nα = length(α_values)

# Colour ranges, the same in every panel of a row
crange_east = (minimum(precipitated.east), maximum(precipitated.east))   # [km]
crange_t = (minimum(precipitated.t), maximum(precipitated.t))            # [s]

##
fig = Figure(size=(800, 450))
Label(
    fig[0, 1:nα],
    "Eastward drift and arrival time for $(params.station) at $(params.t)";
    fontsize=18,
    font=:bold
)

axs_east = Axis[]
axs_t = Axis[]
for (j, α) in enumerate(α_values)
    # Only the samples with this pitch angle
    mask = precipitated.α0 .== α
    ω_points = precipitated.ω_frac[mask]
    E_points = precipitated.E[mask] ./ 1e3

    # Top row: coloured by eastward position
    ax_east = Axis(fig[1, j];
        ylabel=j == 1 ? "E [keV]" : "",
        title="α₀ = $(α)°",
    )
    scatter!(ax_east, ω_points, E_points;
        color=precipitated.east[mask],
        colormap=:plasma,
        alpha=0.7,
        colorrange=crange_east,
    )
    push!(axs_east, ax_east)

    # Bottom row: coloured by arrival time
    ax_t = Axis(fig[2, j];
        xlabel="ω/Ωₑ",
        ylabel=j == 1 ? "E [keV]" : "",
    )
    scatter!(ax_t, ω_points, E_points;
        color=precipitated.t[mask],
        colormap=:viridis,
        alpha=0.7,
        colorrange=crange_t,
    )
    push!(axs_t, ax_t)
end

# Same axes everywhere; labels only on the left column and the bottom row
linkaxes!(axs_east..., axs_t...)
hideydecorations!.(axs_east[2:end], grid=false)
hideydecorations!.(axs_t[2:end], grid=false)
hidexdecorations!.(axs_east, grid=false)

Colorbar(fig[1, nα + 1]; colormap=:plasma, limits=crange_east, label="East [km]")
Colorbar(fig[2, nα + 1]; colormap=:viridis, limits=crange_t, label="t − t₀ [s]")

colgap!(fig.layout, 25)
rowgap!(fig.layout, 25)

xlims!(axs_east[1], 0.09, 0.51)
ylims!(axs_east[1], 7.5, 41)
fig
