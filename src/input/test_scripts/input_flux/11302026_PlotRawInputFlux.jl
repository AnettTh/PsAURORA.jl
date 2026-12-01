using AURORA
using CairoMakie
using Dates

## Make magnetic field and field lines
station = :sodankyla
ref = LTPReference(station)
t = DateTime("2020-12-21T02:00:00")
pdyn = 2.0
dst = -28.0
byimf = 0.0
bzimf = 2.0

magnetic_field = TsyganenkoMagneticField(t; pdyn=pdyn, dst=dst, byimf=byimf, bzimf=bzimf)
fieldline = StationFieldLine(magnetic_field, ref, t)

# Find the initial density
density_model = DentonDensity(fieldline)

# Define parameters for the subtracted bimaxwellian distribution
p = (
    N=electron_density(density_model, fieldline.position_eq),
    T_parallel=20e3,
    A=0.0,
    Δ=0.0,
    r=2.0,
    M=20,
    α_lc=losscone_angle(fieldline)
)

# Define the angle at which to extract the distribution
α_used = deg2rad.([1.5, 5.0, 10.0, 15.0])

## Make plot flux for the current α
E_edges = range(7e3, 40e3; length=101)
E_centers = 0.5 .* (E_edges[1:end-1] .+ E_edges[2:end])

Φ = zeros(length(α_used), length(E_centers))
for (i, α) in enumerate(α_used)
    Φ[i, :] = [number_flux(E_edges[j], E_edges[j+1], α, p) for j in 1:length(E_centers)]
end

colors = ["#E69F00", "#56B4E9", "#009E73", "#D55E00", "#CC79A7", "#0072B2"]

##
fig = Figure(size=(500, 350))
ax = Axis(
    fig[1, 1];
    title="Flux as a function of energy at $station $t",
    xlabel="E [keV]",
    ylabel="Flux per bin [10¹¹ e⁻/m²/s/sr]",
    yscale=log10,
    xscale=log10,
    xticks=[5, 10, 15, 20, 25, 30, 35, 40],
    yticks=[1.0, 1.4, 1.8, 2.2, 2.6, 3.0]
)

for i in eachindex(α_used)
    lines!(ax, E_centers ./ 1e3, Φ[i, :] ./ 1e11; color=colors[i], label="$(round(rad2deg(α_used[i]), digits=1))°")
end
Legend(fig[1, 2], ax, "α"; titlefont=:regular, hideborders=true)

save("src/input/test_scripts/input_flux/12012026_InputFluxRaw.png", fig)


## Build flux
file = "src/WPI/data/11-26-2026/energy-time-position.jld2"
E_grid = range(7, 40, length=100)
n_E = 50
dx_edges = range(0, 2.5, length=50)
t_grid = range(0, 1, length=50)
α_grid = [1.5]
F = build_input_flux(file, E_grid, n_E, dx_edges, t_grid, α_grid, p; degree=2)

## Plot
fig = Figure(size=(600, 400))
ax = Axis(fig[1, 1];
    xlabel = "E [keV]",
    ylabel = "Flux per bin [e⁻/m²/s/sr]",
    title  = "I(E) at fixed t, α = $(F.α[iμ])°",
)

for it in (1, 3, 5, 7, 9, 11, length(F.t))
    Φ_E = [sum(F.I[iE, it, :, iμ]) for iE in eachindex(F.E_keV)]
    lines!(ax, F.E_keV, Φ_E; linewidth=2, label="t = $(round(F.t[it], digits=2)) s")
end

Legend(fig[1, 2], ax)
fig
