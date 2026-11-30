using AURORA
using CairoMakie


p = (N=7.71870e6, T_parallel=20e3, A=0.0, Δ=0.0, r=2.0, M=20, α_lc=0.01963)
α_deg = 1.5

## Plot flux
E_edges = range(7.0, 40.0; length=101)                    # keV, 100 bins
E_ctr = 0.5 .* (E_edges[1:end-1] .+ E_edges[2:end])

Φ = [number_flux(E_edges[i], E_edges[i+1], α_deg, p) for i in 1:length(E_ctr)]

fig = Figure(size=(600, 350))
ax = Axis(fig[1, 1]; xlabel="E [keV]", ylabel="Flux per bin [e⁻/m²/s/sr]", yscale=log10, xscale=log10)
lines!(ax, E_ctr, Φ; linewidth=2)
fig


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
