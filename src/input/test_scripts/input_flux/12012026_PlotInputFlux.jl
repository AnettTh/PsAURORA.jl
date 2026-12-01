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

## Build flux
filename = "src/WPI/data/11-26-2026/energy-time-position.jld2"
data = load(filename)
t_ref = global_time_reference(data)

E_grid = range(7e3, 40e3, length=100) #data["E_grid"]
n_E = 50

dx_edges = range(0, 2.5, length=103)
t_grid = range(0, 1, length=100)
α_deg_grid = [1.5]

F = build_input_flux(filename, E_grid, n_E, dx_edges, t_grid, α_deg_grid, p; degree=2, t_ref)

colors = ["#E69F00", "#56B4E9", "#009E73", "#D55E00", "#CC79A7", "#0072B2"]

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
save("src/input/test_scripts/input_flux/figures/12012026_InputFlux.png", fig)
