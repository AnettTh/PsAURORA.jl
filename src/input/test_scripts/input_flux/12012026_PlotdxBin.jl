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


##
iμ = 2

filled = [k for k in 1:size(F.I, 3) if any(>(0), F.I[:, end, k, iμ])]
@show filled, [count(>(0), F.I[:, end, k, iμ]) for k in filled]

ik = filled[cld(length(filled), 3)]

slice = F.I[:, :, ik, iμ]                  # [E, t]
vals  = filter(>(0), slice)                # non-zero entries of this slice only
@show length(vals), extrema(vals)

fig = Figure(size=(600, 400))
ax = Axis(fig[1, 1];
    xlabel = "t [s]",
    ylabel = "E [keV]",
    title  = "I[E, t] for dx ∈ [$(round(F.dx_edges[ik], digits=2)), $(round(F.dx_edges[ik+1], digits=2))) km, α₀ = $(F.α[iμ])°",
)
hm = heatmap!(ax, F.t, F.E_keV, slice';
    colormap=:turbo, colorrange=extrema(vals), lowclip=:white)
Colorbar(fig[1, 2], hm; label="Flux per bin [e⁻/m²/s/sr]")
fig

##
iμ = 1

# Windows that contain at least one energy
filled = [k for k in 1:size(F.I, 3) if any(>(0), F.I[:, end, k, iμ])]

# Pick up to 6 windows spread over the filled ones
n_show = min(6, length(filled))
ks = filled[unique(round.(Int, range(1, length(filled); length=n_show)))]

# One colour range for all panels
all_vals = filter(>(0), F.I[:, :, ks, iμ])
clims    = extrema(all_vals)

n_rows, n_cols = 2, 3
fig = Figure(size=(800, 500))
panel_axes = Matrix{Union{Axis, Nothing}}(nothing, n_rows, n_cols)
hm = nothing

for (p, ik) in enumerate(ks)
    row, col = fldmod1(p, n_cols)
    ax = Axis(fig[row, col];
        xlabel = "t [s]",
        ylabel = "E [keV]",
        title  = "dx ∈ [$(round(F.dx_edges[ik], digits=2)), $(round(F.dx_edges[ik+1], digits=2))) km",
    )
    panel_axes[row, col] = ax

    hm = heatmap!(ax, F.t, F.E_keV, F.I[:, :, ik, iμ]';
        colormap=:turbo, colorrange=clims, lowclip=:white)
end

Colorbar(fig[1:n_rows, n_cols + 1], hm; label="Flux per bin [e⁻/m²/s/sr]")

# Same limits in all panels, labels only on the outer ones
used = filter(!isnothing, vec(panel_axes))
linkaxes!(used...)
for row in 1:n_rows, col in 1:n_cols
    isnothing(panel_axes[row, col]) && continue
    is_bottom = row == n_rows || isnothing(panel_axes[row + 1, col])
    is_bottom || hidexdecorations!(panel_axes[row, col]; grid=false)
    col > 1   && hideydecorations!(panel_axes[row, col]; grid=false)
end

Label(fig[0, 1:n_cols + 1], "I[E, t] at α₀ = $(F.α[iμ])°"; fontsize=16, font=:bold, tellwidth=false)
fig
