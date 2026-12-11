using AURORA
using CairoMakie
using Dates

## Standard set-up
ref = LTPReference(:sodankyla)
conditions = StormConditions(DateTime("2020-12-21T02:00:00"), 2.0, -28.0, 0.0, 2.0)
magnetic_field = TsyganenkoMagneticField(conditions)
fieldline = StationFieldLine(magnetic_field, ref.location)

## Density along the field line from both models
denton = DentonDensity(fieldline)
n_e_denton = PlasmaState(denton).n_e                           # [m⁻³]

n_eq = electron_density(denton, fieldline.position_eq)         # same equatorial density
n_e_B2 = PlasmaState(FieldDependentDensity(fieldline, n_eq)).n_e

## Common colour range for both panels
log_n_denton = log10.(n_e_denton)
log_n_B2 = log10.(n_e_B2)
clims = (min(minimum(log_n_denton), minimum(log_n_B2)),
         max(maximum(log_n_denton), maximum(log_n_B2)))

## Meridional projection, nightside (x < 0) plotted to the left
xs = fieldline.xs ./ RE
ys = fieldline.ys ./ RE
zs = fieldline.zs ./ RE
r_sign = cos(fieldline.ϕ_eq) < 0 ? -1 : 1
r_perp = @. r_sign * sqrt(xs^2 + ys^2)

## Figure: one panel per model
fig = Figure(size=(550, 500))
Label(fig[0, 1], "Electron density for $(ref.location) at $(conditions.t)"; font=:bold)

θ = range(0, 2π, length=100)
panels = [("Denton's density model", log_n_denton), ("nₑ ∝ B²", log_n_B2)]     # <<< CHANGED (one list)

axes = Axis[]
for (row, (name, log_n)) in enumerate(panels)
    ax = Axis(fig[row, 1];
        xlabel="Rₚₑᵣₚ [RE]",
        ylabel="Z (SM) [RE]",
        aspect=DataAspect(),
        title=name,                                                               # <<< CHANGED
    )

    # Earth
    poly!(ax, Point2f.(cos.(θ), sin.(θ)); color=:black, strokecolor=:black, strokewidth=1)

    # Field line coloured by density
    lines!(ax, r_perp, zs; color=log_n, colormap=:turbo, colorrange=clims, linewidth=5)

    xlims!(ax, 0, -10)
    push!(axes, ax)
end

# Shared axes, x labels only on the bottom panel
linkaxes!(axes...)
hidexdecorations!(axes[1]; grid=false)

# One colorbar for both panels
Colorbar(fig[1:2, 2]; colormap=:turbo, limits=clims, label="log₁₀(nₑ) [m⁻³]")

fig
