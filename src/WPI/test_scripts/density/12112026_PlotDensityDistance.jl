using AURORA
using CairoMakie
using Dates
using Printf

## Standard set-up
ref = LTPReference(:sodankyla)
conditions = StormConditions(DateTime("2020-12-21T02:00:00"), 2.0, -28.0, 0.0, 2.0)
magnetic_field = TsyganenkoMagneticField(conditions)


fieldline = StationFieldLine(magnetic_field, ref.location)


## Figure: density against radial distance, both models
fig = Figure(size=(600, 400))
ax = Axis(fig[1, 1];
    xlabel="r [RE]",
    ylabel="nₑ [m⁻³]",
    yscale=log10,
    title="Electron density for $(ref.location) at $(conditions.t)",
)


# Northern half of the line: from the equator to the northern footpoint
north = fieldline.i_eq:length(fieldline.rs)
r = fieldline.rs[north] ./ RE

# Both models, with the same equatorial density
denton = DentonDensity(fieldline)
n_e_denton = PlasmaState(denton).n_e[north]
n_eq = 1 * 10^6 #electron_density(denton, fieldline.position_eq)
n_e_B2 = PlasmaState(FieldDependentDensity(fieldline, n_eq)).n_e[north]

lines!(ax, r, n_e_denton; color=my_6_favorite_colors[1], linewidth=2, label="Denton's density model")
lines!(ax, r, n_e_B2; color=color=my_6_favorite_colors[2], linewidth=2, label="nₑ ∝ B²")
axislegend(ax)
fig
