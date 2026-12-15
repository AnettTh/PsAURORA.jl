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
n_eq = 2e6
n_e_B2 = PlasmaState(FieldDependentDensity(fieldline, n_eq)).n_e[north]

# IRI profile above the station, within its validity range (≤ 2000 km)
iri_data, _ = IriDensity(conditions, ref; height=85:1:1000)
h_iri_km = Float64.(iri_data[2:end, 1])
n_e_iri = Float64.(iri_data[2:end, 2])
has_data = n_e_iri .> 0                      # drop IRI's -1 placeholders
r_iri = 1 .+ h_iri_km[has_data] .* 1e3 ./ RE

lines!(ax, r, n_e_denton; color=my_6_favorite_colors[1], linewidth=2, label="Denton's density model")
lines!(ax, r, n_e_B2; color=color=my_6_favorite_colors[2], linewidth=2, label="nₑ ∝ B²")
lines!(ax, r_iri, n_e_iri[has_data]; color=my_6_favorite_colors[3], linewidth=2,
       label="IRI-2020")
axislegend(ax)
fig
