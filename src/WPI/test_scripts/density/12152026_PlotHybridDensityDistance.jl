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
fig = Figure(size=(650, 300))
Label(fig[0, 1:2], text="Electron density for $(ref.location) at $(conditions.t)", font=:bold, fontsize=14)
ax = Axis(fig[1, 1];
    xlabel="r [RE]",
    ylabel="nₑ [m⁻³]",
    yscale=log10,
)

# Northern half of the line: from the equator to the northern footpoint
north = fieldline.i_eq:length(fieldline.rs)
r = fieldline.rs[north] ./ RE

# Both models, with the same equatorial density
denton = DentonDensity(fieldline; extrapolated=true)
n_e_denton = PlasmaState(denton).n_e[north]

# IRI profile above the station, within its validity range (≤ 2000 km)
iri_1000 = IRI_density(conditions, ref; height=85:1:1000)
h_iri_km = iri_1000.height
n_e_iri = iri_1000.n_e
has_data = n_e_iri .> 0
r_iri = 1 .+ h_iri_km[has_data] .* 1e3 ./ RE

n_e_B2_iri = PlasmaState(FieldDependentDensity(fieldline, conditions, ref; iri_height=85:1:600)).n_e[north]

lines!(ax, r, n_e_denton; color=my_6_favorite_colors[1], label="Denton extrapolated")
lines!(ax, r, n_e_B2_iri; color=my_6_favorite_colors[2], label="nₑ∝B² (IRI at 600 km)")
lines!(ax, r_iri, n_e_iri[has_data]; color=my_6_favorite_colors[3], label="IRI (85-1000 km)")
##
hybrid = HybridDensity(fieldline, conditions, ref)
n_e_hybrid = PlasmaState(hybrid).n_e[north]
lines!(ax, r, n_e_hybrid; color=:black, linestyle=:dash, label="Hybrid model")

# Where the max switches from nₑ ∝ B² to Denton
for i in 1:length(r) - 1
    above_before = n_e_denton[i] ≥ n_e_B2_iri[i]
    above_after = n_e_denton[i + 1] ≥ n_e_B2_iri[i + 1]
    if above_before != above_after
        println("Switch between r = $(round(r[i], digits=3)) and $(round(r[i + 1], digits=3)) RE")
    end
end

exponents = 2:11
ax.yticks = (10.0 .^ exponents, [rich("10", superscript(string(n))) for n in exponents])
Legend(fig[1,2], ax)
fig
save("src/WPI/test_scripts/density/figures/12162026_HybridDensity.png", fig)
