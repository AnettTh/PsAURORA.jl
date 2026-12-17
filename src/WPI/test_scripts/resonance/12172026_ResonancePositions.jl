using AURORA
using CairoMakie
using Dates
using Printf

## Field, station line, particle and plasma
ref = LTPReference(:sodankyla)
conditions = StormConditions(DateTime("2020-12-21T02:00:00"), 2.0, -28.0, 0.0, 2.0)
magnetic_field = TsyganenkoMagneticField(conditions)
fieldline = StationFieldLine(magnetic_field, ref.location)

E_eV = [7e3, 20e3, 40e3]
particles = [ParticleState(e, -cos(deg2rad(1.5)), fieldline; relativistic=true) for e in E_eV]

density_denton = DentonDensity(fieldline; extrapolated=false)
density_hybrid = HybridDensity(fieldline, conditions)
density_denton_extrapolated = DentonDensity(fieldline; extrapolated=true)

plasma_denton = PlasmaState(density_denton)
plasma_hybrid = PlasmaState(density_hybrid)
plasma_denton_extrapolated = PlasmaState(density_denton_extrapolated)
##
models = [
    ("Denton L=8.2", plasma_denton),
    ("Denton L>8.2", plasma_denton_extrapolated),
    ("Hybrid", plasma_hybrid),
]

## Resonance settings
θ = 0.0
n = 1
ω_fracs = [0.1, 0.3, 0.5]
Ω_eq = plasma_denton.Ω_e_eq

## Colour per frequency, marker per density model
model_markers = [:circle, :cross, :xcross]
if length(ω_fracs) > length(my_6_favorite_colors)
    error("At most $(length(my_6_favorite_colors)) frequencies, one colour each")
end
if length(models) > length(model_markers)
    error("At most $(length(model_markers)) models, one marker each")
end

## One wave per density model (only its direction is used by point_of_resonance)  # <<< NEW
waves = WaveState[]
for (name, plasma) in models
    modulation = ChirpModulation(plasma, 0.2)
    amplitude = ConstantAmplitude(100e-12)
    push!(waves, WaveState(modulation, amplitude, plasma, fieldline; Ψ0=0.0))
end

## Geometry: meridional projection, signed so the nightside is negative
xs = fieldline.xs ./ RE
ys = fieldline.ys ./ RE
zs = fieldline.zs ./ RE

ϕ_eq   = fieldline.ϕ_eq
r_sign = (π < ϕ_eq ≤ 2π) ? -1 : 1
r_perp = @. r_sign * sqrt(xs^2 + ys^2)

## Figure: one panel per energy
fig = Figure(size=(600, 750))
Label(fig[0, :], "Point of resonance for $(ref.location) field line at $(conditions.t)";
    font=:bold,
    tellwidth=false,
)

axes = Axis[]
Φ = range(0, 2π, length=100)

for (k, particle) in enumerate(particles)
    ax = Axis(fig[k, 1];
        xlabel = "Rₚₑᵣₚ [RE]",
        ylabel = "Z (SM) [RE]",
        aspect = DataAspect(),
    )
    push!(axes, ax)

    poly!(ax, Point2f.(cos.(Φ), sin.(Φ)); color=:black, strokecolor=:black, strokewidth=1)
    lines!(ax, r_perp, zs; color=:black, linewidth=1)
    text!(ax, 0.02, 0.98;
        text="$(round(Int, E_eV[k] / 1e3)) keV",
        space=:relative,
        align=(:left, :top),
    )

    println("$(E_eV[k] / 1e3) keV")
    for (j, (name, plasma)) in enumerate(models)
        for (i_ω, ω_frac) in enumerate(ω_fracs)
            ω = ω_frac * Ω_eq

            resonance = point_of_resonance(ω, particle, fieldline, plasma, waves[j];
                                           θ=θ, n=n)
            if isnothing(resonance)
                @printf("  %-14s ω = %.2f Ωₑ: no resonance\n", name, ω_frac)
                continue
            end

            # Same meridional projection as the field line
            x_res = resonance.r.x / RE
            y_res = resonance.r.y / RE
            z_res = resonance.r.z / RE
            r_res = r_sign * sqrt(x_res^2 + y_res^2)

            if model_markers[j] == :circle                                   # <<< NEW
                scatter!(ax, [r_res], [z_res];                               # <<< NEW
                    color=:transparent,                                      # <<< NEW
                    strokecolor=my_6_favorite_colors[i_ω],                   # <<< NEW
                    strokewidth=1.5,                                         # <<< NEW
                    marker=:circle,                                          # <<< NEW
                    markersize=20,                                           # <<< NEW
                )                                                            # <<< NEW
            else                                                             # <<< NEW
                scatter!(ax, [r_res], [z_res];
                    color=my_6_favorite_colors[i_ω],
                    marker=model_markers[j],
                    markersize=20,
                )
            end
            @printf("  %-14s ω = %.2f Ωₑ: λ = %6.2f°, v_R = %.3f c\n",
                    name, ω_frac, rad2deg(resonance.λ), resonance.v / c₀)
        end
    end
end

## Shared axes, x decorations only on the bottom panel
linkaxes!(axes...)
for ax in axes[1:end-1]
    hidexdecorations!(ax; grid=false)
end
for ax in axes
    xlims!(ax, 0, -10)
end
## Legend: colours for frequency, markers for density model                 # <<< CHANGED
frequency_elements = [MarkerElement(marker=:circle, color=my_6_favorite_colors[i])
                      for i in eachindex(ω_fracs)]
frequency_labels = ["$(ω_frac)" for ω_frac in ω_fracs]

model_elements = [model_markers[j] == :circle ?
                  MarkerElement(marker=:circle, color=:transparent,
                                strokecolor=:black, strokewidth=1.5) :
                  MarkerElement(marker=model_markers[j], color=:black)
                  for j in eachindex(models)]
model_labels = [name for (name, plasma) in models]

Legend(fig[1:length(particles), 2],
    [frequency_elements, model_elements],
    [frequency_labels, model_labels],
    ["ω / Ωₑ,eq", "Density model"],
)

resize_to_layout!(fig)
fig
