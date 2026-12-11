using AURORA
using CairoMakie
using ProgressMeter
using Dates

## Define configuration
duct_enhancement = 0.0
station = :sodankyla

## Set-up
t = DateTime("2020-12-21T02:00:00")
ref = LTPReference(:sodankyla)
conditions = StormConditions(t, 2.0, -28.0, 0.0, 2.0)

tsyg = TsyganenkoMagneticField(conditions)
dipole = DipoleMagneticField()

fieldline_tsyg = StationFieldLine(tsyg, ref.location)
fieldline_dipole = StationFieldLine(dipole, ref.location, t)

## Define the particles
α0 = 1.5
μ0 = -cos(deg2rad(α0))
E = 10822.77245971524
ω_frac = 0.1
φ0 = 0.0

particle_tsyg = ParticleState(E, μ0, fieldline_tsyg)
particle_dipole = ParticleState(E, μ0, fieldline_dipole)

## Define the plasmas
density_tsyg = DentonDensity(fieldline_tsyg)
density_dipole = DentonDensity(fieldline_dipole)

plasma_tsyg = PlasmaState(density_tsyg)
plasma_dipole = PlasmaState(density_dipole)

## Define a wave
amplitude = ConstantAmplitude(100e-12)
Ψ0_grid = range(0, 2π, length=5)[1:end-1]
waves_tsyg = [WaveState(
    ChirpModulation(plasma_tsyg, 0.2),
    amplitude,
    plasma_tsyg,
    fieldline_tsyg;
    Ψ0=Ψ0
) for Ψ0 in Ψ0_grid]

waves_dipole = [WaveState(
    ChirpModulation(plasma_dipole, 0.2),
    amplitude,
    plasma_dipole,
    fieldline_dipole;
    Ψ0=Ψ0
) for Ψ0 in Ψ0_grid]

## Run Boris-mover (skip particles without resonance)
results_tsyg = Vector{Any}(nothing, length(Ψ0_grid))
results_dipole = Vector{Any}(nothing, length(Ψ0_grid))

@showprogress for i in eachindex(waves_tsyg)
    results_tsyg[i] = boris_mover(
        particle_tsyg,
        fieldline_tsyg,
        waves_tsyg[i];
        ω=ω_frac*plasma_tsyg.Ω_e_eq,
        store_trajectory=true,
        φ0=φ0,
    )
    results_dipole[i] = boris_mover(
        particle_dipole,
        fieldline_dipole,
        waves_dipole[i];
        ω=ω_frac*plasma_dipole.Ω_e_eq,
        store_trajectory=true,
        φ0=φ0)
end


## Make colorscale
colors = ["#E69F00", "#56B4E9", "#009E73", "#0072B2", "#D55E00", "#CC79A7"]

# Plot every nth energy, or specific indices
plot_indices = 1:length(Ψ0_grid)

function plot_pitchangle!(ax, results, Ψ0_grid, colors)
    for i in eachindex(Ψ0_grid)
        isnothing(results[i]) && continue
        r = results[i]
        α = replace(rad2deg.(r.α), 0.0 => NaN)
        lines!(ax, r.t, α;
            color = colors[i],
            label = "$(round(Ψ0_grid[i]/π, digits=1))π")
    end
end

## Pitch-angle plot
fig = Figure(size=(900, 600)) #1200, 450))

Label(fig[0, :], "Pitch-angle evolution for $(station) at $(t)";
    fontsize  = 18,
    font      = :bold,
    tellwidth = false,
)

ax_tsyg = Axis(fig[2, 1], xlabel = "t [s]", ylabel = "α [°]", title = "Tsyganenko")
ax_dipole = Axis(fig[1, 1], xlabel = "t [s]", ylabel = "α [°]", title = "Dipole")

scatter!(ax_tsyg, [NaN], [NaN], label="Ψ₀", color=:transparent)

plot_pitchangle!(ax_tsyg, results_tsyg, Ψ0_grid, colors)
plot_pitchangle!(ax_dipole, results_dipole, Ψ0_grid, colors)

## Add info to Legend
info = [
    "bzimf = $(conditions.bzimf) nT",
    "dst = $(conditions.dst) nT",
    "α₀ = $(round(rad2deg(acos(-μ0)), digits=1))°",
    "E = $(E / 1e3) keV"
]

for i in info
    lines!(ax_tsyg, [NaN], [NaN]; color=:transparent, label=i)
end

linkaxes!(ax_tsyg, ax_dipole)
hidexdecorations!(ax_dipole; grid=false)
Legend(fig[1:2, 2], ax_tsyg)


#save("src/WPI/test_scripts/pitch_angle/figures/11192026_CompareAlphaEvolution_DifferentPsi.png", fig)
ylims!(ax_tsyg, -0.1, 20.0)
xlims!(ax_tsyg, 0.1, 0.5)
#save("src/WPI/test_scripts/pitch_angle/figures/11192026_CompareAlphaEvolution_DifferentPsi_zoomed.png", fig)
