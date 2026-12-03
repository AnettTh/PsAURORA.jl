using AURORA
using CairoMakie
using ProgressMeter
using Dates
using JLD2

##
duct_enhancement = 0.0
station = :sodankyla

## Field, station line, particle and plasma
t = DateTime("2020-12-21T02:00:00")
magnetic_field = TsyganenkoMagneticField(t; pdyn=2.0, dst=-28.0, byimf=0.0, bzimf=2.0)
fieldline = StationFieldLine(magnetic_field, LTPReference(station), t)

E_eV = 15e3
α0_grid = range(0.1, 15, length=150)
μ0_grid = -cosd.(α0_grid)
particles = [ParticleState(E_eV, μ0, fieldline) for μ0 in μ0_grid]

density = DentonDensity(fieldline)
plasma = PlasmaState(fieldline, density)

## Define the wave
amplitude = ConstantAmplitude(100e-12)
modulation = ChirpModulation(plasma.ω_lb[1], plasma.ω_lb[end], 0.2)

wave = WaveState(modulation, amplitude, plasma, fieldline)

## Choose frequencies to run for
ω_frac = range(0.1, 0.5, length=150)
ωs = ω_frac .* minimum(plasma.Ω_e)

## Calculate TOF
TOF = zeros(length(μ0_grid), length(ωs))
progress = Progress(length(particles))

Threads.@threads :greedy for i in eachindex(particles)
    TOF[i, :] = wave_particle_interaction(ωs, particles[i], fieldline, plasma; wave=wave).tof
    next!(progress)
end

## Save the results (right after the TOF loop)
outfile = "src/WPI/data/11-30-2026/AlphaHeatmapTOF.jld2"
mkpath(dirname(outfile))                     # JLD2 does not create folders

params = (
    # station and field
    station = station,
    time    = string(t),
    pdyn    = magnetic_field.pdyn,
    dst     = magnetic_field.dst,
    byimf   = magnetic_field.byimf,
    bzimf   = magnetic_field.bzimf,
    ps      = magnetic_field.ps,                 # [rad]

    # traced line
    r_eq  = fieldline.r_eq,                      # [m]
    ϕ_eq  = fieldline.ϕ_eq,                      # [rad]
    B_eq  = fieldline.B_eq,                      # [T]
    r_max = fieldline.r_max,                     # [m]

    # density and plasma
    duct_enhancement = duct_enhancement,
    L_Denton_bin     = density.L_Denton_bin,
    Ω_eq             = minimum(plasma.Ω_e),      # [rad/s]

    # wave
    chirp_ω0       = modulation.ω0,              # [rad/s]
    chirp_ω1       = modulation.ω1,
    chirp_duration = modulation.t_duration,      # [s]
    Bw             = amplitude.Bw,               # [T]
    Ψ0             = wave.Ψ0,                    # [rad], random if not set in WaveState

    # particles
    E_eV = E_eV,

    axes  = "TOF: [α0, ω]",
    notes = "TOF [s]: NaN = no resonance, 0.0 = bounced. α0 in degrees at the magnetic equator. " *
            "Only n = 1 interacts in the mover.",
)

jldsave(outfile;
    TOF,
    α0_grid = collect(α0_grid),                  # [°]
    μ0_grid = collect(μ0_grid),
    ω_frac  = collect(ω_frac),                   # fraction of Ω_eq
    ωs      = collect(ωs),                       # [rad/s]
    params,
)

##
@load "src/WPI/data/11-30-2026/AlphaHeatmapTOF.jld2"

# Filter
ωs = [ω for α in α0_grid, ω in ω_frac]
αs = [α for α in α0_grid, ω in ω_frac]
precipitated = isfinite.(TOF) .& (TOF .> 0)

## Make Figure
fig = Figure(size=(550,300))
ax = Axis(
    fig[1,1],
    xlabel="ω/Ωₑ",
    ylabel="α [°]",
    title="Time-of-flight for $(params.station) station at $(params.time), E = $((params.E_eV) / 1e3) keV"
)
sc = scatter!(ax, ωs[precipitated], αs[precipitated]; color=TOF[precipitated], colormap=:turbo)
#hm = heatmap!(ax, ω_frac, α0_grid, TOF'; colormap=:turbo, colorrange=(2.5,4.3))
Colorbar(fig[1,2], sc; label="TOF [s]")
##
save("src/WPI/test_scripts/TOF/figures/11302026_AlphaFrequencyTOF.png", fig)
