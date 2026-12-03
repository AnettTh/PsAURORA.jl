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
pdyn=2.0
dst=-28.0
byimf=0.0
bzimf=2.0

conditions = StormConditions(t, station, pdyn, dst, byimf, bzimf)
magnetic_field = TsyganenkoMagneticField(conditions)
fieldline = StationFieldLine(magnetic_field, LTPReference(station), t)

E_eV = [7e3, 15e3, 40e3]
α0_grid = range(0.1, 15, length=150)
μ0_grid = -cosd.(α0_grid)
particles = [ParticleState(E, μ0, fieldline) for E in E_eV, μ0 in μ0_grid]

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
TOF = fill(NaN, length(E_eV), length(μ0_grid), length(ωs))      # [E, α0, ω]
progress = Progress(length(particles))

Threads.@threads :greedy for k in eachindex(particles)
    iE, iα = Tuple(CartesianIndices(particles)[k])
    TOF[iE, iα, :] = wave_particle_interaction(ωs, particles[k], fieldline, plasma; wave=wave).tof
    next!(progress)
end

## Save the results (right after the TOF loop)
outfile = "src/WPI/data/12-03-2026/AlphaHeatmapTOF.jld2"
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

    axes  = "TOF: [α0, ω]",
    notes = "TOF [s]: NaN = no resonance, 0.0 = bounced. α0 in degrees at the magnetic equator. " *
            "Only n = 1 interacts in the mover.",
)

jldsave(outfile;
    TOF,
    E_eV    = collect(E_eV),
    α0_grid = collect(α0_grid),                  # [°]
    μ0_grid = collect(μ0_grid),
    ω_frac  = collect(ω_frac),                   # fraction of Ω_eq
    ωs      = collect(ωs),                       # [rad/s]
    params,
)

##
@load "src/WPI/data/12-03-2026/EnergiesAlphaHeatmapTOF.jld2"   # TOF, E_eV, α0_grid, ω_frac, params

nE = length(E_eV)

# Grids with the same shape as one [α, ω] slice
ω_pts = [ω for α in α0_grid, ω in ω_frac]
α_pts = [α for α in α0_grid, ω in ω_frac]

# One shared colour range, so the panels are comparable (bounced = 0.0 and no resonance = NaN are skipped)
valid  = @. isfinite(TOF) & (TOF > 0)
crange = extrema(TOF[valid])

fig = Figure(size=(700, 500))
Label(fig[0, 1:nE], "Time-of-flight for $(params.station) at $(params.time)";
      fontsize=18, font=:bold, tellwidth=false)

axs = Axis[]
for (j, E) in enumerate(E_eV)
    ax = Axis(fig[1, j];
        xlabel = "ω/Ωₑ",
        ylabel = j == 1 ? "α₀ [°]" : "",
        title  = "E = $(E / 1e3) keV",
    )
    push!(axs, ax)

    TOF_E = TOF[j, :, :]                      # [α, ω]
    mask  = isfinite.(TOF_E) .& (TOF_E .> 0)
    scatter!(ax, ω_pts[mask], α_pts[mask];
        color      = TOF_E[mask],
        colormap   = :turbo,
        colorrange = crange,
        markersize = 5,
    )
end

linkaxes!(axs...)
hideydecorations!.(axs[2:end], grid=false)
Colorbar(fig[1, nE + 1]; colormap=:turbo, limits=crange, label="TOF [s]")
colgap!(fig.layout, 10)

xlims!(axs[1], 0.09, 0.51)
ylims!(axs[1], 0, 15.5)

save("src/WPI/test_scripts/TOF/figures/12032026_AlphaFrequencyTOF.png", fig)
fig
