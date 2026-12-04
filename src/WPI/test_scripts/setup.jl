using AURORA
using Dates

## All possible variables
t = DateTime("2020-12-21T02:00:00")
station = :sodankyla
pdyn = 2.0
dst = -28.0
byimf = 0.0
bzimf = 2.0

E = 39e3    # [eV]
α0 = 0.5    # [°]

duct_enhancement = 0.0

ω_frac = 0.1

chirp_duration = 0.2    # [s]
Bw = 100e-12            # [T]
Ψ0 = 0.0                # [rad]

n = 1

## Set storm conditions
condition = StormConditions(t, pdyn, dst, byimf, bzimf)

## Make magentic field and field line
magnetic_field = TsyganenkoMagneticField(condition)
fieldline = StationFieldLine(magnetic_field, station)

## Define particle
particle = ParticleState(E, -cos(deg2rad(α0)), fieldline)

## Define the density and plasma
density = DentonDensity(fieldline; duct_enhancement=duct_enhancement)
plasma = PlasmaState(density)

## Define the wave
modulation = ChirpModulation(plasma, chirp_duration)
amplitude = ConstantAmplitude(Bw)
wave = WaveState(modulation, amplitude, plasma, fieldline; Ψ0=Ψ0)

## Frequencies to evaluate
ω = ω_frac * minimum(plasma.Ω_e)

boris = boris_mover(particle, fieldline, wave; ω=ω)
wpi = wave_particle_interaction(ω, particle, fieldline, plasma; wave=wave, n=n)


##
params = (
    # Simulation specifics
    t                = string(t),
    station          = station,
    pdyn             = pdyn,
    dst              = dst,
    byimf            = byimf,
    bzimf            = bzimf,
    E                = E,
    α0               = α0,
    duct_enhancement = duct_enhancement,
    ω_frac           = ω_frac,
    chirp_duration   = modulation.t_duration,
    Bw               = amplitude.Bw,
    Ψ0               = Ψ0,
)

jldsave(name; wpi.TOF, wpi.FP, wpi.αFP, params)
