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

ω_frac = 0.1

chirp_duration = 0.2
B_w = 100e-12
Ψ0 = 0.0

## Set storm conditions
condition = StormConditions(t, pdyn, dst, byimf, bzimf)

## Make magentic field and field line
magnetic_field = TsyganenkoMagneticField(condition)
fieldline = StationFieldLine(magnetic_field, station)

## Define particle
particle = ParticleState(E, -cos(deg2rad(α0)), fieldline)

## Define the density and plasma
density = DentonDensity(fieldline)
plasma = PlasmaState(density)

## Define the wave
modulation = ChirpModulation(plasma, chirp_duration)
amplitude = ConstantAmplitude(B_w)
wave = WaveState(modulation, amplitude, plasma, fieldline; Ψ0=Ψ0)

## Frequencies to evaluate
ω = ω_frac * minimum(plasma.Ω_e)

boris = [boris_mover(particle, fieldline, wave; ω=ω) for wave in waves]
#boris = boris_mover(particle, fieldline, wave; ω=ω)
wpi = [wave_particle_interaction(ω, particle, fieldline, plasma; wave=wave) for wave in waves]


##
params = (
    duct_enhancement = duct_enhancement,
    station          = station,
    α0               = α0,
    t                = string(t),
    pdyn             = pdyn,
    dst              = dst,
    byimf            = byimf,
    bzimf            = bzimf,
    ps               = magnetic_field.ps,
    Ω_eq             = minimum(plasma.Ω_e),
    L_Denton_bin     = density.L_Denton_bin,
    R_max            = density.R_max,
    ω_frac           = ω_frac,
    a_Bw             = amplitude.Bw,
    chirp_duration   = modulation.t_duration,
)

jldsave(name;
    TOF,
    FP,
    FP_enu,
    α_FP,
    E_grid=collect(E_grid),
    Ψ0_grid,
    params,
)
