using AURORA
using Dates
using Printf
using LinearAlgebra

## Standard set-up
ref = LTPReference(:sodankyla)
conditions = StormConditions(DateTime("2020-12-21T02:00:00"), 2.0, -28.0, 0.0, 2.0)
magnetic_field = TsyganenkoMagneticField(conditions)
fieldline = StationFieldLine(magnetic_field, ref.location)

density_denton = DentonDensity(fieldline; extrapolated=false)
density_hybrid = HybridDensity(fieldline, conditions, ref)
density_denton_extrapolated = DentonDensity(fieldline; extrapolated=true)

plasma_denton = PlasmaState(density_denton)
plasma_hybrid = PlasmaState(density_hybrid)
plasma_denton_extrapolated = PlasmaState(density_denton_extrapolated)

r = fieldline.rs ./ RE
ratio = plasma_hybrid.n_e ./ plasma_denton_extrapolated.n_e


particle = ParticleState(30e3, -cos(deg2rad(1.5)), fieldline)
wave = WaveState(
    ChirpModulation(plasma, 0.2),
    ConstantAmplitude(100e-12),
    plasma,
    fieldline
)
