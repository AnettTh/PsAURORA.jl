using AURORA
using Dates
using Printf
using LinearAlgebra

## Standard set-up
ref = LTPReference(:sodankyla)
conditions = StormConditions(DateTime("2020-12-21T02:00:00"), 2.0, -28.0, 0.0, 2.0)
magnetic_field = TsyganenkoMagneticField(conditions)
fieldline = StationFieldLine(magnetic_field, ref.location)
density_model = DentonDensity(fieldline)

particle = ParticleState(30e3, -cos(deg2rad(1.5)), fieldline)
plasma = PlasmaState(density_model)

wave = WaveState(
    ChirpModulation(plasma, 0.2),
    ConstantAmplitude(100e-12),
    plasma,
    fieldline
)
