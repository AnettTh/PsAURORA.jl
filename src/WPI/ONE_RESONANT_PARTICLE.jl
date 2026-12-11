using AURORA
using Dates
using JLD2
using LinearAlgebra
using Printf

## Find a precipitated sample in the data
file = "data/EnergyTimePosition/2026-12-10_082844.jld2"
data = load(file)
TOF = data["TOF"]                                       # [E, α0, ω, Ψ0, φ0]
params = data["params"]

idx = findfirst(x -> isfinite(x) && x > 0, TOF)
iE, iα, iω, iΨ, iφ = Tuple(idx)

E = data["E_grid"][iE]                  # [eV]
α0 = data["α0_grid"][iα]                # [°]
ω_frac = data["ω_fracs"][iω]
Ψ0 = data["Ψ0_grid"][iΨ]                # [rad]
φ0 = data["φ0_grid"][iφ]                # [rad]
@printf(
    "E = %.1f keV, α₀ = %.1f°, ω = %.2f Ωₑ, Ψ₀ = %.0f°, φ₀ = %.0f°, TOF = %.4f s\n",
    E / 1e3,
    α0,
    ω_frac,
    rad2deg(Ψ0),
    rad2deg(φ0),
    TOF[idx]
)

## Set-up from the parameters stored in the file
conditions = StormConditions(
    DateTime(params.t);
    pdyn=params.pdyn,
    dst=params.dst,
    byimf=params.byimf,
    bzimf=params.bzimf
)
magnetic_field = TsyganenkoMagneticField(conditions)
fieldline = StationFieldLine(magnetic_field, params.station)
density_model = DentonDensity(fieldline; duct_enhancement=params.duct_enhancement)
plasma = PlasmaState(density_model)

particle = ParticleState(E, -cosd(α0), fieldline)

wave = WaveState(
    ChirpModulation(plasma, params.chirp_duration),
    ConstantAmplitude(params.Bw),
    plasma,
    fieldline;
    Ψ0=Ψ0,
)

## Run the mover for that sample
ω = ω_frac * plasma.Ω_e_eq
result = boris_mover(particle, fieldline, wave; ω=ω, φ0=φ0)
