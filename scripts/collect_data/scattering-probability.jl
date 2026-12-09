using AURORA
using Dates

## Make storage for the data, name file with some characteristic, or add to notes!
timestamp = Dates.format(now(), "yyyy-mm-dd_HHMMSS")
outfile = "data/12072026_ScatteringProbability/$(timestamp).jld2"
notes = "Script for collecting a complete run of scattering probabilities, capturing a wide"*
       "\n    range of energies and initial pitch-angle for a sufficient amount of"*
       "\n    precipitated particles."

## Grids with TOF(E, μ0, ω, Ψ0) = (12, 250, 5, 40)
E_grid = [2e3, 3e3, 5e3, 7e3, 10e3, 15e3, 20e3, 30e3, 40e3, 50e3, 75e3, 100e3]
α0_grid = range(0.1, 15, length=250)
μ0_grid = -cosd.(α0_grid)
ω_fracs = [0.1, 0.2, 0.3, 0.4, 0.5]
Ψ0_grid = range(0, 2π, length=41)[1:end-1]
φ0_grid = range(0, 2π, length=5)[1:end-1]

## Define the storm conditions
t = DateTime("2020-12-21T02:00:00")
condition = StormConditions(t; pdyn=2.0, dst=-28.0, byimf=0.0, bzimf=2.0)
station = :sodankyla

## Define the other variables
run_wave_particle_interaction(
    outfile;
    E=E_grid,
    α0=α0_grid,
    ω_frac=ω_fracs,
    Ψ0=Ψ0_grid,
    φ0=φ0_grid,
    condition=condition,
    station=station,
    duct_enhancement=0.0,
    chirp_duration=0.2,
    Bw=100e-12,
    n=1,
    notes=notes
)
