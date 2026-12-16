using AURORA
using Dates

## Make storage for the data, name file with some characteristic, or add to notes!
timestamp = Dates.format(now(), "yyyy-mm-dd_HHMMSS")
outfile1 = "data/EnergyTimePosition/$(timestamp)_HYBRID.jld2"
outfile2 = "data/EnergyTimePosition/$(timestamp)_DENTON.jld2"
notes = "Comparing the current version of the Denton- and hybrid model for density, to
         figure out if the hybrid one is a better solution."


## Grids with TOF(E, μ0, ω, Ψ0)
E_grid = 10 .^ range(log10(7e3), log10(40e3), length=50)
α0_grid = [1.5, 3.0]
ω_fracs = range(0.1, 0.5, length=10)
Ψ0_grid = range(0, 2π, length=7)[1:end-1]
φ0_grid = range(0, 2π, length=7)[1:end-1]

## Define the storm conditions
t = DateTime("2020-12-21T02:00:00")
condition = StormConditions(t; pdyn=2.0, dst=-28.0, byimf=0.0, bzimf=2.0)
station = :sodankyla

## Define the other variables
run_wave_particle_interaction(
    outfile1;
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
    notes=notes,
    denton_density=false,
)

run_wave_particle_interaction(
    outfile2;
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
    notes=notes,
    denton_density=true,
)
