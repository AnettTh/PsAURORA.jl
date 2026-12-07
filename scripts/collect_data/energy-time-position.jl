using AURORA
using Dates

## Make storage for the data, name file with some characteristic, or add to notes!
outfile = "data/12072026_EnergyTimePosition/WPI.jld2"
notes = "...Describe the run..."

## Grids with TOF(E, μ0, ω, Ψ0) = (150, 3, 150, 4)
E_grid = range(7e3, 40e3, length=10)#150)
α0_grid = [1.5]#, 1.5, 5.0]
ω_fracs = [0.1]#range(0.1, 0.5, length=150)
Ψ0_grid = range(0, 2π, length=12)#5)[1:end-1]


## Define the storm conditions
t = DateTime("2020-12-21T02:00:00")
condition = StormConditions(t; pdyn=2.0, dst=-28.0, byimf=0.0, bzimf=2.0)
station = :sodankyla

## Define the other variables
run_wave_particle_interaction(
    outfile;
    E = E_grid,
    α0 = α0_grid,
    ω_frac = ω_fracs,
    Ψ0 = Ψ0_grid,
    condition = condition,
    station = station,
    duct_enhancement=0.0,
    chirp_duration=0.2,
    Bw=100e-12,
    n=1,
    notes=notes
)
