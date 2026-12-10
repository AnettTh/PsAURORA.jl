using AURORA
using Dates

## Output file and notes
timestamp = Dates.format(now(), "yyyy-mm-dd_HHMMSS")
outfile = "data/Trajectories/$(timestamp).jld2"
notes = "Purpose: Inspect full Boris trajectories with and without the wave."

## Cases: E [eV], α0 [°], ω_frac [Ωₑ,eq], Ψ0 [rad], φ0 [rad], wave on/off
cases = [
    (E=30e3, α0=1.5, ω_frac=0.3, Ψ0=0.0, φ0=0.0, wave_on=true),
    (E=30e3, α0=1.5, ω_frac=0.3, Ψ0=0.0, φ0=0.0, wave_on=false),
    #(E=20e3, α0=1.5, ω_frac=0.3, Ψ0=0.0, φ0=0.0, wave_on=true),
    #(E=40e3, α0=1.5, ω_frac=0.3, Ψ0=0.0, φ0=0.0, wave_on=true),
    #(E=20e3, α0=5.0, ω_frac=0.3, Ψ0=0.0, φ0=0.0, wave_on=true),
]

## Storm conditions
t = DateTime("2020-12-21T02:00:00")
condition = StormConditions(t; pdyn=2.0, dst=-28.0, byimf=0.0, bzimf=2.0)

## Run
run_particle_tracer(
    outfile;
    cases=cases,
    condition=condition,
    station=:sodankyla,
    same_start=true,
    notes=notes,
)
