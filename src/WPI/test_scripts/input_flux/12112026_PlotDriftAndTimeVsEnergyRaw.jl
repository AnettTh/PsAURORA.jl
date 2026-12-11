using AURORA
using JLD2
using Dates
using CairoMakie

##
file = "data/EnergyTimePosition/2026-12-10_082844.jld2"
precipitated = load_precipitated(file; keep=(), flatten=true)
params = load(file, "params")

# Plain vectors, one entry per precipitated sample
dx = precipitated.east            # [km] east of the station
E = precipitated.E ./ 1e3         # [keV]
t = precipitated.t                # [s] from the earliest arrival in the file

##
fig = Figure(size=(800, 400))

Label(fig[0, 1:2], text="Energy as a function of east drift and time-of-arrival",
      font=:bold, fontsize=16)

ax1 = Axis(fig[1, 1], xlabel="dx [km]", ylabel="E [keV]")
scatter!(ax1, dx, E, markersize=4, alpha=0.5, color="#E69F00")

ax2 = Axis(fig[1, 2], xlabel="t [s]")
scatter!(ax2, t, E, markersize=4, alpha=0.5, color="#E69F00")

linkyaxes!(ax1, ax2)
hideydecorations!(ax2, grid=false)

ylims!(ax1, 7, 40)
xlims!(ax1, 0, maximum(dx))
xlims!(ax2, 0, maximum(t))
fig

save("src/WPI/test_scripts/input_flux/figures/11302026_DriftAndTimeVsEnergy.png", fig)
