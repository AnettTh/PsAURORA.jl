using AURORA
using JLD2
using Dates
using CairoMakie

##
#@load "src/WPI/data/11-25-2026/energy-time-position.jld2"
@load "src/WPI/data/11-26-2026/energy-time-position.jld2"


## Footpoint east offset, shape [E, μ, ω, Ψ₀], in m
dx_all  = fp_enu[1, :, :, :, :]
E_grid_ = collect(E_grid)                                    # [eV]

# Energy with the same shape as dx_all
E_all = repeat(E_grid_, 1, size(dx_all, 2), size(dx_all, 3), size(dx_all, 4))

# Precipitated runs only: finite footpoint and a real arrival time (0.0 = bounced, NaN = no resonance)
valid = @. isfinite(dx_all) & isfinite(TOF) & (TOF > 0)

# Flat vectors from the same mask, so entry i belongs to the same run
dx  = dx_all[valid]
E   = E_all[valid]
tof = TOF[valid]
t   = tof .- minimum(tof)
##
fig = Figure(size=(800, 400))

Label(fig[0, 1:2], text="Energy as a function of east drift and time-of-arrival", font=:bold, fontsize=16)

ax1 = Axis(fig[1,1], xlabel="dx [km]", ylabel="E [keV]")
sc1 = scatter!(ax1, dx ./ 1e3, E ./ 1e3, markersize=4, alpha=0.5, color="#E69F00")

ax2 = Axis(fig[1,2], xlabel="t [s]")
sc2 = scatter!(ax2, t, E ./ 1e3, markersize=4, alpha=0.5, color="#E69F00")

linkyaxes!(ax1, ax2)
hideydecorations!(ax2, grid = false)

ylims!(ax1, 7, 40)
xlims!(ax1, 0, maximum(dx ./ 1e3))
xlims!(ax2, 0, maximum(t))

save("src/WPI/test_scripts/input_flux/figures/11302026_DriftAndTimeVsEnergy.png", fig)
