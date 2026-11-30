using AURORA
using JLD2
using CairoMakie
using Dates

##
@load "src/WPI/data/11-26-2026/energy-time-position.jld2" E_grid ω_frac α_grid params fp_enu

nα = length(α_grid)
ω_pts = [ω for E in E_grid, ω in ω_frac]
E_pts = [E for E in E_grid, ω in ω_frac]

fp_east = fp_enu[1, :, :, :, 1] ./ 1e3     # [E, α, ω]
valid   = TOF[:, :, :, 1] .> 0       # precipitated particles only

# Color limits: lowest and highest drift among plotted points, shared by all panels
crange = extrema(fp_east[valid])

fig = Figure(size=(1000, 400))
Label(fig[0, 1:nα], "Eastward drift for $(params.station) at $(params.time)"; fontsize=18, font=:bold)

axs = Axis[]
for (j, α) in enumerate(α_grid)
    ax = Axis(fig[1, j];
        xlabel = "ω/Ωₑ",
        ylabel = j == 1 ? "E [keV]" : "",
        title  = "α₀ = $(α)°",
    )
    push!(axs, ax)

    FP_α = fp_east[:, j, :]
    mask = valid[:, j, :]
    scatter!(ax, ω_pts[mask], E_pts[mask] ./ 1e3;
        color      = FP_α[mask],
        colormap   = :turbo,
        colorrange = crange,
    )
end

linkaxes!(axs...)
hideydecorations!.(axs[2:end], grid=false)
Colorbar(fig[1, nα+1]; colormap=:turbo, limits=crange, label="East [km]")
colgap!(fig.layout, 15)
xlims!(axs[1], 0.09, 0.51)
ylims!(axs[1], 7.5, 41)
save("src/WPI/test_scripts/footpoint/figures/11302026_EnergyFrequencyFP.png", fig)
