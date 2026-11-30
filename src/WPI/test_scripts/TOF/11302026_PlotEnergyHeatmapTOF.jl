using AURORA
using JLD2
using CairoMakie
using Dates

##
@load "src/WPI/data/11-26-2026/energy-time-position.jld2" TOF E_grid ω_frac α_grid params
## Make Figure
fig = Figure(size=(700,500))
ax = Axis(
    fig[1,1],
    xlabel="ω/Ωₑ",
    ylabel="E [keV]",
    title="Time-of-flight for $(params.station) at $(params.time))"
)
TOF_used = TOF[:, 1, :, 1]      # assumed [E, ω]

nα = length(α_grid)

ω_pts = [ω for E in E_grid, ω in ω_frac]
E_pts = [E for E in E_grid, ω in ω_frac]

# One shared color range, so the panels are comparable
crange = extrema(filter(>(0), vec(TOF[:, 1:nα, :, 1])))

##
fig = Figure(size=(1000, 400))
Label(fig[0, 1:nα], "Time-of-flight for $(params.station) at $(params.time)"; fontsize=18, font=:bold)

axs = Axis[]
for (j, α) in enumerate(α_grid)
    ax = Axis(fig[1, j];
        xlabel = "ω/Ωₑ",
        ylabel = j == 1 ? "E [keV]" : "",
        title  = "α₀ = $(α)°",
    )
    push!(axs, ax)

    TOF_α = TOF[:, j, :, 1]
    mask  = TOF_α .> 0
    scatter!(ax, ω_pts[mask], E_pts[mask] ./ 1e3;
        color      = TOF_α[mask],
        colormap   = :turbo,
        colorrange = crange,
    )
end

linkaxes!(axs...)
hideydecorations!.(axs[2:end], grid=false)
Colorbar(fig[1, nα+1]; colormap=:turbo, limits=crange, label="TOF [s]")
colgap!(fig.layout, 10)
xlims!(ax, 0.09, 0.51)
ylims!(ax, 7.5, 41)

save("src/WPI/test_scripts/TOF/figures/11302026_EnergyFrequencyTOF.png", fig)
