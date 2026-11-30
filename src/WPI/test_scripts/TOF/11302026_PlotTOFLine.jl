using AURORA
using CairoMakie
using ProgressMeter
using JLD2
using Dates

@load "src/WPI/data/11-26-2026/energy-time-position.jld2"

## Define the particles
iα = 3
α0 = α_grid[iα]

E_keV = collect(E_grid) ./ 1e3

## Choose frequencies to run for
ω_chosen = [0.1, 0.2, 0.3, 0.4, 0.5]                  # keV
iωs = [argmin(abs.(ω_frac .- ω)) for ω in ω_chosen]

## Calculate TOF
TOF_chosen = TOF[:, iα, iωs, :]

## Make the figure
fig = Figure(size=(900, 500))
ax = Axis(
    fig[1,1],
    xlabel="TOF [s]",
    ylabel="E [keV]",
    title="Time-of-flight with α = $(α0)°",
)

colors = ["#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7"]


for (i, iω) in enumerate(iωs)
    tof = replace(TOF_chosen[:, i, :], 0.0 => NaN)        # [E, Ψ₀]; bounced runs become NaN
    x   = vec(tof)                                        # E varies fastest
    y   = repeat(E_keV, size(tof, 2))                     # energy of each entry, same order
    scatter!(ax, x, y; color=colors[i],
        label="ω/Ωₑ = $(round(ω_frac[iω], digits=2))")
end

information = [
    "$(params.time)",
    "pdyn = $(params.pdyn)",
    "dst = $(params.dst)",
    "byimf = $(params.byimf)",
    "bzimf = $(params.bzimf)",
    "$(params.duct_enhancement) duct enhancement",
]
for i in eachindex(information)
    lines!(ax, [NaN], [NaN], label=information[i], color=:transparent)
end

Legend(fig[1,2], ax)


save("src/WPI/test_scripts/TOF/figures/11302026_TOFLine$(α0)°NonDucted.png", fig)


## Pitch angles and frequencies
nα = length(α_grid)
E_keV = collect(E_grid) ./ 1e3

ω_chosen = [0.1, 0.2, 0.3, 0.4, 0.5]                  # fractions of Ωₑ
iωs = [argmin(abs.(ω_frac .- ω)) for ω in ω_chosen]

colors = ["#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7"]

## Figure: one row per pitch angle
fig = Figure(size=(1000, 400))
panel_axes = Vector{Axis}(undef, nα)

Label(fig[0, 1:4], "Time-of-flight for $(params.station), $(params.time)";
    fontsize=16, font=:bold, tellwidth=false)

for iα in 1:nα
    ax = Axis(fig[1, iα];
        xlabel = "TOF [s]",
        ylabel = "E [keV]",
    )
    panel_axes[iα] = ax

    TOF_chosen = TOF[:, iα, iωs, :]                   # [E, chosen ω, Ψ₀]

    for (i, iω) in enumerate(iωs)
        tof = replace(TOF_chosen[:, i, :], 0.0 => NaN)    # bounced runs become NaN
        x   = vec(tof)
        y   = repeat(E_keV, size(tof, 2))
        scatter!(ax, x, y; color=colors[i],
            label="$(round(ω_frac[iω], digits=2))")
    end

    text!(ax, 0.02, 0.96;
        text     = "α = $(α_grid[iα])°",
        space    = :relative,          # 0 to 1 across the axis, independent of the data limits
        align    = (:left, :top),      # anchored at the label's upper left corner
        fontsize = 14,
    )
end

## Shared axes
linkaxes!(panel_axes...)
for iα in 2:nα
    hideydecorations!(panel_axes[iα]; grid=false)
end
colgap!(fig.layout, 10)

Legend(fig[1, nα+1], panel_axes[1], "ω/Ωₑ"; titleposition=:top, framevisible=false, titlefont=:regular)
save("src/WPI/test_scripts/TOF/figures/TOFLineNonDuctedSeveralAlpha.png", fig)
