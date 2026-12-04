using AURORA
using CairoMakie
using NCDatasets
using Dates

## The runs to show: one row each
runs = [
    (folder="data/12032026_T10keV/window1_dx0.38_a1.5", dx=0.38, α=1.5),
    (folder="data/12032026_T10keV/window2_dx0.8_a1.5",  dx=0.8,  α=1.5),
    (folder="data/12032026_T10keV/window3_dx1.22_a1.5", dx=1.22, α=1.5),
    (folder="data/12032026_T10keV/window4_dx1.64_a1.5", dx=1.64, α=1.5),
    (folder="data/12032026_T10keV/window5_dx2.06_a1.5", dx=2.06, α=1.5)
]
t = DateTime("2020-12-21T02:00:00")
beams = 1

n_rows = length(runs)
fig = Figure(size=(1100, 280 * n_rows + 80))
Label(fig[0, 1:5], "Sodankyla $t", fontsize=20, font=:bold, tellwidth=false)

axes_vol = Axis[]
axes_col = Axis[]
axes_in  = Axis[]
hms_vol  = []
hms_in   = []

# Looks pretty for the input flux
colorrange_in=(3e12, 2e13)

## Build one row per run
for (r, run) in enumerate(runs)
    is_top    = r == 1
    is_bottom = r == n_rows

    ## Volume excitation
    volume_excitation = load_volume_excitation(run.folder)
    ax1 = Axis(fig[r, 1];
        xlabel = is_bottom ? "time [s]" : "",
        ylabel = "height [km]",
        title  = is_top ? "Volume excitation rate" : "")
    hm1 = plot_excitation!(ax1, volume_excitation)
    Colorbar(fig[r, 2], hm1; label="Excitation rate")
    text!(ax1, 0.02, 0.95; text="dx = $(run.dx) km, α₀ = $(run.α)°",
          space=:relative, align=(:left, :top), color=:white, fontsize=12)

    ## Column excitation
    column_excitation = load_column_excitation(run.folder)
    ax2 = Axis(fig[r, 3];
        xlabel = is_bottom ? "time [s]" : "",
        ylabel = "Column emission rate [kR]",
        title  = is_top ? "Column excitation rate" : "",
        ytickformat = values -> [string(round(v / 1e3, digits=1)) for v in values],
    )
    plot_column_excitation!(ax2, column_excitation)
    is_top && axislegend(ax2; position=:lt)

    ## Input flux
    Ie_top = load_Ie_top(run.folder)
    ax3 = Axis(fig[r, 4];
        xlabel = is_bottom ? "time [s]" : "",
        ylabel = "Energy [keV]",
        title  = is_top ? "Input flux" : "",
        ytickformat = values -> [string(round(v / 1e3, digits=1)) for v in values],
    )
    hm3 = plot_input!(
        ax3,
        Ie_top;
        beams=beams,
        lowclip=:black,
        colormap=:turbo,
        colorrange=colorrange_in,
    )
    Colorbar(fig[r, 5], hm3; label="Flux [e⁻/m²/s/eV/sr]")

    push!(axes_vol, ax1); push!(axes_col, ax2); push!(axes_in, ax3)
    push!(hms_vol, hm1);  push!(hms_in, hm3)
end

## One colour range per column, from the data actually plotted
function common_range(hms; floor_decades=nothing)
    vals = reduce(vcat, [filter(x -> isfinite(x) && x > 0, vec(hm[3][])) for hm in hms])
    hi = maximum(vals)
    lo = isnothing(floor_decades) ? minimum(vals) : hi / 10.0^floor_decades
    return (lo, hi)
end

range_vol = common_range(hms_vol; floor_decades=4)
#range_in  = common_range(hms_in;  floor_decades=4)

for hm in hms_vol; hm.colorrange = range_vol; end
#for hm in hms_in;  hm.colorrange = range_in;  end

## Same axes in every row, tick labels only on the bottom row
for axs in (axes_vol, axes_col, axes_in)
    linkaxes!(axs...)
    for ax in axs[1:end-1]
        hidexdecorations!(ax; grid=false)
    end
end

rowgap!(fig.layout, 8)
fig
