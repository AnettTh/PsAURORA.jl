using CairoMakie
using Printf

runs = [
    (folder="data/12032026_T10keV/window1_dx0.38_a1.5", dx=0.38, α=1.5),
    (folder="data/12032026_T10keV/window2_dx0.8_a1.5",  dx=0.8,  α=1.5),
    (folder="data/12032026_T10keV/window3_dx1.22_a1.5", dx=1.22, α=1.5),
    (folder="data/12032026_T10keV/window4_dx1.64_a1.5", dx=1.64, α=1.5),
    (folder="data/12032026_T10keV/window5_dx2.06_a1.5", dx=2.06, α=1.5)
]

##
fig = Figure(size=(600, 400))
ax = Axis(fig[1, 1]; xlabel="time [s]", ylabel="I₆₇₃₀ / I₇₇₇₄", title="Column emission ratio")
colors = ["#E69F00", "#56B4E9", "#009E73", "#0072B2", "#D55E00", "#CC79A7"]

for (i, run) in enumerate(runs)
    ce = load_column_excitation(run.folder)

    # Ratio only where both are above a small fraction of their maximum
    ok = (ce.I_6730 .> 1e-3 * maximum(ce.I_6730)) .& (ce.I_7774 .> 1e-3 * maximum(ce.I_7774))
    ratio = ifelse.(ok, ce.I_6730 ./ ce.I_7774, NaN)

    lines!(ax, ce.t, ratio; color=colors[i], linewidth=2, label="dx = $(run.dx) km")
end
axislegend(ax; position=:lt)
save("src/input/test_scripts/full_run/figures/12032026_10keV/EmissionRatio.png", fig)

## Animate ratio as a function of position as time passes
ces = [load_column_excitation(run.folder) for run in runs]
dx  = [run.dx for run in runs]
ts  = ces[1].t

# [position, time] matrices, NaN where an emission is too weak to give a ratio
I6730 = reduce(hcat, [ce.I_6730 for ce in ces])'      # [position, time]
I7774 = reduce(hcat, [ce.I_7774 for ce in ces])'
ok    = (I6730 .> 1e-3 * maximum(I6730)) .& (I7774 .> 1e-3 * maximum(I7774))
ratio = ifelse.(ok, I6730 ./ I7774, NaN)

# Fixed y-limits from all frames, so the axis does not jump
rvals = filter(isfinite, vec(ratio))
ylo, yhi = extrema(rvals)
pad = 0.05 * (yhi - ylo)

pts    = Observable(Point2f[])
t_text = Observable("")

fig = Figure(size=(600, 400))
ax = Axis(fig[1, 1]; xlabel="dx [km]", ylabel="I₆₇₃₀ / I₇₇₇₄", title="Column emission ratio")
scatterlines!(ax, pts; color="#0072B2", linewidth=2, markersize=10)
text!(ax, 0.02, 0.96; text=t_text, space=:relative, align=(:left, :top))
xlims!(ax, minimum(dx) - 0.2, maximum(dx) + 0.2)
ylims!(ax, ylo - pad, yhi + pad)

record(fig, "src/input/test_scripts/full_run/figures/12032026_10keV/EmissionRatio.gif",
       eachindex(ts); framerate=5) do k
    good = isfinite.(ratio[:, k])
    pts[]    = Point2f.(dx[good], ratio[good, k])
    t_text[] = @sprintf("t = %.2f s", ts[k])
end


##
fig = Figure(size=(700, 400))
ax = Axis(fig[1, 1]; xlabel="dx [km]", ylabel="time [s]", title="Column emission ratio I₆₇₃₀ / I₇₇₇₄")
hm = heatmap!(ax, dx, ts, ratio;              # ratio is [position, time], so DON'T transpose it [time, position]
              colormap=:viridis, nan_color=:black)
Colorbar(fig[1, 2], hm; label="I₆₇₃₀ / I₇₇₇₄")
fig
