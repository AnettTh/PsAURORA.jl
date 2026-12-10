using AURORA
using JLD2
using Dates
using CairoMakie
using Printf
using LinearAlgebra

## Load the file
file = "data/Trajectories/2026-12-10_093507.jld2"
data = load(file)

case1 = data["cases"][1]
case2 = data["cases"][2]

pos1 = data["case_1/position"]
pos2 = data["case_2/position"]

α1 = data["case_1/α"]
α2 = data["case_2/α"]

R1 = @. sqrt(pos1[:, 1]^2 + pos1[:, 2]^2 + pos1[:, 3]^2) / RE
R2 = @. sqrt(pos2[:, 1]^2 + pos2[:, 2]^2 + pos2[:, 3]^2) / RE
t1 = data["case_1/t"]
t2 = data["case_2/t"]


## Linear interpolation of y(t) onto new times (NaN outside the data)
function interpolate_linear(t, y, t_new)
    y_new = fill(NaN, length(t_new))
    for (k, tk) in enumerate(t_new)
        # Skip times outside the trajectory
        (tk < t[1] || tk > t[end]) && continue

        i = searchsortedlast(t, tk)
        if i == length(t)
            y_new[k] = y[end]
        else
            w = (tk - t[i]) / (t[i + 1] - t[i])
            y_new[k] = y[i] + w * (y[i + 1] - y[i])
        end
    end
    return y_new
end

## Common time grid, over the time both trajectories cover
t_common = range(0.0, min(t1[end], t2[end]), length=2000)

R1_common = interpolate_linear(t1, R1, t_common)
R2_common = interpolate_linear(t2, R2, t_common)
α1_common = interpolate_linear(t1, rad2deg.(α1), t_common)
α2_common = interpolate_linear(t2, rad2deg.(α2), t_common)

ΔR = R1_common .- R2_common          # wave on − wave off [RE]
Δα = α1_common .- α2_common          # wave on − wave off [°]

## Radius and pitch angle as functions of time
fig = Figure(size=(750, 500))

ax1 = Axis(fig[1, 1], xlabel="Time [s]", ylabel="R [RE]")
ax2 = Axis(fig[1, 2], xlabel="Time [s]", ylabel="α [°]")
ax3 = Axis(fig[2, 1], xlabel="Time [s]", ylabel="ΔR [RE]")
ax4 = Axis(fig[2, 2], xlabel="Time [s]", ylabel="Δα [°]")

lines!(ax1, t1, R1, color=my_6_favorite_colors[1], label="Wave on")
lines!(ax1, t2, R2, color=my_6_favorite_colors[2], label="Wave off")
lines!(ax1, [NaN], [NaN], color=my_6_favorite_colors[3], label="Difference")

lines!(ax2, t1, rad2deg.(α1), color=my_6_favorite_colors[1])
lines!(ax2, t2, rad2deg.(α2), color=my_6_favorite_colors[2])

lines!(ax3, t_common, ΔR, color=my_6_favorite_colors[3])
lines!(ax4, t_common, Δα, color=my_6_favorite_colors[3])

# Same time axis in all panels, time labels only on the bottom row
linkxaxes!(ax1, ax2, ax3, ax4)
hidexdecorations!(ax1; grid=false)
hidexdecorations!(ax2; grid=false)
rowsize!(fig.layout, 1, Relative(2/3))
rowsize!(fig.layout, 2, Relative(1/3))
axislegend(ax1, position=:rt)
fig
##
t_window = 0.7        # start of the middle window [s]
n_points = 30         # 3 gyrations at 10 steps per gyration

# Start index of each window: start, chosen time, end
starts1 = [1, searchsortedfirst(t1, t_window), length(t1) - n_points]
starts2 = [1, searchsortedfirst(t2, t_window), length(t2) - n_points]
titles = ["Start", "t = $(t_window) s", "End"]

fig = Figure(size=(1200, 450))

for panel in 1:3
    ax = Axis3(fig[1, panel]; aspect=:data, title=titles[panel],
               xlabel="x [km]", ylabel="y [km]", zlabel="z [km]")

    # Case 1
    i01 = starts1[panel]
    window1 = i01:(i01 + n_points)
    x1 = (pos1[window1, 1] .- pos1[i01, 1]) ./ 1e3
    y1 = (pos1[window1, 2] .- pos1[i01, 2]) ./ 1e3
    z1 = (pos1[window1, 3] .- pos1[i01, 3]) ./ 1e3
    lines!(ax, x1, y1, z1; color=t1[window1], colormap=:viridis, label="Wave-on")

    # Case 2
    i02 = starts2[panel]
    window2 = i02:(i02 + n_points)
    x2 = (pos2[window2, 1] .- pos2[i02, 1]) ./ 1e3
    y2 = (pos2[window2, 2] .- pos2[i02, 2]) ./ 1e3
    z2 = (pos2[window2, 3] .- pos2[i02, 3]) ./ 1e3
    lines!(ax, x2, y2, z2; color=t2[window2], colormap=:plasma, label="Wave-off")
end

fig
