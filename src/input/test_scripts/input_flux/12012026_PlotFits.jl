using AURORA
using JLD2
using CairoMakie

## Configuration
file   = "src/WPI/data/11-26-2026/energy-time-position.jld2"
onset  = :min
degree = 3
colors = ["#E69F00", "#56B4E9", "#009E73", "#D55E00", "#CC79A7"]

## Load the pitch angles and the common t = 0 once
data   = load(file)
α_deg  = data["α_grid"]
t_ref  = global_time_reference(data)
E_fine = range(minimum(data["E_grid"]), maximum(data["E_grid"]); length=200) ./ 1e3   # [keV]

## Figure: drift on the left, onset on the right, sharing the energy axis
fig = Figure(size=(600, 300))
ax1 = Axis(fig[1, 1]; xlabel="dx [km]", ylabel="E [keV]", title="East drift")
ax2 = Axis(fig[1, 2]; xlabel="t₀ [s]", title="Onset of arrival")
data = load(file)
for (iα, a) in enumerate(α_deg)
    dx_fit, t0_fit = load_drift_and_onset(data; iα=iα, onset=onset, degree=degree, t_ref=t_ref)
    c = colors[mod1(iα, length(colors))]

    lines!(ax1, dx_fit.(E_fine), E_fine; color=c, linewidth=2, label="$(a)°")
    lines!(ax2, t0_fit.(E_fine), E_fine; color=c, linewidth=2)
end

linkyaxes!(ax1, ax2)
hideydecorations!(ax2; grid=false)

Legend(fig[1, 3], ax1, "α₀"; framevisible=false, titlefont=:regular)
colgap!(fig.layout, 10)
save("src/input/test_scripts/input_flux/figures/12012026_dx_t0_fit.png", fig)
