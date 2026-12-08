using AURORA
using Dates
using CairoMakie
using Printf

## Get the density
t = DateTime("2020-12-21T02:00:00")
condition = StormConditions(t; pdyn=2.0, dst=-28.0, byimf=0.0, bzimf=2.0)
station = :sodankyla
magnetic_field = TsyganenkoMagneticField(condition)
field_line = StationFieldLine(magnetic_field, station)
density_model = DentonDensity(field_line)


distribution  = SubtractedBiMaxwellian(
    N = electron_density(density_model, field_line.position_eq),
    T_parallel = 20e3,
    A = 0,
    α_lc = losscone_angle(field_line),
    Δ = 0.0,
    r = 2,
    M = 20
)


## Evaluate on a (v_parallel, v_perp) grid, in units of the parallel thermal speed
n_par = 400
n_perp = 300
v_par_grid = range(-3, 3, length=n_par) .* distribution.a_parallel     # [m/s]
v_perp_grid = range(0, 3, length=n_perp) .* distribution.a_parallel     # [m/s]

f_values = zeros(n_par, n_perp)          # [v_par, v_perp]
for i_par in 1:n_par
    for i_perp in 1:n_perp
        f_values[i_par, i_perp] = distribution(v_par_grid[i_par], v_perp_grid[i_perp])
    end
end

## Plot
fig = Figure(size=(600, 650))
ax = Axis(
    fig[1, 1];
    xlabel = "v∥ / a∥",
    ylabel = "v⊥ / a∥",
    aspect = DataAspect(),
    title = "Subtracted bi-Maxwellian at $(station) $(t)\n" *
    " Δ = $(distribution.Δ),  T∥ = $(distribution.T_parallel / 1e3) keV"
)

f_max = maximum(f_values)

##
f_plot = copy(f_values)
for i_par in 1:n_par
    for i_perp in 1:n_perp
        if f_plot[i_par, i_perp] ≤ 0
            f_plot[i_par, i_perp] = NaN
        end
    end
end

hm = heatmap!(
    ax,
    v_par_grid ./ distribution.a_parallel,
    v_perp_grid ./ distribution.a_parallel,
    f_plot;
    colormap = :turbo,
    colorscale = log10,
    colorrange = (f_max / 1e4, f_max),
)


Colorbar(fig[1, 2], hm; label = "f [s³/m⁶]", height = @lift Fixed($(pixelarea(ax.scene)).widths[2]))


##
α_lines_deg = [1.5, 5.0, 10.0, 30.0]
linestyles = [:dash, :dot, :solid, :dashdot]

v_ray = range(0, 3, length=100)                    # [a∥]
for (i, α_deg) in enumerate(α_lines_deg)
    lines!(ax, v_ray, v_ray .* tand(α_deg); color=:black,
           linestyle=linestyles[i], linewidth=2)
end

## Second axis: f along each ray as a function of energy
ax_E = Axis(fig[2, 1];
    xlabel = "E [keV]",
    ylabel = "Differential number flux [e⁻/m²/s/sr/eV]",
    xscale = log10,
    yscale = log10,
    xticks = ([10, 20, 30, 40], ["10", "20", "30", "40"]),
)

E_edges_plot   = E_edges_plot   = 10 .^ range(log10(7e3), log10(40e3), length=301)
E_centers_plot = sqrt.(E_edges_plot[1:end-1] .* E_edges_plot[2:end])
n_bins = length(E_centers_plot)

for (i, α_deg) in enumerate(α_lines_deg)
    Φ_ray = zeros(n_bins)
    for iE in 1:n_bins
        ΔE_bin = E_edges_plot[iE + 1] - E_edges_plot[iE]
        value = number_flux(E_edges_plot[iE], E_edges_plot[iE + 1],
                            deg2rad(α_deg), distribution) / ΔE_bin
        # Non-positive values cannot be shown on a log axis
        if value > 0
            Φ_ray[iE] = value
        else
            Φ_ray[iE] = NaN
        end
    end

    lines!(ax_E, E_centers_plot ./ 1e3, Φ_ray;
           linestyle=linestyles[i], color=:black, linewidth=2,
           label=@sprintf("α = %.1f°", α_deg))
end

axislegend(ax_E; position=:rb)
xlims!(ax_E, 7, 40)
ylims!(ax_E, 2e8, 1e9)

save("src/input/test_scripts/distributions/figures/12082026_DistributionAndFlux_T∥$(distribution.T_parallel/1e3)keV.png", fig)
