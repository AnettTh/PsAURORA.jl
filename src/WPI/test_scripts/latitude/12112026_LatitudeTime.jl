using AURORA
using CairoMakie
using Dates
using JLD2
using Printf

# TODO: Adjust to the new file-structure
file = "data/EnergyTimePosition/2026-12-15_093325.jld2"     # your test file
data = load(file)
setup = setup_from_params(data["params"])

# All precipitated combinations
cases = list_cases(data; outcome=:precipitated)

println("$(length(cases)) precipitated samples")
selected = filter(case -> 6e3 ≤ case.E ≤ 41e3, cases)
selected = selected[1:min(4, length(selected))]

for (k, case) in enumerate(selected)
    @printf("%3d: E = %5.1f keV, α₀ = %4.1f°, ω = %.2f Ωₑ, Ψ₀ = %3.0f°, φ₀ = %3.0f°, TOF = %.4f s\n",
            k, case.E / 1e3, case.α0, case.ω_frac, rad2deg(case.Ψ0), rad2deg(case.φ0),
            case.TOF)
end

cs = [build_case(case, setup) for case in selected]

results = []
for (case, c) in zip(selected, cs)
    result = boris_mover(
        c.particle,
        setup.fieldline,
        c.wave;
        ω=c.ω,
        φ0=case.φ0,
        store_trajectory=true,
    )
    push!(results, result)
end

t_ref = global_time_reference(data)

## Latitude against time, coloured by energy
E_keV_cases = [case.E / 1e3 for case in selected]
E_unique = sort(unique(E_keV_cases))
color_of_energy(E) = my_6_favorite_colors[findfirst(==(E), E_unique)]

fig = Figure(size=(600, 300))

Label(fig[0, 1:2], text="Latitudinal evolution in time", fontsize=16, font=:bold)

ax_mover = Axis(fig[1, 1]; xlabel="Time-of-flight [s]", ylabel="λ [°]")
ax_common = Axis(fig[1, 2]; xlabel="Relative time [s]")

for (k, result) in enumerate(results)
    # Every 100th point is plenty for a line plot
    idx = 1:100:size(result.position, 1)

    x = result.position[idx, 1]
    y = result.position[idx, 2]
    z = result.position[idx, 3]
    λ = asind.(z ./ sqrt.(x .^ 2 .+ y .^ 2 .+ z .^ 2))

    t_mover = result.t[idx]
    t_common = t_mover .+ (selected[k].TOF - result.t[end]) .- t_ref

    color = color_of_energy(E_keV_cases[k])
    lines!(ax_mover, t_mover, λ; color=color)
    lines!(ax_common, t_common, λ; color=color)
end
legend_lines = [LineElement(color=color_of_energy(E)) for E in E_unique]
legend_labels = [@sprintf("%.1f keV", E) for E in E_unique]
axislegend(ax_mover, legend_lines, legend_labels; position=:rb, framevisible=true)
linkyaxes!(ax_mover, ax_common)
hideydecorations!(ax_common; grid=false)
#save("src/WPI/test_scripts/latitude/figures/12112026_LatitudeTimeEvolution.png", fig)
