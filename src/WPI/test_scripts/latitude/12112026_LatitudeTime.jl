using AURORA
using Dates
using JLD2
using Printf


file = "data/EnergyTimePosition/2026-12-11_131819.jld2"     # your test file
data = load(file)
setup = setup_from_params(data["params"])

# All precipitated combinations
cases = list_cases(data; outcome=:precipitated)
println("$(length(cases)) precipitated samples")
for (k, case) in enumerate(cases)
    @printf("%3d: E = %5.1f keV, α₀ = %4.1f°, ω = %.2f Ωₑ, Ψ₀ = %3.0f°, φ₀ = %3.0f°, TOF = %.4f s\n",
            k, case.E / 1e3, case.α0, case.ω_frac, rad2deg(case.Ψ0), rad2deg(case.φ0),
            case.TOF)
end

cs = [build_case(case, setup) for case in cases]

results = []
for (case, c) in zip(cases, cs)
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

## Mirrored setup: a northward wave and a southward particle (same energy and angle)
wave_north = WaveState(setup.modulation, setup.amplitude, setup.plasma, setup.fieldline;
                       Ψ0=case.Ψ0, wave_direction=1)
particle_south = ParticleState(case.E, cosd(case.α0), setup.fieldline)      # μ₀ > 0: southward

res_north = point_of_resonance(c.ω, particle_south, setup.fieldline, setup.plasma, wave_north)
λ_north = rad2deg(res_north.λ)

## Latitude against time, coloured by energy
E_keV_cases = [case.E / 1e3 for case in cases]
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
    t_common = t_mover .+ (cases[k].TOF - result.t[end]) .- t_ref

    color = color_of_energy(E_keV_cases[k])
    lines!(ax_mover, t_mover, λ; color=color)
    lines!(ax_common, t_common, λ; color=color)
end
legend_lines = [LineElement(color=color_of_energy(E)) for E in E_unique]
legend_labels = [@sprintf("%.1f keV", E) for E in E_unique]
axislegend(ax_mover, legend_lines, legend_labels; position=:rb, framevisible=true)
linkyaxes!(ax_mover, ax_common)
hideydecorations!(ax_common; grid=false)
save("src/WPI/test_scripts/latitude/figures/12112026_LatitudeTimeEvolution.png", fig)
