using AURORA
using JLD2
using Printf
using Statistics

## Load
file = "data/EnergyTimePosition/2026-12-10_082844.jld2"
data = load(file)
TOF = data["TOF"]                                  # [E, α0, ω, Ψ0, φ0]
Ψ0_grid = data["Ψ0_grid"]
φ0_grid = data["φ0_grid"]

# Every precipitated sample, with all its grid values
precipitated = load_precipitated(file; keep=(:E, :α0, :ω, :Ψ0, :φ0), flatten=true)
n_precip = length(precipitated.t)
@printf("Precipitated samples: %d of %d resonant\n", n_precip, count(!isnan, TOF))

#------------------------------------------------------------------------------------------
## 1. Number of precipitated samples per phase value
#------------------------------------------------------------------------------------------
# χ² against an even split; with 4 phase values (3 degrees of freedom), χ² > 7.81 means
# the counts are unlikely (< 5 %) to come from an even split by chance
function print_counts(name, values, sample_values, TOF_slices)
    k = length(values)
    counts = [count(==(v), sample_values) for v in values]
    expected = sum(counts) / k
    χ2 = sum((counts .- expected) .^ 2 ./ expected)

    println("\n$name:")
    for (i, v) in enumerate(values)
        n_resonant = count(!isnan, TOF_slices[i])
        @printf("  %s = %5.0f°: %4d precipitated (%.2f %% of %d resonant)\n",
                name, rad2deg(v), counts[i], 100 * counts[i] / max(n_resonant, 1),
                n_resonant)
    end
    @printf("  χ² = %.2f with %d degrees of freedom\n", χ2, k - 1)
    return nothing
end

TOF_per_Ψ = [TOF[:, :, :, i, :] for i in eachindex(Ψ0_grid)]
TOF_per_φ = [TOF[:, :, :, :, i] for i in eachindex(φ0_grid)]
print_counts("Ψ₀", Ψ0_grid, precipitated.Ψ0, TOF_per_Ψ)
print_counts("φ₀", φ0_grid, precipitated.φ0, TOF_per_φ)

#------------------------------------------------------------------------------------------
## 2. Precipitated samples for every (Ψ₀, φ₀) combination
#------------------------------------------------------------------------------------------
println("\nPrecipitated per (Ψ₀ rows, φ₀ columns):")
print("          ")
for φ in φ0_grid
    @printf("%7.0f°", rad2deg(φ))
end
println()
for Ψ in Ψ0_grid
    @printf("  %5.0f°: ", rad2deg(Ψ))
    for φ in φ0_grid
        n = count((precipitated.Ψ0 .== Ψ) .& (precipitated.φ0 .== φ))
        @printf("%8d", n)
    end
    println()
end

#------------------------------------------------------------------------------------------
## 3. TOF and footpoint per phase, relative to the median of each (E, α₀, ω) group
#------------------------------------------------------------------------------------------
# Median of a quantity within each (E, α₀, ω) group, for every sample
function group_median(values)
    medians = similar(values)
    keys_ = [(precipitated.E[k], precipitated.α0[k], precipitated.ω_frac[k])
             for k in eachindex(values)]
    for key in unique(keys_)
        in_group = [keys_[k] == key for k in eachindex(values)]
        medians[in_group] .= median(values[in_group])
    end
    return medians
end

residual_t = precipitated.t .- group_median(precipitated.t)                # [s]
residual_east = precipitated.east .- group_median(precipitated.east)       # [km]
residual_north = precipitated.north .- group_median(precipitated.north)    # [km]

function print_residuals(name, values, sample_values)
    println("\nResiduals per $name (mean ± std, relative to the (E, α₀, ω) median):")
    for v in values
        in_phase = sample_values .== v
        n = count(in_phase)
        if n < 2
            @printf("  %s = %5.0f°: too few samples (%d)\n", name, rad2deg(v), n)
            continue
        end
        @printf("  %s = %5.0f°: Δt = %+8.2f ± %6.2f ms, ",
                name, rad2deg(v),
                1e3 * mean(residual_t[in_phase]), 1e3 * std(residual_t[in_phase]))
        @printf("Δeast = %+7.3f ± %.3f km, Δnorth = %+7.3f ± %.3f km (n = %d)\n",
                mean(residual_east[in_phase]), std(residual_east[in_phase]),
                mean(residual_north[in_phase]), std(residual_north[in_phase]), n)
    end
    return nothing
end

print_residuals("Ψ₀", Ψ0_grid, precipitated.Ψ0)
print_residuals("φ₀", φ0_grid, precipitated.φ0)

# For comparison: the overall spread within the (E, α₀, ω) groups
@printf("\nOverall spread within groups: t %.2f ms, east %.3f km, north %.3f km\n",
        1e3 * std(residual_t), std(residual_east), std(residual_north))
