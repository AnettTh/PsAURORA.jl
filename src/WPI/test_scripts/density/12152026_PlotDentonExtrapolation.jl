using CairoMakie

## Denton table
L_centers = [3.5, 3.9, 4.4, 4.9, 5.5, 6.2, 7.0, 7.8]
L_edges = [3.3, 3.7, 4.15, 4.65, 5.2, 5.85, 6.6, 7.4, 8.2]
n_e0_vals = [530.0, 380.0, 230.0, 140.0, 83.0, 39.0, 15.0, 7.7] * 1e6  # [m⁻³]
α_vals = [0.2, 0.4, 0.8, 0.9, 0.8, 1.3, 2.1, 1.6]

## Fit settings
degree_n = 2                 # polynomial degree for log₁₀(nₑ₀)
degree_α = 1                 # polynomial degree for α
L_max = 12.0                 # extrapolate up to this L
n_iterations = 1             # number of reweighting passes
n_sigma = 1                  # band half-width in standard deviations   # <<< NEW
scale_with_residuals = true  # scale band by √χ²_red                    # <<< NEW

## Local polynomial fit (x scaled to [-1, 1] over the fitted range)
struct LocalPolynomialFit
    c::Vector{Float64}
    x_min::Float64
    x_max::Float64
end

function (fit::LocalPolynomialFit)(x)
    x_scaled = 2 * (x - fit.x_min) / (fit.x_max - fit.x_min) - 1
    y = 0.0
    for j in eachindex(fit.c)
        y += fit.c[j] * x_scaled^(j - 1)
    end
    return y
end

function weighted_polynomial_fit(x, y, degree, weights)
    n_points = length(x)
    if n_points < degree + 1
        error("Need at least degree + 1 = $(degree + 1) points, got $(n_points)")
    end
    if length(y) != n_points || length(weights) != n_points
        error("x, y and weights must have the same length")
    end

    x_min = minimum(x)
    x_max = maximum(x)

    A = zeros(n_points, degree + 1)
    b = zeros(n_points)
    for i in 1:n_points
        x_scaled = 2 * (x[i] - x_min) / (x_max - x_min) - 1
        sqrt_w = sqrt(weights[i])
        for j in 0:degree
            A[i, j + 1] = sqrt_w * x_scaled^j
        end
        b[i] = sqrt_w * y[i]
    end

    c = A \ b
    residuals = A * c .- b                                    # <<< NEW
    χ² = sum(residuals .^ 2)                                  # <<< NEW
    n_dof = n_points - (degree + 1)                           # <<< NEW
    if n_dof > 0                                              # <<< NEW
        χ²_red = χ² / n_dof                                   # <<< NEW
    else                                                      # <<< NEW
        χ²_red = NaN                                          # <<< NEW
    end                                                       # <<< NEW
    covariance = inv(A' * A)                                  # <<< NEW

    return LocalPolynomialFit(c, x_min, x_max), covariance, χ²_red   # <<< CHANGED
end

## Standard deviation of a fit at L, from the coefficient covariance   # <<< NEW
function fit_std(fit, covariance, L)                                    # <<< NEW
    x_scaled = 2 * (L - fit.x_min) / (fit.x_max - fit.x_min) - 1
    n_coeffs = length(fit.c)
    g = zeros(n_coeffs)
    for j in 1:n_coeffs
        g[j] = x_scaled^(j - 1)
    end
    return sqrt(g' * covariance * g)
end

## Slope of a fit (central difference)
function fit_slope(fit, L; h=1e-3)
    return (fit(L + h) - fit(L - h)) / (2 * h)
end

## Fit weighted by the bin-width uncertainty (effective variance)
function bin_weighted_polynomial_fit(L_centers, L_edges, y, degree; n_iterations=1)
    n_bins = length(L_centers)
    if length(L_edges) != n_bins + 1
        error("L_edges must have length(L_centers) + 1 = $(n_bins + 1) elements")
    end

    # Uncertainty in L from the bin widths (uniform within each bin)
    σ_L = zeros(n_bins)
    for i in 1:n_bins
        ΔL = L_edges[i + 1] - L_edges[i]
        σ_L[i] = ΔL / sqrt(12)
    end

    # Step 1: unweighted fit, used for the first slopes
    weights = ones(n_bins)
    fit, covariance, χ²_red = weighted_polynomial_fit(L_centers, y, degree, weights)  # <<< CHANGED

    # Steps 2–3: weights from slope × σ_L, then refit
    for iteration in 1:n_iterations
        for i in 1:n_bins
            slope = fit_slope(fit, L_centers[i])
            σ_y = abs(slope) * σ_L[i]
            if σ_y == 0
                error("Zero slope at L = $(L_centers[i]); weight would be infinite")
            end
            weights[i] = 1 / σ_y^2
        end
        fit, covariance, χ²_red = weighted_polynomial_fit(L_centers, y, degree,       # <<< CHANGED
                                                          weights)
    end

    return fit, weights, covariance, χ²_red
end

## Fits
fit_log_n, w_n, cov_n, χ²_red_n = bin_weighted_polynomial_fit(                # <<< CHANGED
    L_centers, L_edges, log10.(n_e0_vals), degree_n; n_iterations=n_iterations)
fit_α, w_α, cov_α, χ²_red_α = bin_weighted_polynomial_fit(                    # <<< CHANGED
    L_centers, L_edges, α_vals, degree_α; n_iterations=n_iterations)

println("Relative weights nₑ₀: ", round.(w_n ./ maximum(w_n); digits=3))
println("Relative weights α:   ", round.(w_α ./ maximum(w_α); digits=3))
println("χ²_red nₑ₀: ", round(χ²_red_n; digits=2))                            # <<< NEW
println("χ²_red α:   ", round(χ²_red_α; digits=2))                            # <<<

## Bin extents for the horizontal bars
left_length = L_centers .- L_edges[1:end-1]
right_length = L_edges[2:end] .- L_centers

## Fit curves: inside the data and extrapolated
L_inside = range(L_edges[1], L_edges[end], length=100)
L_outside = range(L_edges[end], L_max, length=100)

## Uncertainty band over the whole range                       # <<< NEW
L_all = range(L_edges[1], L_max, length=200)
σ_log_n = zeros(length(L_all))
σ_α = zeros(length(L_all))
for i in eachindex(L_all)
    σ_log_n[i] = fit_std(fit_log_n, cov_n, L_all[i])
    σ_α[i] = fit_std(fit_α, cov_α, L_all[i])
end
if scale_with_residuals
    σ_log_n .*= sqrt(χ²_red_n)
    σ_α .*= sqrt(χ²_red_α)
end

log_n_all = fit_log_n.(L_all)
n_lower = 10 .^ (log_n_all .- n_sigma .* σ_log_n)
n_upper = 10 .^ (log_n_all .+ n_sigma .* σ_log_n)

α_all = fit_α.(L_all)
α_lower = α_all .- n_sigma .* σ_α
α_upper = α_all .+ n_sigma .* σ_α
## Figure
fig = Figure(size=(600, 300))
Label(fig[0, 1:2], text="Extrapolated parameters used in Denton's density model", font=:bold, fontsize=16)

ax_n = Axis(fig[1, 1]; xlabel="L", ylabel="nₑ₀ [m⁻³]", yscale=log10)
ax_α = Axis(fig[1, 2]; xlabel="L", ylabel="α")
linkxaxes!(ax_n, ax_α)

band!(ax_n, L_all, n_lower, n_upper; color=(:black, 0.15))    # <<< NEW
band!(ax_α, L_all, α_lower, α_upper; color=(:black, 0.15))    # <<< NEW

errorbars!(ax_n, L_centers, n_e0_vals, left_length, right_length; direction=:x, color=my_6_favorite_colors[3])

lines!(ax_n, L_inside, 10 .^ fit_log_n.(L_inside); color=:black, linewidth=2)
lines!(ax_n, L_outside, 10 .^ fit_log_n.(L_outside); color=:black, linewidth=2,
       linestyle=:dash)
scatter!(ax_n, L_centers, n_e0_vals; color=my_6_favorite_colors[3])
errorbars!(ax_α, L_centers, α_vals, left_length, right_length; direction=:x, color=my_6_favorite_colors[2])

lines!(ax_α, L_inside, fit_α.(L_inside); color=:black, linewidth=2)
lines!(ax_α, L_outside, fit_α.(L_outside); color=:black, linewidth=2, linestyle=:dash)
scatter!(ax_α, L_centers, α_vals; color=my_6_favorite_colors[2])
xlims!(ax_n, L_edges[1] - 0.2, L_max)

L_ticks = ceil(Int, L_edges[1]):1:floor(Int, L_max)   # 4, 5, …, 12

ax_n.xticks = L_ticks
ax_α.xticks = L_ticks

fig
