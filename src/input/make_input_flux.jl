using AURORA
using JLD2
using Statistics


"""
    IntputFluxTable

Table of electron number flux `Iₑ[E, t, dx, μ]` in e⁻/m²/s/eV/sr per energy bin

# Fields

- `E_edges`: Energy bin edges [keV] of length nE + 1.
- `E_keV`: Energy bin centres [keV] of length nE.
- `t`: Time grid [s], measured from first arriving particle.
- `dx_edges`: Eastward drift window edges [km], length ndx + 1.
- `α_deg`: Equatorial pitch angles, used for the Maxwellian [°].
- `I`: Electron flux matrix Iₑ(E, t, dx, μ) [e⁻/m²/s/eV/sr].
- `dx_E`: Fitted drift at each energy centre [km].
- `t0_E`: Fitted onset time at each energy centre [s].
"""
struct InputFluxTable
    E_edges::Vector{Float64}
    E_keV::Vector{Float64}
    t::Vector{Float64}
    dx_edges::Vector{Float64}
    α::Vector{Float64}
    I::Array{Float64, 4}
    dx_E::Vector{Float64}
    t0_E::Vector{Float64}
end

# Makes drift and onset curves for the simulation data using method of least squares
function polynomial_fit(x, y, degree)
    # Get the x-limits of the data
    ok_y = isfinite.(y)
    x0, x1 = extrema(x[ok_y])

    # Scale to [-1, 1], to keep the fit well-conditioned
    function scaled(xi)
        return (2 * (xi - x0) / (x1 - x0)) - 1
    end

    # Matrix with one row per point, one column per power
    X = zeros(length(x[ok_y]), degree + 1)
    for (i, xi) in enumerate(x[ok_y])
        for k in 0:degree
            X[i, k + 1] = scaled(xi)^k
        end
    end

    # `\` solves X * c = y in the least-squares sense (X has more rows than columns)
    c = X \ y[ok_y]

    # Find the fitted funcitons by adding up the terms
    function polynomial(xi)
        result = 0.0
        for k in 0:degree
            result += c[k + 1] * scaled(xi)^k
        end
        return result
    end

    return polynomial
end

function quantile_per_energy(values, E_values, E_grid, q)
    result = fill(NaN, length(E_grid))
    for (iE, E_i) in enumerate(E_grid)
        samples = values[E_values .== E_i]
        isempty(samples) && continue
        result[iE] = quantile(samples, q)
    end
    return result
end

function load_drift_and_onset(filename; iα=1, onset=:min, degree=3)
    data = load(filename)

    # Load and shape the data needed
    E_keV = data["E_grid"] ./ 1e3

    TOF_all = data["TOF"][:, iα, :, :]
    east_all = data["fp_enu"][1, :, iα, :, :]
    E_all = repeat(E_keV, 1, size(east_all, 2), size(east_all, 3))

    # Keep only precipitated cases, prepare correct variables
    valid = @. isfinite(east_all) & isfinite(TOF_all) & (TOF_all > 0)
    t = TOF_all[valid] .- minimum(TOF_all[valid])
    dx = east_all[valid] ./ 1e3
    E = E_all[valid]

    q = onset == :min ? 0.0 : onset == :q01 ? 0.01 : onset == :q05 ? 0.05 :
        throw(ArgumentError("onset must be :min, :q01 or :q05"))

    dx_median = quantile_per_energy(dx, E, E_keV, 0.5)
    t_onset = quantile_per_energy(t, E, E_keV, q)

    return polynomial_fit(E_keV, dx_median, degree), polynomial_fit(E_keV, t_onset, degree)
end

# Find the maxwellian number flux in an energy bin, given some pitch angle μ
function number_flux(E_low_keV, E_high_keV, α_deg, p; n=20)
    α = deg2rad(α_deg)
    Es = range(E_low_keV * 1e3, E_high_keV * 1e3; length=n)
    v = velocity_from_kinetic_energy.(Es, mₑ)

    # Integrate the maxwellian using the trapezoid method
    g  = [subtracted_bimaxwellian(vi * cos(α), vi * sin(α),
              p.N, p.T_parallel, p.A, p.α_lc, p.Δ, p.r, p.M) * vi * cos(α) * vi^2
          for vi in v]
    Φ = sum(0.5 .* (g[1:end-1] .+ g[2:end]) .* diff(v))

    return Φ
end

# Build the input flux table
function build_input_flux(
    file,
    E_grid,
    n_E,
    dx_edges,
    t_grid,
    α_grid,
    distribution_params;
    iα=1,
    onset=:min,
    degree=3
)

    # Get the fits for dx and t0
    dx_fit, t0_fit = load_drift_and_onset(file; iα=iα, onset=onset, degree=degree)

    E_edges = collect(range(E_grid[1], E_grid[end]; length=n_E+1))
    E_keV = 0.5 .* (E_edges[1:end-1] .+ E_edges[2:end])

    dx_E = dx_fit.(E_keV)
    t0_E = t0_fit.(E_keV)

    nt, ndx, nμ = length(t_grid), length(dx_edges) - 1, length(α_grid)
    I = zeros(n_E, nt, ndx, nμ)

    for iμ in 1:nμ, iE in 1:n_E
        Φ = number_flux(E_edges[iE], E_edges[iE+1], α_grid[iμ], distribution_params)

        # Check which dx-window this is within
        ik = 0
        for k in 1:ndx
            if dx_edges[k] ≤ dx_E[iE] < dx_edges[k+1]
                ik = k
            end
        end

        ik == 0 && continue

        # Check if the energy is inside the time-gaussian_spectrum
        for it in 1:nt
            if t_grid[it] ≥ t0_E[iE]
                I[iE, it, ik, iμ] = Φ
            end
        end
    end
    return InputFluxTable(E_edges, E_keV, collect(t_grid), collect(dx_edges), collect(α_grid), I, dx_E, t0_E)
end


##NOT EDITED
function save_input_flux(file, F::InputFlux, params)
    mkpath(dirname(file))
    jldsave(file; E_edges=F.E_edges, E_keV=F.E_keV, t=F.t, dx_edges=F.dx_edges,
            α_deg=F.α_deg, I=F.I, dx_E=F.dx_E, t0_E=F.t0_E, params)
end

function load_input_flux(file)
    d = load(file)
    return InputFlux(d["E_edges"], d["E_keV"], d["t"], d["dx_edges"], d["α_deg"],
                     d["I"], d["dx_E"], d["t0_E"])
end

"""
    flux_at(F, E_keV, dx_km, t, iμ)

Table lookup (nearest bin below). Returns 0 outside the grid.
"""
function flux_at(F::InputFlux, E_keV, dx_km, t, iμ)
    (F.E_edges[1] ≤ E_keV < F.E_edges[end])   || return 0.0
    (F.dx_edges[1] ≤ dx_km < F.dx_edges[end]) || return 0.0
    t < F.t[1] && return 0.0
    iE  = searchsortedlast(F.E_edges, E_keV)
    ik  = searchsortedlast(F.dx_edges, dx_km)
    it  = min(searchsortedlast(F.t, t), length(F.t))
    return F.I[iE, it, ik, iμ]
end
