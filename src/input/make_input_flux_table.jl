using JLD2
using Statistics

"""
    IntputFluxTable

Table of electron number flux `Iₑ[E, t, dx, μ]` in e⁻/m²/s/eV/sr per energy bin

# Fields

- `E_keV_edges`: Energy bin edges [keV] of length nE + 1.
- `E_keV`: Energy bin centres [keV] of length nE.
- `t`: Time grid [s], measured from first arriving particle.
- `dx_edges`: Eastward drift window edges [km], length ndx + 1.
- `α_deg`: Equatorial pitch angles, used for the Maxwellian [°].
- `I`: Electron flux matrix Iₑ(E, t, dx, μ) [e⁻/m²/s/eV/sr].
- `dx_E`: Fitted drift at each energy centre [km].
- `t0_E`: Fitted onset time at each energy centre [s].
"""
struct InputFluxTable
    E_keV_edges::Vector{Float64}
    E_keV::Vector{Float64}
    t::Vector{Float64}
    dx_edges::Vector{Float64}
    α::Vector{Float64}
    I::Array{Float64, 4}
    dx_E::Matrix{Float64}       # [E, μ]
    t0_E::Matrix{Float64}       # [E, μ]
    params::NamedTuple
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

function global_time_reference(data)
    TOF = data["TOF"]
    valid = @. isfinite(TOF) & (TOF > 0)
    return minimum(TOF[valid])
end

function load_drift_and_onset(data; iα=1, onset=:min, degree=3, t_ref=nothing)

    # Load and shape the data needed
    E_keV = data["E_grid"] ./ 1e3

    TOF_all = data["TOF"][:, iα, :, :]
    east_all = data["fp_enu"][1, :, iα, :, :]
    E_all = repeat(E_keV, 1, size(east_all, 2), size(east_all, 3))

    # Keep only precipitated cases, prepare correct variables
    valid = @. isfinite(east_all) & isfinite(TOF_all) & (TOF_all > 0)
    t0_global = isnothing(t_ref) ? global_time_reference(data) : t_ref

    t = TOF_all[valid] .- t0_global #minimum(TOF_all[valid])

    dx = east_all[valid] ./ 1e3
    E = E_all[valid]

    q = onset == :min ? 0.0 : onset == :q01 ? 0.01 : onset == :q05 ? 0.05 :
        throw(ArgumentError("onset must be :min, :q01 or :q05"))

    dx_median = quantile_per_energy(dx, E, E_keV, 0.5)
    t_onset = quantile_per_energy(t, E, E_keV, q)

    return polynomial_fit(E_keV, dx_median, degree), polynomial_fit(E_keV, t_onset, degree)
end

# Find the maxwellian number flux in an energy bin, given some pitch angle μ
function number_flux(E_low, E_high, α, p; n=20)
    Es = range(E_low, E_high; length=n)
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
    distribution_params;
    α_deg_use=nothing,
    onset=:min,
    degree=2,
    n_t=100,
    n_dx=10,
    t_grid=nothing,
    dx_edges=nothing,
    t_quantile=1.0,
)
    # Get the pitch angles from the data, or use the requested ones
    data = load(file)
    α_deg_simulated = collect(data["α_grid"])
    α_deg_grid = isnothing(α_deg_use) ? α_deg_simulated : Float64.(vec([α_deg_use;]))

    # Check that all requested angles exists in the data
    for a in α_deg_grid
        any(isapprox.(α_deg_simulated, a)) || error(
            "α = $(a)° is not in the file, available: $(α_deg_simulated)°"
        )
    end

    # Use one common reference time for the entire distribution
    t_ref = global_time_reference(data)

    # TODO: Get this also from the data?
    # Get the centers of the energy bins
    E_keV_edges = collect(range(E_grid[1], E_grid[end]; length=n_E+1)) ./ 1e3
    E_centers_keV = (0.5 .* (E_keV_edges[1:end-1] .+ E_keV_edges[2:end]))

    # Get the fits for dx and t0 for all values of α
    nμ = length(α_deg_grid)
    dx_E = zeros(n_E, nμ)
    t0_E = zeros(n_E, nμ)

    for (iμ, a) in enumerate(α_deg_grid)
        # Find index of this angle in the file
        iα = argmin(abs.(α_deg_simulated .- a))

        # Get the fits
        dx_fit, t0_fit = load_drift_and_onset(
            data;
            iα=iα,
            onset=onset,
            degree=degree,
            t_ref=t_ref
        )

        # Store in correct place
        dx_E[:, iμ] = dx_fit.(E_centers_keV)
        t0_E[:, iμ] = t0_fit.(E_centers_keV)
    end

    # If not given, construct a timegrid from the data
    if isnothing(t_grid)
        TOF = data["TOF"]
        valid = @.isfinite(TOF) & (TOF > 0)
        t_last = quantile(TOF[valid] .- t_ref, t_quantile)
        t_grid = range(0.0, t_last; length=n_t)
    end

    if isnothing(dx_edges)
        dx_edges = range(minimum(dx_E), nextfloat(maximum(dx_E)); length=n_dx + 1)
    end

    nt, ndx, nμ = length(t_grid), length(dx_edges) - 1, length(α_deg_grid)
    I = zeros(n_E, nt, ndx, nμ)

    for iμ in 1:nμ, iE in 1:n_E
        Φ = number_flux(
            E_keV_edges[iE] * 1e3,
            E_keV_edges[iE+1] * 1e3,
            deg2rad(α_deg_grid[iμ]),
            distribution_params
        )

        # Check which dx-window this is within
        ik = 0
        for k in 1:ndx
            if dx_edges[k] ≤ dx_E[iE, iμ] < dx_edges[k+1]
                ik = k
            end
        end

        ik == 0 && continue

        # Check if the energy is inside the time-gaussian_spectrum
        for it in 1:nt
            if t_grid[it] ≥ t0_E[iE, iμ]
                I[iE, it, ik, iμ] = Φ
            end
        end
    end

    all(I .>= 0) || error(
        "The table contains negative flux, "*
        "meaning that some pitch-angles are inside the loss-cone"
    )

    return InputFluxTable(
        E_keV_edges,
        E_centers_keV,
        collect(t_grid),
        collect(dx_edges),
        collect(α_deg_grid),
        I,
        dx_E,
        t0_E,
        data["params"],
    )
end

# Save, load and search the input flux table
function save_input_flux(inputflux_file, F::InputFluxTable, params)
    mkpath(dirname(inputflux_file))
    jldsave(
        inputflux_file;
        E_keV_edges=F.E_keV_edges,
        E_keV=F.E_keV,
        t=F.t,
        dx_edges=F.dx_edges,
        α=F.α,
        I=F.I,
        dx_E=F.dx_E,
        t0_E=F.t0_E,
        params,
    )
end


function load_input_flux(file)
    d = load(file)
    return InputFluxTable(
        d["E_keV_edges"],
        d["E_keV"],
        d["t"],
        d["dx_edges"],
        d["α"],
        d["I"],
        d["dx_E"],
        d["t0_E"],
        d["params"],
    )
end


# Functions for finding values in the flux matrix
function find_dx_window_index(F::InputFluxTable, dx_km)
    for k in 1:length(F.dx_edges)-1
        if F.dx_edges[k] ≤ dx_km < F.dx_edges[k+1]
            return k
        end
    end
    return 0    # TODO: Return NaN if outside the grid?
end

function find_pitch_angle_index(F::InputFluxTable, α_deg)
    return argmin(abs.(F.α .- α_deg))   # TODO: This is kinda sketchy??
end

function flux_slice(F::InputFluxTable, dx_km, α_deg)
    ik = find_dx_window_index(F, dx_km)

    # Return zero if outside the valid range
    ik == 0 && return zeros(length(F.E_keV), length(F.t))

    iμ = find_pitch_angle_index(F, α_deg)
    return F.I[:, :, ik, iμ]
end


function flux_at_dx_α(F::InputFluxTable, E_keV, t, dx_km, α_deg)
    # Outside the energy range or before the first time step: no flux
    (F.E_keV_edges[1] ≤ E_keV < F.E_keV_edges[end]) || return 0.0
    t < F.t[1] && return 0.0

    # Find the indices
    ik = find_dx_window_index(F, dx_km)
    ik == 0 && return 0.0
    iμ = find_pitch_angle_index(F, α_deg)

    # Get the corresponding values for energy and time
    iE = searchsortedlast(F.E_keV_edges, E_keV)
    it = min(searchsortedlast(F.t, t), length(F.t))

    return F.I[iE, it, ik, iμ]
end

# One-line version, used inside containers and other printouts
function Base.show(io::IO, F::InputFluxTable)
    print(io, "InputFluxTable($(length(F.E_keV)) E × $(length(F.t)) t × ",
              "$(length(F.dx_edges) - 1) dx × $(length(F.α)) α)")
end

# Multi-line version, used at the REPL
function Base.show(io::IO, ::MIME"text/plain", F::InputFluxTable)
    nE, nt, ndx, nμ = size(F.I)
    r(x; d=2) = round(x, digits=d)

    println(io, "InputFluxTable:")
    println(io, "├── Energy:   $(r(F.E_keV_edges[1])) – $(r(F.E_keV_edges[end])) keV, ",
                "$nE bins of $(r(F.E_keV_edges[2] - F.E_keV_edges[1])) keV")
    println(io, "├── Time:     0 – $(r(F.t[end], d=3)) s, $nt steps of $(r(F.t[2] - F.t[1], d=4)) s")
    println(io, "├── Position: dx ∈ [$(r(F.dx_edges[1])), $(r(F.dx_edges[end]))) km, ",
                "$ndx windows of $(r(F.dx_edges[2] - F.dx_edges[1])) km")
    println(io, "├── Pitch angles (α₀): $(F.α)°")
    for iμ in 1:nμ
        used = count(k -> any(>(0), view(F.I, :, nt, k, iμ)), 1:ndx)
        println(io, "│   ├── $(F.α[iμ])°: ",
                    "dx(E) $(r.(extrema(view(F.dx_E, :, iμ)))) km, ",
                    "t₀(E) $(r.(extrema(view(F.t0_E, :, iμ)), d=3)) s, ",
                    "$used of $ndx windows used")
    end
    print(io,   "└── Peak flux: $(round(maximum(F.I), sigdigits=3)) e⁻/m²/s/sr per energy bin")
end
