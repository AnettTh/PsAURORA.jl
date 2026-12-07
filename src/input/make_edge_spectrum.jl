using JLD2
using Statistics
using Dates


"""
    PolynomialFit

Struct that stores the values needed for a polynomial fit.

# Fields

- `c`: Vector that holds the coefficients.
- `x0`: Smallest energy with precipitating samples in the data.
- `x1`: Largest energy with precipitating sample in the data.
"""
struct PolynomialFit
    c::Vector{Float64}
    x0::Float64
    x1::Float64
end


"""
    (fit::PolynomialFit)(x)

Function that makes the struct callable, acting as the `function` of the constructed fit.

# Arguments

- `x`: Where the function is evaluated.

# Returns

- The result of the evaluation, given the constructed polynomial fit in the structure.
"""
function (fit::PolynomialFit)(x)
    # Map x from [x0, x1] to [-1, 1]
    scaled_x = (2 * (x - fit.x0) / (fit.x1 - fit.x0)) - 1

    # Adds up the terms (number of terms is degree + 1) and return
    result = 0.0
    for k in 0:length(fit.c) - 1
        result += fit.c[k + 1] * scaled_x^k
    end
    return result
end


"""
    polynomial_fit(x, y, degree)

Makes curves of some degree for `x` and `y(x)` using the method of least squares.

# Arguments

- `x`: The value that is a function of `y`, here the energy of the particles.
- `y`: The sampled value, here either onset-time `t0` or east-west-drift `dx`.
- `degree`: Decides to which degree the fitted polynomial should be.

# Returns

- A struct `PolynomialFit` containing necessary information to make the fitted curves.
"""
function polynomial_fit(x, y, degree)
    # Filter to use only values for particles precipitating.
    ok_y = isfinite.(y)
    x_ok = x[ok_y]
    y_ok = y[ok_y]

    # Guard for very small data-sets
    length(x_ok) ≥ degree + 1 || error(
        "Only $(length(x_ok)) valid points, need at least $(degree + 1) for degree $degree"
    )

    # Find the endpoints of the sampled data
    x0, x1 = extrema(x_ok)

    # Matrix with one row per point, one column per power, x scaled to [-1, 1]
    X = zeros(length(x_ok), degree + 1)
    for (i, xi) in enumerate(x_ok)
        scaled_x = (2 * (xi - x0) / (x1 - x0)) - 1
        for k in 0:degree
            X[i, k + 1] = scaled_x^k
        end
    end

    # `\` solves X * c = y in the least-squares sense (X has more rows than columns)
    c = X \ y_ok

    # Return a struct containing the information needed to construct the fit
    return PolynomialFit(c, x0, x1)
end


"""
    global_time_reference(data)

Takes a standarized dataset and finds the earliest arriving precipitated particle, used as
the global reference for the simulation.

# Arguments

- `data`: A dictonary containing the results from a WPI-simulation. Here, only the key "TOF"
  is used.

# Returns

- The smallest finite and non-zero value of `TOF` in `data`.
"""
function global_time_reference(data)
    TOF = data["TOF"]
    valid = @. isfinite(TOF) & (TOF > 0)
    return minimum(TOF[valid])
end


"""
    load_drift_and_onset(data; iα=1, q_dx=0.0, q_t=0.0, degree=2, t_ref=nothing)

Takes in the standardized dictionary from a WPI-simulation and makes polynomial fits.

The returned fits are for onset-time `t0` and east-west-drift `dx` as functions of energy E.
The fits are made for one pitch-angle, chosen by index in the datafile `iα`, and the
quantiles used to extraxt the samples used is given by `q_dx` and `q_t`. The degree of the
polynomial is decided by the keyword `degree`, and the time used as reference can either be
the smallest time-stamp recorded that is finite and non-zero (by setting t_ref=nothing), or
pre-defined for comparisons over several runs.

# Arguments

- `data`: A dictionary containing results from the WPI simulations.

# Keyword Arguments

- `iα`: The index of the pitch-angle of the dataset used.
- `q_dx`: The quantile used to get samples of east-west-drift as a function of energy.
- `q_t`: The quantile used to get samples of onset-time as a function of energy.
- `degree`: Decides to which degree the fitted polynomial should be.
- `t_ref`: Time used as reference, if `nothing` it finds the lowest non-zero, finite value
  in `TOF`. Default is `nothing`.

# Returns

- The polynomial fits for both the east-west-drift and the onset-time, as specified by the
  `KWARGS`.
"""
function load_drift_and_onset(data; iα=1, q_dx=0.0, q_t=0.0, degree=2, t_ref=nothing)

    # Load and shape the data
    E_keV = data["E_grid"] ./ 1e3

    TOF_all = data["TOF"][:, iα, :, :]          # [E, ω, Ψ0]
    FP_all = data["FP"][:, :, iα, :, :]        # [xyz, E, ω, Ψ0] in SM [m]

    # Reference station and time for the SM → ENU conversion
    params = data["params"]
    ref = LTPReference(params.station)
    t_sim = DateTime(params.t)

    # Get the East component of every footpoint relative to the station [m]
    n_E = size(FP_all, 2)
    n_ω = size(FP_all, 3)
    n_Ψ = size(FP_all, 4)
    east_all = fill(NaN, n_E, n_ω, n_Ψ)

    for iΨ in 1:n_Ψ
        for iω in 1:n_ω
            for iE in 1:n_E
                # Convert and keep only the east-component
                fp  = FP_all[:, iE, iω, iΨ]
                enu = FP_to_ENU(fp, ref, t_sim)
                east_all[iE, iω, iΨ] = enu[1]
            end
        end
    end

    # Set the reference-time
    t0_global = isnothing(t_ref) ? global_time_reference(data) : t_ref

    dx_border = fill(NaN, n_E)
    t_onset   = fill(NaN, n_E)

    # Collect the samples of the chosen quantile, skipping those of no precipitation
    for iE in 1:n_E
        # Valid precipitated samples at this energy, over all ω, Ψ0
        east_E = east_all[iE, :, :]
        TOF_E = TOF_all[iE, :, :]
        valid = @. isfinite(east_E) & isfinite(TOF_E) & (TOF_E > 0)

        if !any(valid)
            continue
        end

        # Convert to km and global reference time
        dx_samples = east_E[valid] ./ 1e3          # [km]
        t_samples  = TOF_E[valid] .- t0_global     # [s]

        # Get the datapoints to use
        dx_border[iE] = quantile(dx_samples, q_dx)
        t_onset[iE]   = quantile(t_samples, q_t)
    end

    return polynomial_fit(E_keV, dx_border, degree), polynomial_fit(E_keV, t_onset, degree)
end

# TODO: Make `p` here a struct
"""
    number_flux(E_low, E_high, α_rad, p; n=20)

Find the number flux in an energy bin, given some pitch angle `α_rad`.

Using a subtracted bi-Maxwellian distribution, which shape is decided by the flux parameters
`p`, the number flux at some pitch-angle `α_rad` is found. The energy-bins are quite narrow,
and the integration from distribution to flux is done using the trapezpoid-method with `n`
segments.

# Arguments

- `E_low`: Lower-edge of the current energy-bin.
- `E_high`: Upper-edge of the current energy-bin.
- `α_rad`: Pitch-angle to extract the maxwellian from [rad].
- `p`: Parameters deciding on the flux.

# Keyword Arguments

- `n`: Number of bins used to integrate the current energy-bin, default is `20`.
"""
function number_flux(E_low, E_high, α_rad, p; n=20)
    Es = range(E_low, E_high; length=n)
    v = velocity_from_kinetic_energy.(Es, mₑ)

    # Integrate the maxwellian using the trapezoid method
    g  = [subtracted_bimaxwellian(vi * cos(α_rad), vi * sin(α_rad),
              p.N, p.T_parallel, p.A, p.α_lc, p.Δ, p.r, p.M) * vi * cos(α_rad) * vi^2
          for vi in v]
    Φ = sum(0.5 .* (g[1:end-1] .+ g[2:end]) .* diff(v))

    return Φ
end


"""
    EdgeFits

Fitted edge position dx(E) [km] and onset-time t₀(E) [s] for one patch edge and one
equatorial pitch angle, with E in keV.

# Fields

- `dx_fit`: Edge position vs energy [km].
- `t0_fit`: Onset-time vs energy [s], t = 0 is the earliest arrival in the file.
- `edge`: Choosing which edge to store, can be either `:west` or `:east`.
- `α_deg`: Equatorial pitch angle [°].
- `q_dx`: Quantile of the dx samples used for the edge.
- `q_t`: Quantile of the t0 samples used for the onset.
- `degree`: Polynomial degree of both fits.
- `data_params`: Parameters used in the WPI datafile.

# Constructors

    EdgeFits(file; α_deg, edge, q_dx=nothing, q_t=0.0, degree=2)

If `q_dx` is not given, it is 0.0 for `:west` (westernmost samples) and 1.0 for `:east`
(easternmost samples).
"""
struct EdgeFits
    dx_fit::PolynomialFit
    t0_fit::PolynomialFit
    edge::Symbol
    α_deg::Float64
    q_dx::Float64
    q_t::Float64
    degree::Int
    data_params::NamedTuple
end

function EdgeFits(file; α_deg, edge, q_dx=nothing, q_t=0.0, degree=2)
    # Check that the choice of edge is valid
    edge in (:west, :east) || error("edge must be :west or :east, got :$edge")
    if isnothing(q_dx)
        if edge == :west
            q_dx = 0.0
        else
            q_dx = 1.0
        end
    end

    # Find the data in the file with correct pitch-angle
    data = load(file)
    α_simulated = collect(data["α0_grid"])
    iα = argmin(abs.(α_simulated .- α_deg))
    isapprox(α_simulated[iα], α_deg) || error(
        "α = $(α_deg)° is not in the file, available: $(α_simulated)°"
    )

    # Common time reference over all angles in the file
    t_ref = global_time_reference(data)

    # Make the fits and return the populated struct
    dx_fit, t0_fit = load_drift_and_onset(
        data;
        iα=iα,
        q_dx=q_dx,
        q_t=q_t,
        degree=degree,
        t_ref=t_ref,
    )

    return EdgeFits(
        dx_fit,
        t0_fit,
        edge,
        Float64(α_deg),
        Float64(q_dx),
        Float64(q_t),
        degree,
        data["params"],
    )
end


"""
    EdgeSpectrum <: AbstractSpectrum

Input spectrum at position `x_km` (same frame as `dx`, which is relative to the station
field line) at one patch edge. The energy E is on at time `t` if `t ≥ t₀(E)` and x is on the
inside of the edge if:

- `x ≥ dx(E)` for the western edge,
- `x ≤ dx(E)` for the eastern edge.

# Fields

- `fits`: The polynomial `EdgeFits` for this edge and pitch-angle.
- `x_km`: Position east of the station [km].
- `distribution_params`: Parameters used to define the subtracted bi-Maxwellian.

# Constructors

    EdgeSpectrum(fits::EdgeFits, x_km, distribution_params)

Throws an error if the chosen pitch-angle is inside the loss-cone.
"""
struct EdgeSpectrum <: AbstractSpectrum
    fits::EdgeFits
    x_km::Float64
    distribution_params::NamedTuple

    function EdgeSpectrum(fits::EdgeFits, x_km, distribution_params)
        # The distribution is negative inside its own loss cone
        deg2rad(fits.α_deg) > distribution_params.α_lc || error(
            "α₀ = $(fits.α_deg)° is inside the loss cone " *
            "($(round(rad2deg(distribution_params.α_lc), digits=2))°)"
        )

        # If the check passes, make build the object
        new(fits, Float64(x_km), distribution_params)
    end
end



"""
    is_inside_patch(s::EdgeSpectrum, E_keV)

Given a spectrum `s`, the function checks if the given energy `E_keV` is spatielly inside or
outside the patch, acting as the Heaviside-function to model the patch edge.

# Arguments

- `s`: The constructed spectrum.
- `E_keV`: The energy to check for.

# Returns

- `Boolean` value for if it is inside the patch or not.
"""
function is_inside_patch(s::EdgeSpectrum, E_keV)
    fit = s.fits.dx_fit

    # No flux outside the energy range the fits were made from
    (fit.x0 ≤ E_keV ≤ fit.x1) || return false

    dx_edge = fit(E_keV)
    if s.fits.edge == :west
        return s.x_km ≥ dx_edge
    else
        return s.x_km ≤ dx_edge
    end
end
