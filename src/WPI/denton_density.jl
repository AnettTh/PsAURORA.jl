# Bin centers
L_centers = [3.5, 3.9, 4.4, 4.9, 5.5, 6.2, 7.0, 7.8]

# Bin edges (midpoints between centers, plus outer edges)
L_edges = [
    3.3,   # 3.5 - 0.2
    3.7,   # midpoint 3.5-3.9
    4.15,  # midpoint 3.9-4.4
    4.65,  # midpoint 4.4-4.9
    5.2,   # midpoint 4.9-5.5
    5.85,  # midpoint 5.5-6.2
    6.6,   # midpoint 6.2-7.0
    7.4,   # midpoint 7.0-7.8
    8.2,   # 7.8 + 0.4
]

# -------------------------Table values------------------------
#              3.5,   3.9,   4.4,   4.9,  5.5,  6.2   7.0, 7.8
# -------------------------------------------------------------
n_e0_vals = [530. , 380. , 230. , 140. , 83. , 39. , 15. , 7.7]     # [cm⁻³]
α_vals    = [  0.2,   0.4,   0.8,   0.9,  0.8,  1.3,  2.1, 1.6]
L_α_vals  = [  8.1,   5.9,   4.8,   5.2,  6.4,  5.5,  4.8, 6.1]     # Scale length

# Fits to the Denton table (log₁₀ nₑ₀ in cm⁻³, and α)
const DENTON_LOG_N_FIT = polynomial_fit(L_centers, log10.(n_e0_vals); degree=2)
const DENTON_α_FIT = polynomial_fit(L_centers, α_vals; degree=2)


"""
    denton_density_model(
    position::Cartesian,
    R_max,
    L_Denton_bin;
    extrapolated::Bool=false,
    SI::Bool=true,
)

Compute density along a fieldline, given some initial position.

The model is implemented as described by Denton 2002. The initial position is given in
Cartesian coordinates `x, y, z` and a precomputed maximum radial distance `R_max` is found
by evaluating the magnetic field model. If the maximum distance is beyond the validity of
the model, it is extarpolated if `extrapolated` is `true`, else an error is thrown. The
density is by default returned in SI units [m⁻³], but can also be given in #/cc [cm⁻³].

# Agurments

- `position`: Current position of type `Cartesian`.
- `R_max`: Maximal distance from the Earth along the current field line [m].
- `L_Denton_bin`: L-value deciding which bin to use, which depends on the chosen model
  (it will be the same as `R_max/RE` if the original model is used, but it will be decided
  by footpoints from fieldline tracing if the adapted model is to be used).

# Keyword Arguments

- `extarpolated`: Decides if distances above the model limit is extrapolated or unvalid.
- `SI`: Return density in SI units or #/cc, default is `true`.

# Returns

- The density at the current position, using the given bin.

# Throws

- `ArgumentError`: If `L_Denton_bin` is out of the valid range for the model.
- `ArgumentError`: If λ is non-zero, as this requires other solutions when combined with the
  Tsyganenko field model.
"""
function denton_density_model(
    position::Cartesian,
    R_max,
    L_Denton_bin;
    extrapolated::Bool=false,
    SI::Bool=true,
)

    is_inside = L_edges[1] ≤ L_Denton_bin ≤ L_edges[end]
    if !is_inside && !extrapolated
        throw(
            ArgumentError("L=$(round(L_Denton_bin, digits=2)) is outside of the valid" *
            " range [$(L_edges[1]), $(L_edges[end])]"
        ))
    end

    # Find current radius
    R  = @. sqrt(position.x^2 + position.y^2 + position.z^2)

    if is_inside
        # Find correct bin
        i = clamp(searchsortedfirst(L_edges, L_Denton_bin) - 1, 1, length(n_e0_vals))
        n_e0_cm3 = n_e0_vals[i]
        α = α_vals[i]
    else
        n_e0_cm3 = 10^DENTON_LOG_N_FIT(L_Denton_bin)
        α = DENTON_α_FIT(L_Denton_bin)
    end

    # Convert units and return
    n_e0 = SI ? n_e0_cm3 * 1e6 : n_e0_cm3

    return n_e0 * (R_max / R)^α
end
