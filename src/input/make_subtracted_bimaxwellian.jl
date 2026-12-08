"""
    compute_Nj(M, a_par, a_perp, α_LC, Δ, N, r)

Solves the linear inhomogenous equations for the number density for each `j = -M, ..., M` in
the subtracted Maxwellian. The equation solved is Eq (3) in Liu 2018:

    f̂(v∥ = vdj, v⟂ = 0) = (1 - Δ)f0(v∥ = vdj, v⟂ = 0)

# Arguments

- `M`: Number of Maxwellians used, one for each side.
- `a_par`: Parallel component of thermal speed [eV].
- `a_perp`: Perpendicular component of thermal speed [eV].
- `α_LC`: Loss cone angle [rad].
- `Δ`: Depth of the loss cone subtraction, `0 ≤ Δ ≤ 1`, where `Δ = 0` corresponds to an
  empty loss-cone, while `Δ = 1` a full loss cone.
- `N`: Total number density [m⁻³].
- `r`: The width factor used for the subtracted Maxwellians.

# Returns

A named tuple `(; Njs, vdjs, a_par_js, a_perp_js)` where each field is a vector of length
`2M + 1`, ordered `j = -M, ..., M`:

- `Njs`: Number density weight of each subtracted Maxwellian [m⁻³].
- `vdjs`: Parallel drift velocity of each subtracted Maxwellian [m/s].
- `a_par_js`: Parallel thermal width of each subtracted Maxwellian [m/s].
- `a_perp_js`: Perpendicular thermal width of each subtracted Maxwellian, with a floor of
  10⁻¹⁰ [m/s].
"""
function compute_Nj(M, a_par, a_perp, α_LC, Δ, N, r)

    # The range of f̂ to use
    js = -M:M

    # Define range, drift velocity and drift velocity spacing
    vdjs = [5j * a_par / M for j in js]
    Δvd = vdjs[2] - vdjs[1]

    # Computing a for each j in the range, with floor to avoid singularity at j=0
    a_par_js  = [r * abs(Δvd) for _ in js]
    a_perp_min = 1e-10
    a_perp_js = [max(abs(vdj) * tan(α_LC), a_perp_min) for vdj in vdjs]

    # f0 at each drift point
    f0_at_vdj = [N / (π^(3/2) * a_perp^2 * a_par) * exp(-vdj^2 / a_par^2)
                 for vdj in vdjs]

    # Using f̂(v_dj, 0) ≈ (1 - Δ)f₀(v_dj, 0) to solve for Nⱼ
    Njs = [(1 - Δ) * f0_at_vdj[i] * π^(3/2) * a_perp_js[i]^2 * a_par_js[i]
           for i in 1:2M+1]

    # j=0: vd0=0, a_perp_0=0 → no contribution
    Njs[M+1] = 0.0

    return (Njs=Njs, vdjs=vdjs, a_par_js=a_par_js, a_perp_js=a_perp_js)
end


"""
    SubtractedBiMaxwellian

Holding all the parameters needed to construct a full distribution with the shape of a
subtracted bi-Maxwellian, as described in Liu 2018.

# Fields

- `N`: Total number density [m⁻³].
- `T_parallel`: Parallel electron temperature [eV].
- `A`: Temperature anisotropy, calculated as `T⟂ / T∥ - 1`.
- `α_lc`: Loss cone angle at the current position [rad].
- `Δ`: Depth of the loss cone subtraction, `0 ≤ Δ ≤ 1`, where `Δ = 0` corresponds to an
  empty loss-cone, while `Δ = 1` a full loss cone.
- `r`: The width factor used for the subtracted Maxwellians.
- `M`: The number of subtracted Maxwellians on each side.
- `a_parallel`: Parallel thermal speed [m/s].
- `a_perp`: Perpendicular thermal speed [m/s].
- `v_dj`: Drift velocities of the subtracted Maxwellians [m/s].
- `aj_parallel`:
- `aj_perp`:
- `Njs`: Weights of the subtracted Maxwellians.

# Constructor

    SubtractedBiMaxwellian(; N, T_parallel, A, α_lc, Δ, r, M)

The initial variables are given to the function, and used internally to fill the fields that
must be precomputed from these parameters.

# Throws

- `error`: If any of the initial parameters given are outside of the valid range.
"""
struct SubtractedBiMaxwellian
    # Initial parameters
    N::Float64
    T_parallel::Float64
    A::Float64
    α_lc::Float64
    Δ::Float64
    r::Float64
    M::Int

    # Computed from the initial parameters
    a_parallel::Float64
    a_perp::Float64
    v_dj::Vector{Float64}
    aj_parallel::Vector{Float64}
    aj_perp::Vector{Float64}
    Njs::Vector{Float64}

    function SubtractedBiMaxwellian(; N, T_parallel, A, α_lc, Δ, r, M)
        # Check that the given parameters are valid
        N > 0          || error("N must be positive, got $N")
        T_parallel > 0 || error("T_parallel must be positive, got $T_parallel")
        A > -1         || error("A must be > -1 (T_perp > 0), got $A")
        0 ≤ Δ ≤ 1      || error("Δ must be between 0 and 1, got $Δ")
        M ≥ 1          || error("M must be at least 1, got $M")

        # Compute thermal speeds
        a2_parallel = 2 * T_parallel * eV_in_J / mₑ
        a_parallel = sqrt(a2_parallel)
        a2_perp = a2_parallel * (A + 1)
        a_perp = sqrt(a2_perp)

        # For the subtracted Maxwellians: drift velocities, widths and weights
        subtracted = compute_Nj(M, a_parallel, a_perp, α_lc, Δ, N, r)

        new(
            Float64(N),
            Float64(T_parallel),
            Float64(A),
            Float64(α_lc),
            Float64(Δ),
            Float64(r),
            Int(M),
            a_parallel,
            a_perp,
            collect(Float64, subtracted.vdjs),
            collect(Float64, subtracted.a_par_js),
            collect(Float64, subtracted.a_perp_js),
            collect(Float64, subtracted.Njs),
        )
    end
end

# Evaluates the distribution at one point (v_parallel, v_perp) [m/s]
function (f::SubtractedBiMaxwellian)(v_parallel, v_perp)
    # Background bi-Maxwellian f₀
    prefactor = f.N / (π^(3/2) * f.a_perp^2 * f.a_parallel)
    f0 = prefactor * exp(-v_parallel^2 / f.a_parallel^2) * exp(-v_perp^2 / f.a_perp^2)

    # Sum of the subtracted Maxwellians f̂
    f̂ = 0.0
    for j in eachindex(f.v_dj)
        if iszero(f.Njs[j])
            continue
        end
        ajpa = f.aj_parallel[j]
        ajpe = f.aj_perp[j]
        f̂ += f.Njs[j] / (π^(3/2) * ajpe^2 * ajpa) *
                 exp(-(v_parallel - f.v_dj[j])^2 / ajpa^2) *
                 exp(-v_perp^2 / ajpe^2)
    end

    # Return the phase space density at the evaluated point
    return f0 - f̂
end
