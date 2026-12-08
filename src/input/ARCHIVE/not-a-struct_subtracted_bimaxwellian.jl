function subtracted_bimaxwellian(
    v_parallel,
    v_perp,
    N::Float64,
    T_parallel::Float64,
    A::Float64,
    α_lc::Float64,
    Δ::Float64,
    r::Float64,
    M::Int
)

    a2_parallel = 2 * T_parallel * eV_in_J / mₑ
    a_parallel = sqrt(a2_parallel)
    a2_perp = a2_parallel * (A + 1)
    v2_parallel = v_parallel.^2
    v2_perp = v_perp.^2

    # Helper for f0
    function f0(v2_parallel, v2_perp)
        prefactor = N / (π^(3/2) * a2_perp * a_parallel)
        exp_parallel = @. exp(- (v2_parallel)/(a2_parallel))
        exp_perp = @. exp(- (v2_perp) / (a2_perp))

        return @. prefactor * exp_parallel * exp_perp
    end

    v_dj = @. (5 * range(-M, M) * a_parallel) / (M)
    aj_perp = v_dj .* tan(α_lc)
    aj_parallel = fill(r * (v_dj[2] - v_dj[1]), length(-M:M))
    Njs, _, _, _ = compute_Nj(M, a_parallel, sqrt(a2_perp), α_lc, Δ, N, r)

    f_hat = 0.0

    for j in eachindex(v_dj)
        ajpa = aj_parallel[j]
        ajpe = aj_perp[j]
        iszero(Njs[j]) && continue
        f_hat += Njs[j] / (π^(3/2) * ajpe^2 * ajpa) *
                 exp(-(v_parallel - v_dj[j])^2 / ajpa^2) *
                 exp(-v_perp^2 / ajpe^2)
    end

    return f0(v2_parallel, v2_perp) .- f_hat

end
