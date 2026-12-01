"""
    FluxSlice

Stores the flux `I(E, t)` for some pitch-angle `α` [°], at some constant position `dx` [km]
representing the eastward drift of particles in a patch.

- `E_keV_edges`: Energy bin edges [keV] of length nE + 1.
- `E_keV`: Energy bin centres [keV] of length nE.
- `t`: Time grid [s], measured from first arriving particle.
- `I`: [E, t], flux per energy bin
- `dx_km`: Eastward drift position requested [km].
- `dx_window`: Edges of the window [km].
- `α_deg`: Equatorial pitch angles, used for the Maxwellian [°].
"""
struct FluxSlice
    E_keV_edges::Vector{Float64}
    E_keV::Vector{Float64}
    t::Vector{Float64}
    I::Matrix{Float64}
    dx_km_requested::Float64
    dx_window::Tuple{Float64, Float64}
    α_deg_requested::Float64
    α_deg::Float64
end


function FluxSlice(F::InputFluxTable, dx_km_requested, α_deg_requested)
    # Find the index of the requested position and pitch-angle
    ik = find_dx_window_index(F, dx_km_requested)
    ik == 0 && error(
        "dx = $dx_km_requested km is outside the table, range: $(extrema(F.dx_edges)) km"
    )
    iμ = find_pitch_angle_index(F, α_deg_requested)
    I_slice = F.I[:, :, ik, iμ]

    # A window with no energies in it gives zero flux for the whole run
    any(>(0), I_slice) || @warn "This slice has no flux"

    return FluxSlice(
        F.E_keV_edges,
        F.E_keV,
        F.t,
        I_slice,
        dx_km_requested,
        (F.dx_edges[ik], F.dx_edges[ik+1]),
        α_deg_requested,
        F.α[iμ],
    )
end


# Flux at energy E_keV and time t (t = 0 is the first arrival in the data)
function flux_at_E_t(S::FluxSlice, E_keV, t; per_keV=false)
    # Check if the requested energy and time is contained in the slice
    (S.E_keV_edges[1] ≤ E_keV < S.E_keV_edges[end]) || return 0.0
    t < S.t[1] && return 0.0

    # Find the corresponding index to the requested energy and time
    iE = searchsortedlast(S.E_keV_edges, E_keV)
    it = min(searchsortedlast(S.t, t), length(S.t))

    # Return the value for the flux, either per keV, or for the entire energy bin
    Φ = S.I[iE, it]
    return per_keV ? Φ / (S.E_keV_edges[iE+1] - S.E_keV_edges[iE]) : Φ
end

function Base.show(io::IO, S::FluxSlice)
    print(
        "FluxSlice(dx ∈ $(round.(S.dx_window, digits=3)) km, " *
        "α₀ = $(S.α_deg)°, $(length(S.E_keV)) energies × $(length(S.t)) times)"
    )
end
