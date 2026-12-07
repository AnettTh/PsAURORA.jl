"""
    FluxSlice

Stores the flux `I(E, t)` for some pitch-angle `α` [°], at some constant position `dx` [km]
representing the eastward drift of particles in a patch.

- `E_keV_edges`: Energy bin edges [keV] of length nE + 1.
- `E_keV`: Energy bin centres [keV] of length nE.
- `t`: Time grid [s], measured from first arriving particle.
- `I`: [E, t], flux per energy bin
- `dx_km_requested`: Eastward drift position requested [km].
- `dx_window`: Edges of the window [km].
- `α_deg_requested`: Requested equatorial pitch angles, used for the Maxwellian [°].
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
    iμ = argmin(abs.(F.α .- α_deg))
    isapprox(F.α[iμ], α_deg) || error(
        "α = $(α_deg)° is not in the table, available: $(F.α)°"
    )
    return iμ
end


function Base.show(io::IO, S::FluxSlice)
    print(
        io,
        "FluxSlice(dx ∈ $(round.(S.dx_window, digits=3)) km, " *
        "α₀ = $(S.α_deg)°, $(length(S.E_keV)) energies × $(length(S.t)) times)"
    )
end
