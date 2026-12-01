struct TableSpectrum <: AbstractSpectrum
    slice::FluxSlice

    function TableSpectrum(slice::FluxSlice)
        all(>=(0), slice.I) || error("The flux slice contains negative values")
        any(>(0), slice.I) || error(
            "The flux slice is empty: no energies fall in the dx window " *
            "$(slice.dx_window) km at α₀ = $(slice.α_deg)°"
        )
        new(slice)
    end
end
TableSpectrum(F::InputFluxTable, dx_km, α_deg) = TableSpectrum(FluxSlice(F, dx_km, α_deg))

function Base.show(io::IO, s::TableSpectrum)
    print(io, "TableSpectrum(dx = $(s.slice.dx_km_requested) km, α₀ = $(s.slice.α_deg)°)")
end

function compute_flux(
    flux::InputFlux{<:TableSpectrum, ConstantModulation},
    model::AuroraModel,
    t
)
    S         = flux.spectrum.slice
    E_centers = model.energy_grid.E_centers          # [eV]
    ΔE        = model.energy_grid.ΔE                 # [eV]
    μ_center  = model.pitch_angle_grid.μ_center
    Ω_beam    = beam_weight(model.pitch_angle_grid.θ_lims)

    Ie_top   = zeros(length(μ_center), length(t), length(E_centers))
    ΔE_table = diff(S.E_keV_edges) .* 1e3            # [eV]
    cos_α    = cosd(S.α_deg)

    for iE in eachindex(E_centers)
        E_keV = E_centers[iE] / 1e3
        (S.E_keV_edges[1] ≤ E_keV < S.E_keV_edges[end]) || continue
        jE = searchsortedlast(S.E_keV_edges, E_keV)

        for (k, tk) in enumerate(t)
            τ = tk - t[1]
            τ < S.t[1] && continue
            it = min(searchsortedlast(S.t, τ), length(S.t))

            Φ = S.I[jE, it] / ΔE_table[jE] * ΔE[iE] / cos_α      # per sr, in this model bin
            Φ == 0 && continue

            for i_μ in flux.beams
                μ_center[i_μ] ≥ 0 && continue
                Ie_top[i_μ, k, iE] = Φ * Ω_beam[i_μ]
            end
        end
    end
    return Ie_top
end

function Base.show(io::IO, ::MIME"text/plain", s::TableSpectrum)
    S = s.slice

    # Energies that have switched on by the end of the time grid
    on = findall(>(0), S.I[:, end])
    E_range = isempty(on) ? "none" :
        "$(round(S.E_keV_edges[first(on)], digits=2)) – $(round(S.E_keV_edges[last(on) + 1], digits=2)) keV"

    # First time step with any flux
    it0 = findfirst(k -> any(>(0), view(S.I, :, k)), eachindex(S.t))
    t_first = isnothing(it0) ? "never" : "$(round(S.t[it0], digits=3)) s"

    println(io, "TableSpectrum:")
    println(io, "├── Position:        dx = $(S.dx_km_requested) km, window $(round.(S.dx_window, digits=3)) km")
    println(io, "├── Pitch angle:     α₀ = $(S.α_deg)° (requested $(S.α_deg_requested)°)")
    println(io, "├── Energies on:     $E_range")
    println(io, "├── First flux at:   t = $t_first")
    println(io, "├── Time grid:       0 – $(round(S.t[end], digits=3)) s, $(length(S.t)) steps")
    print(io,   "└── Peak flux:       $(round(maximum(S.I), sigdigits=3)) e⁻/m²/s/sr per energy bin")
end
