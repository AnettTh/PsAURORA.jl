"""
    compute_flux(flux::InputFlux{<:EdgeSpectrum, ConstantModulation}, model::AuroraModel, t)

Gets the flux at the top of the ionosphere, given an `InputFlux` constructed as an
`EdgeSpectrum`, meaning that it is distributed in the east-west direction, with an onset,
both spatially and temporally. Once an energy is on, it stays on throughout the simulation.

# Arguments

- `flux`: An [`InputFlux`] describing the precipitation.
- `model`: An [`AuroraModel`] with grids and atmosphere/ionosphere.
- `t`: Simulation time grid (s). Range or Vector.

# Returns

- `Ie_top`: Electron number flux (#e⁻/m²/s), an array of `[n_beams, n_t, n_E]`.
"""
function compute_flux(
    flux::InputFlux{<:EdgeSpectrum, ConstantModulation},
    model::AuroraModel,
    t
)
    # Get the parameters used to construct the distribution
    s = flux.spectrum
    p = s.distribution_params

    # Get the grids from the model
    E_edges = model.energy_grid.E_edges                     # [eV]
    E_centers = model.energy_grid.E_centers                 # [eV]
    μ_center = model.pitch_angle_grid.μ_center
    Ω_beam = beam_weight(model.pitch_angle_grid.θ_lims)

    # Get μ for the current α
    α_rad = deg2rad(s.fits.α_deg)
    cos_α = cos(α_rad)

    # Flux and onset time for each model energy bin (independent of time)
    n_E = length(E_centers)
    Φ_bin = zeros(n_E)          # per sr, in this model bin
    t0_bin = fill(Inf, n_E)     # onset time [s], Inf = never on

    for iE in 1:n_E
        E_keV = E_centers[iE] / 1e3

        # Only energies on the inside of the edge at this position
        if !is_inside_patch(s, E_keV)
            continue
        end

        # Edges of this model energy bin [eV]
        E_low = E_edges[iE]
        E_high = E_edges[iE + 1]

        # Get number flux per sr in this bin, divided by cos(α) to give along-beam intensity
        Φ_bin[iE] = number_flux(E_low, E_high, α_rad, p) / cos_α
        t0_bin[iE] = s.fits.t0_fit(E_keV)
    end

    # Fill the downward beams from the onset time onwards
    Ie_top = zeros(length(μ_center), length(t), n_E)

    for (k, tk) in enumerate(t)
        # Time since the start of the simulation [s]
        τ = tk - t[1]

        for iE in 1:n_E
            # Continue if no flux
            if Φ_bin[iE] == 0
                continue
            end
            # Continue if before onset time
            if τ < t0_bin[iE]
                continue
            end
            # Fill the current value of the input flux
            for i_μ in flux.beams
                # If there are beams going upward, skip them
                if μ_center[i_μ] ≥ 0
                    continue
                end
                Ie_top[i_μ, k, iE] = Φ_bin[iE] * Ω_beam[i_μ]
            end
        end
    end

    return Ie_top
end
