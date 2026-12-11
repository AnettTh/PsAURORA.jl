using LinearAlgebra

"""
    PlasmaState

# TODO: Check that this is correct, also find reference for it.
Cold plasma parameters along a magnetic field line, as a function of magnetic latitude.

# Fields

- `λ_grid`: Magnetic latitude grid for the plasma to be evaluated over, taken from the field
  line struct [rad].
- `n_e`: Cold electron number density along `λ_grid` [m⁻³].
- `Ω_e`: Electron gyrofrequency along `λ_grid` [rad/s].
- `ω_pe`: Electron plasma frequency along `λ_grid` [rad/s].
- `ω_lb`: Lower-band chorus wave frequency range [rad/s].       # NOTE: This can be removed once all of the test-scripts are archived in favor for real scripts
- `ne_model`: Model used to make the density distribution.
- `Ω_e_eq`: Electron gyrofrequency at the equator (the smallest value along the field line)
  [rad/s], used as a reference when constructing the wave.

# Constructor

    PlasmaState(
    fieldline::AbstractFieldLine,
    ne_model::AbstractDensityModel;
    lb_low=0.1,
    lb_high=0.5,
    n_ω=5,
)

Populates the `PlasmaState` struct by computing the gyrofrequency `Ω_e` using the field
strength from the magnetic field model, the plasma frequency `ω_pe` from the electron
density model and the lower-band chorus frequency range `ω_lb` as fractions `lb_low` to
`lb_high` of `Ω_e` at the equator, `Ω_e_eq`. For the latter, the default range is 0.1Ωₑ to
0.5Ωₑ with a length of `n_ω`.
"""
struct PlasmaState{M<:AbstractDensityModel}
    λ_grid::Vector{Float64}
    n_e::Vector{Float64}
    Ω_e::Vector{Float64}
    ω_pe::Vector{Float64}
    ω_lb::Vector{Float64}
    ne_model::M
    Ω_e_eq::Float64
end

function PlasmaState(
    fieldline::AbstractFieldLine,
    ne_model::AbstractDensityModel;
    lb_low=0.1,
    lb_high=0.5,
    n_ω=5,
)
    issorted(fieldline.λs) || throw(ArgumentError(
        "Latitude is not monotonic along the line, so it cannot be used as a lookup grid"
    ))

    # Calculate gyrofrequency along the fieldline
    Ω_e = @. abs(qₑ) * fieldline.Bs / mₑ

    # Calculate the density and plasma frequency along the fieldline
    n_e = [
        ne_model(Cartesian(x, y, z))
        for (x, y, z) in zip(fieldline.xs, fieldline.ys, fieldline.zs)
    ]
    ω_pe = @. sqrt(n_e * qₑ^2 / (mₑ * ε₀))

    # Find the gyrofrequency at the equator, used to define the whistler frequency range
    Ω_e_eq = abs(qₑ) * fieldline.B_eq / mₑ
    ω_lb = collect(range(Ω_e_eq*lb_low, Ω_e_eq*lb_high, length=n_ω))

    return PlasmaState(fieldline.λs, n_e, Ω_e, ω_pe, ω_lb, ne_model, Ω_e_eq)
end

function PlasmaState(ne_model::AbstractDensityModel; kwargs...)
    return PlasmaState(ne_model.fieldline, ne_model; kwargs...)
end

function Base.show(io::IO, plasma::PlasmaState)
    println(io, "PlasmaState:")
    println(io, "  Latitude range used   = $(round(rad2deg(plasma.λ_grid[1]), digits=1))°" *
                " to $(round(rad2deg(plasma.λ_grid[end]), digits=1))°" *
                " ($(length(plasma.λ_grid)) points)")
    println(io, "  Density range used    = $(round(minimum(plasma.n_e)/1e6, digits=2)) - " *
                "$(round(maximum(plasma.n_e)/1e6, digits=2)) cm⁻³")
    println(io, "  Ωₑ at equator         = $(round(plasma.Ω_e_eq, digits=1)) rad/s")
    println(io, "  ω (lower band chorus) = $(round(plasma.ω_lb[1], digits=1)) - " *
                "$(round(plasma.ω_lb[end], digits=1)) rad/s")
    return nothing
end
