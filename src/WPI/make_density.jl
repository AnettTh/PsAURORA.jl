using LinearAlgebra

# Density models for plasma electron number density along field lines.
# Implements AbstractDensityModel interface with ConstantDensity and DentonDensity.

"""
    AbstractDensityModel

Abstract type for electron density models along magnetic field lines.
"""
abstract type AbstractDensityModel end

# TODO: Make this into the ∝ B²(?)-model, for comparison?
"""
    ConstantDensity(n_e)

Constant electron density model.
"""
struct ConstantDensity <: AbstractDensityModel
    n_e::Float64    # Electron number density [m⁻³]
end

"""
    DentonDensity

Density model along a magnetic field line, as described by Denton et al. (2002).

# Fields

- `R_max`: Maximum radial distance along field line [m].
- `ϕ_eq`: Equatorial longitude [rad].
- `duct_enhancement`: Fraction of density enhancement, 0.0 is used when `not-ducted`.
- `R_eq`: Position at equator [RE].
- `L_Denton_bin`: L for the bin used when constructing the density model.
- `magnetic_field`: Magnetic field model struct of type `AbstractMagneticField`.
- `fieldline`: Field line struct of type `AbstractFieldLine`.
"""
struct DentonDensity{F<:AbstractMagneticField} <: AbstractDensityModel
    R_max::Float64
    ϕ_eq::Float64
    duct_enhancement::Float64
    R_eq::Float64
    L_Denton_bin::Float64
    magnetic_field::F
    fieldline::AbstractFieldLine
end


"""
    DentonDensity(fieldline::AbstractFieldLine; duct_enhancement::Float64=0.0)
    DentonDensity(::typeof(dipole_field), L::Real; duct_enhancement::Float64=0.0)

Constructor for running the Denton density model with either arbitrary magnetic field, or
using an analytical solution for a dipole field.

# Arguments

- `fieldline`: Structure holding the magnetic fieldline to be used.
- `L`: L-shell of initial position.

# Keyword Arguments

- `duct_enhancement`: Fraction of enhancement added to the initial density to simulate
  ducting, default is no ducting, i.e. `0.0`.

# Returns

- A struct holding the necessary information to run the Denton density model.

"""
function DentonDensity(fieldline::AbstractFieldLine; duct_enhancement::Float64=0.0)
    # If the max distance is above the treshold, use the threshold as the bin. Still throws
    # for lower limit
    R_eq = fieldline.r_eq / RE
    L_bin = min(R_eq, 8.2)

    return DentonDensity(
        fieldline.r_max,
        fieldline.ϕ_eq,
        duct_enhancement,
        R_eq,
        L_bin,
        fieldline.magnetic_field,
        fieldline
        )
end

function DentonDensity(magnetic_field::DipoleMagneticField, L::Real; duct_enhancement=0.0)
    R_max = Float64(L) * RE
    return DentonDensity(R_max, 0.0, duct_enhancement, L, L, magnetic_field)
end


"""
    electron_density(model::AbstractDensityModel, position::Cartesian)
    electron_density(model::ConstantDensity, L, λ)

Compute the electron number density at a position, using the given density model.

The `Cartesian` form works for all density models. The `(L, λ)` form is only defined for
`ConstantDensity`, which does not depend on position.

The models are also callable: `model(position)` and `model(L, λ)` are the same as
`electron_density(model, position)` and `electron_density(model, L, λ)`.

# Arguments

- `model`: Density model used for the computation.
- `position`: Position in SM coordinates [m].
- `L`: L-shell of current position.
- `λ`: Magnetic latitude of current position [rad].

# Returns

- Electron number density [m⁻³]. For `DentonDensity` this also include the duct enhancement.
"""
function electron_density(model::ConstantDensity, L, λ)
    return model.n_e
end

function electron_density(model::DentonDensity, position::Cartesian)
    n_e = denton_density_model(position, model.R_max, model.L_Denton_bin)
    return n_e * (1.0 + model.duct_enhancement)
end

function electron_density(model::ConstantDensity, position::Cartesian)
    return model.n_e
end

# Make both callable as functions
(model::ConstantDensity)(L, λ) = electron_density(model, L, λ)
(model::AbstractDensityModel)(position::Cartesian) = electron_density(model, position)

# One-line version
function Base.show(io::IO, d::DentonDensity)
    print(io, "DentonDensity(L-bin = $(d.L_Denton_bin), ",
              "duct enhancement = $(d.duct_enhancement))")
    return nothing
end

# Multi-line version, used at the REPL
function Base.show(io::IO, ::MIME"text/plain", d::DentonDensity)
    println(io, "DentonDensity:")
    println(io, "  L-bin:            $(d.L_Denton_bin)")
    print(io,   "  Duct enhancement: $(d.duct_enhancement)")
    return nothing
end
