using LinearAlgebra

# Density models for plasma electron number density along field lines.
# Implements AbstractDensityModel interface with FieldDependentDensity and DentonDensity.

"""
    AbstractDensityModel

Abstract type for electron density models along magnetic field lines.
"""
abstract type AbstractDensityModel end

"""
    FieldDependentDensity(fieldline::AbstractFieldLine, n_eq)

Density model where nₑ ∝ B², i.e. has a constant ratio ωₚₑ / Ωₑ along the field line.

# Fields

- `n_eq`: Electron density at the magnetic equator [m⁻³].
- `B_eq`: Field strength at the magnetic equator [T].
- `magnetic_field`: Magnetic field model used to evaluate the current field-strength `|B|`.
- `fieldline`: The field line used to build the magnetic field model.
- `duct_enhancement`: Fraction of density enhancement, 0.0 is used when `not-ducted`.

# Constructors

    FieldDependentDensity(
    fieldline::AbstractFieldLine,
    n_eq;
    duct_enhancement::Float64=0.0
)
    FieldDependentDensity(
    fieldline::AbstractFieldLine,
    conditions::StormConditions,
    ref::LTPReference;
    iri_height=85:1:1000,
    duct_enhancement::Float64=0.0,
)

# TODO: Describe them
"""
struct FieldDependentDensity{F<:AbstractMagneticField, L<:AbstractFieldLine} <: AbstractDensityModel
    n_eq::Float64
    B_eq::Float64
    magnetic_field::F
    fieldline::L
    duct_enhancement::Float64
end

function FieldDependentDensity(
    fieldline::AbstractFieldLine,
    n_eq;
    duct_enhancement::Float64=0.0
)
    return FieldDependentDensity(
        Float64(n_eq),
        fieldline.B_eq,
        fieldline.magnetic_field,
        fieldline,
        duct_enhancement,
    )
end

function FieldDependentDensity(
    fieldline::AbstractFieldLine,
    conditions::StormConditions,
    ref::LTPReference;
    iri_height=85:1:1000,
    duct_enhancement::Float64=0.0,
)
    n_eq = n_eq_from_iri(fieldline, conditions, ref; iri_height=iri_height)
    return FieldDependentDensity(fieldline, n_eq; duct_enhancement=duct_enhancement)
end

"""
    n_eq_from_iri(
    fieldline::AbstractFieldLine,
    conditions::StormConditions,
    ref::LTPReference;
    iri_height=85:1:1000
)

Gets equatorial density from IRI assuming that `nₑ∝B²`.

# TODO: Describe!
"""
function n_eq_from_iri(
    fieldline::AbstractFieldLine,
    conditions::StormConditions,
    ref::LTPReference;
    iri_height=85:1:1000
)
    # Get density and height at top of the IRI profile
    iri = IRI_density(conditions, ref; height=iri_height)
    has_data = iri.n_e .> 0
    if !any(has_data)
        error("IRI returned no valid densities for heights $(iri_height)")
    end
    h_top_km = iri.height[has_data][end]
    n_e_top = iri.n_e[has_data][end]

    return n_eq_from_ionosphere(fieldline, h_top_km, n_e_top)
end

"""
    n_eq_from_ionosphere(fieldline::AbstractFieldLine, h_top_km, n_e_top)

TODO: Describe!
"""
function n_eq_from_ionosphere(fieldline::AbstractFieldLine, h_top_km, n_e_top)
    R_top = 1 + h_top_km * 1e3 / RE

    # Northern half: from the equator to the northern footpoint
    north = fieldline.i_eq:length(fieldline.rs)
    R = fieldline.rs[north] ./ RE

    # Shape (B/B_eq)² along the line, from n_eq = 1
    shape = PlasmaState(FieldDependentDensity(fieldline, 1.0)).n_e[north]

    # Find the two points around R_top (R decreases towards the footpoint)
    i_top = 0
    for i in 1:length(R) - 1
        if R[i] ≥ R_top ≥ R[i + 1]
            i_top = i
            break
        end
    end
    if i_top == 0
        error("R_top = $(R_top) RE is not on the northern half of the field line")
    end

    # Linear interpolation in log(shape) between the two points
    f = (R[i_top] - R_top) / (R[i_top] - R[i_top + 1])
    log_shape_top = (1 - f) * log(shape[i_top]) + f * log(shape[i_top + 1])
    shape_top = exp(log_shape_top)

    return n_e_top / shape_top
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
- `extrapolated`: Option to use extrapolated values outside the valid region of the model.
"""
struct DentonDensity{F<:AbstractMagneticField} <: AbstractDensityModel
    R_max::Float64
    ϕ_eq::Float64
    duct_enhancement::Float64
    R_eq::Float64
    L_Denton_bin::Float64
    magnetic_field::F
    fieldline::AbstractFieldLine
    extrapolated::Bool
end


"""
    DentonDensity(fieldline::AbstractFieldLine; duct_enhancement::Float64=0.0)
    DentonDensity(fieldline::AbstractFieldLine, L::Real; duct_enhancement=0.0)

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
function DentonDensity(
    fieldline::AbstractFieldLine;
    extrapolated::Bool=false,
    duct_enhancement::Float64=0.0
    )

    # Convert to Earth-radii
    R_eq = fieldline.r_eq / RE

    # Cap the R_max used if the model should not extrapolate
    if extrapolated
        L_bin = R_eq
    else
        L_bin = min(R_eq, 8.2)
    end

    return DentonDensity(
        fieldline.r_max,
        fieldline.ϕ_eq,
        duct_enhancement,
        R_eq,
        L_bin,
        fieldline.magnetic_field,
        fieldline,
        extrapolated,
        )
end

function DentonDensity(
    fieldline::AbstractFieldLine,
    L::Real;
    extrapolated::Bool=false,
    duct_enhancement::Float64=0.0
)
    R_max = Float64(L) * RE
    return DentonDensity(
        R_max,
        0.0,
        duct_enhancement,
        L,
        L,
        fieldline.magnetic_field,
        fieldline,
        extrapolated,
    )
end


"""
    IRI_density(condition::StormConditions, ref::LTPReference; height=85:1:1000)

TBW
"""
function IRI_density(condition::StormConditions, ref::LTPReference; height=85:1:1000)
    # Time and position of the profile, from the arguments
    t = condition.t
    year, month, day = Dates.year(t), Dates.month(t), Dates.day(t)
    hour, minute = Dates.hour(t), Dates.minute(t)
    lat, lon = ref.lat_deg, ref.lon_deg

    # Get the IRI-data using Python
    datetime = pyimport("datetime")
    time = datetime.datetime(year, month, day, hour, minute, 0)
    iri_data = redirect_stdio(stdout=devnull, stderr=devnull) do
        # Import iri2020 model from the Python package 'iri2020'
        iri2020 = pyimport("iri2020")
        # Run the model and return result
        iri2020.IRI(time, Py([height[1], height[end], step(height)]), Py(lat), Py(lon))
    end

    # Convert from Python dataset to something Julia can read
    n_e_py = iri_data["ne"]
    n_e = pyconvert(Vector{Float64}, n_e_py.values.squeeze())

    return (n_e=n_e, height=height)
end


struct HybridDensity{F<:FieldDependentDensity, D<:DentonDensity} <: AbstractDensityModel
    iri_height_km::Vector{Float64}
    iri_n_e::Vector{Float64}
    fieldline::AbstractFieldLine
    field_dependent::F
    denton::D
    duct_enhancement::Float64
end

function HybridDensity(
    fieldline::AbstractFieldLine,
    conditions::StormConditions,
    ref::LTPReference;
    duct_enhancement::Float64=0.0
)
    # Find nₑ(h) using IRI
    iri_height = 85:1:Int(z_ionosphere / 1e3)
    iri = IRI_density(conditions, ref; height=iri_height)
    has_data = iri.n_e .> 0
    if !any(has_data)
        error("There is no valid density in the IRI model for hieghts $(iri_height) km")
    end
    iri_height_km = Float64.(iri.height[has_data])
    iri_n_e = iri.n_e[has_data]

    # Find nₑ∝B² with IRI as basis
    n_eq = n_eq_from_ionosphere(fieldline, iri_height_km[end], iri_n_e[end])
    field_dependent = FieldDependentDensity(fieldline, n_eq)

    # Find nₑ using Denton's density model with extrapolated nₑ₀ and α
    denton = DentonDensity(fieldline; extrapolated=true)
    return HybridDensity(iri_height_km, iri_n_e, fieldline, field_dependent, denton, duct_enhancement)
end

"""
    electron_density(model::AbstractDensityModel, position::Cartesian)

Compute the electron number density at a position, using the given density model.

The `Cartesian` form works for all density models. The models are also callable:
`model(position)` is the same as `electron_density(model, position)`.

# Arguments

- `model`: Density model used for the computation.
- `position`: Position in SM coordinates [m].

# Returns

- Electron number density [m⁻³]. For `DentonDensity` this also include the duct enhancement.
"""
function electron_density(model::DentonDensity, position::Cartesian)
    n_e = denton_density_model(
        position,
        model.R_max,
        model.L_Denton_bin;
        extrapolated=model.extrapolated
    )
    return n_e * (1.0 + model.duct_enhancement)
end

function electron_density(model::FieldDependentDensity, position::Cartesian)
    B_here = norm(model.magnetic_field(position))
    return model.n_eq * (B_here / model.B_eq)^2
end

function electron_density(model::HybridDensity, position::Cartesian)
    r = sqrt(position.x^2 + position.y^2 + position.z^2)
    h_km = (r - RE) / 1e3

    n_B2 = electron_density(model.field_dependent, position)
    n_denton = electron_density(model.denton, position)
    n_e = max(n_B2, n_denton)

    return n_e * (1.0 + model.duct_enhancement)
end

# Make callable as functions
(model::AbstractDensityModel)(position::Cartesian) = electron_density(model, position)

# Multi-line version, used at the REPL
function Base.show(io::IO, d::DentonDensity)
    n_eq = d(Cartesian(d.R_max, 0.0, 0.0)) / (1.0 + d.duct_enhancement)
    println(io, "DentonDensity:")
    println(io, "  L-bin used         = $(d.L_Denton_bin)")
    println(io, "  Extrapolated       = $(d.extrapolated)")
    println(io, "  Equatorial density = $(round(n_eq / 1e6, digits=3)) cm⁻³")
    print(io,   "  Duct enhancement   = $(d.duct_enhancement)")
    return nothing
end

function Base.show(io::IO, d::FieldDependentDensity)
    println(io, "FieldDependentDensity:")
    println(io, "  Equatorial density = $(round(d.n_eq / 1e6, digits=3)) cm⁻³ (n ∝ B²)")
    print(io,   "  Duct enhancement   = $(d.duct_enhancement)")
    return nothing
end

function Base.show(io::IO, d::HybridDensity)
    println(io, "HybridDensity:")
    println(io, "  nₑ ∝ B², n_eq    = $(round(d.field_dependent.n_eq / 1e6, digits=3)) cm⁻³")
    println(io, "  Denton L-bin     = $(d.denton.L_Denton_bin) (extrapolated)")
    print(io,   "  Duct enhancement = $(d.duct_enhancement)")
    return nothing
end
