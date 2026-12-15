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
function DentonDensity(fieldline::AbstractFieldLine; duct_enhancement::Float64=0.0)
    # If max distance is above treshold, use threshold as bin. Still throws for lower limit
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

function DentonDensity(fieldline::AbstractFieldLine, L::Real; duct_enhancement::Float64=0.0)
    R_max = Float64(L) * RE
    return DentonDensity(
        R_max,
        0.0,
        duct_enhancement,
        L,
        L,
        fieldline.magnetic_field,
        fieldline
    )
end

function IriDensity(condition::StormConditions, ref::LTPReference; height=85:1:3000)
    # Time and position of the profile, from the arguments
    t = condition.t
    year, month, day = Dates.year(t), Dates.month(t), Dates.day(t)
    hour, minute = Dates.hour(t), Dates.minute(t)

    lat, lon = ref.lat_deg, ref.lon_deg

    datetime = pyimport("datetime")
    time = datetime.datetime(year, month, day, hour, minute, 0)
    iri_data = redirect_stdio(stdout=devnull, stderr=devnull) do
        # import iri2020 model from the Python package 'iri2020'
        iri2020 = pyimport("iri2020")
        # run the model and return result
        iri2020.IRI(time, Py([height[1], height[end], step(height)]), Py(lat), Py(lon))
    end

    # convert the Python Dataset to a DataArray
    iri_data = iri_data.to_dataarray()
    # convert from Python array to Julia array
    iri_data = pyconvert(Array, iri_data)
    iri_data = iri_data[:, :, 1]                                                      # <<< CHANGED

    # Rows must be heights; transpose if the quantities came along the rows          # <<< NEW
    if size(iri_data, 1) != length(height)                                             # <<< NEW
        iri_data = permutedims(iri_data)                                               # <<< NEW
    end                                                                                # <<< NEW
    size(iri_data, 1) == length(height) || error(                                      # <<< NEW
        "IRI returned $(size(iri_data)) values, expected $(length(height)) heights"     # <<< NEW
    )                                                                                  # <<< NEW

    # add a column with the altitude
    iri_data = hcat(Vector(height), iri_data)

    # Validate: check that IRI didn't return all -1 sentinel values
    # (this happens when iri2020's solar index data files don't cover the requested date)
    if all(iri_data[:, 2:5] .== -1)  # ne, Tn, Ti, Te
        error("IRI-2020 returned all -1 sentinel values for $(year)-$(lpad(month,2,'0'))-" *
              "$(lpad(day,2,'0')) $(lpad(hour,2,'0')):$(lpad(minute,2,'0')) UT at " *
              "($(lat)°N, $(lon)°E).\n" *
              "This can mean the iri2020 package's bundled solar index data files " *
              "(apf107.dat, ig_rz.dat) do not cover the requested date.\n")
    end

    # add a header with the name of columns
    iri_data = vcat(["height(km)" "ne(m-3)" "Tn(K)" "Ti(K)" "Te(K)" "nO+(m-3)" "nH+(m-3)" "nHe+(m-3)" "nO2+(m-3)" "nNO+(m-3)" "nCI(m-3)" "nN+(m-3)" "NmF2" "hmF2" "NmF1" "hmF1" "NmE" "hmE" "TEC" "EqVertIonDrift" "foF2"], iri_data)
    parameters = (; year, month, day, hour, minute, lat, lon, height)
    return iri_data, parameters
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
    n_e = denton_density_model(position, model.R_max, model.L_Denton_bin)
    return n_e * (1.0 + model.duct_enhancement)
end

function electron_density(model::FieldDependentDensity, position::Cartesian)
    B_here = norm(model.magnetic_field(position))
    return model.n_eq * (B_here / model.B_eq)^2
end

# Make callable as functions
(model::AbstractDensityModel)(position::Cartesian) = electron_density(model, position)

# Multi-line version, used at the REPL
function Base.show(io::IO, d::DentonDensity)
    println(io, "DentonDensity:")
    println(io, "  L-bin used       = $(d.L_Denton_bin)")
    print(io,   "  Duct enhancement = $(d.duct_enhancement)")
    return nothing
end

function Base.show(io::IO, d::FieldDependentDensity)
    println(io, "FieldDependentDensity:")
    println(io,   "  Equatorial density = $(round(d.n_eq / 1e6, digits=3)) cm⁻³ (n ∝ B²)")
    print(io,     "  Duct enhancement   = $(d.duct_enhancement)")
    return nothing
end
