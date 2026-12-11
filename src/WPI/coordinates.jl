using Geodesy
using Dates

#-------------------------------------Coordinate types--------------------------------------
"""
    Cartesian

Cartesian coordinates, given in metres. In the code, it is used in SM coordinates, unless
stated otherwise.

# Fields
# TODO: Check that this is correct!
- `x`: Positive towards the sun [m].
- `y`: Positive towards dusk [m].
- `z`: Positive north along the dipole axis [m].

# Constructors

    Cartesian(x::Float64, y::Float64, z::Float64)
"""
struct Cartesian
    x::Float64
    y::Float64
    z::Float64
end


"""
    EastNorthUp

Cartesian coordinates centered at some reference point with a local tangent plane, pointing
east, north and up, given in metres.

# Fields

- `e`: Component pointing eastward from the reference [m].
- `n`: Component pointing northward from the reference [m].
- `u`: Component pointing upward from the reference [m].
"""
struct EastNorthUp
    e::Float64
    n::Float64
    u::Float64
end

"""
    LTPReference

Stores latitude, longitude and altitude of a reference point, used to construct a local
tangent plane, used as the reference for the east-north-up coordinate system. Here, the
coordinates are given in degrees rather than radians, as it is more natural to link them to
actual geographic locations.

# Fields

- `lat_deg`: latitude of the reference-position [°].
- `lon_deg`: longitude of the reference-position [°].
- `alt_m`: Altitude of the reference position [m].

# Constructors

    LTPReference(lat_deg, lon_deg, alt_m)
    LTPReference(name::Symbol)

The form using symbols looks up a station existing in the code, all at altitude 0:
`:longyearbyen`, `:tromso` or `:sodankyla`, throwing a `KeyError` for any name not yet added
to the list.
"""
struct LTPReference
    lat_deg::Float64
    lon_deg::Float64
    alt_m::Float64
    location::Symbol
end

const STATIONS = Dict(
    :longyearbyen => (78.22, 15.63, 0.0),
    :tromso       => (69.66, 18.94, 0.0),
    :sodankyla    => (67.37, 26.63, 0.0),
)

function LTPReference(name::Symbol)
    haskey(STATIONS, name) || error(
        "Unknown station :$name, available: $(join(keys(STATIONS), ", "))"
    )
    lat, lon, alt = STATIONS[name]
    return LTPReference(lat, lon, alt, name)
end

function LTPReference(lat_deg, lon_deg, alt_m=0.0; location::Symbol=:custom)
    return LTPReference(Float64(lat_deg), Float64(lon_deg), Float64(alt_m), location)
end

function Base.show(io::IO, ref::LTPReference)
    println(io, "LTPReference:")
    println(io, "  Location  = :$(ref.location)")
    println(io, "  Latitude  = $(round(ref.lat_deg, digits=2))°")
    println(io, "  Longitude = $(round(ref.lon_deg, digits=2))°")
    print(io,   "  Altitude  = $(round(ref.alt_m, digits=1)) m")
    return nothing
end

#-------------------------------MAKING COORDINATE TRANSFORMS--------------------------------

# Solar coefficients and subsolar point is found using code from Laundal and Richmond (2017)
# , appendix C
"""
    solar_coefficients(year::Int)

Calculates the solar coefficients used further to make the conversions from
latitude-lingitude-altitude coordinates to solar-magnetic coordinates.

# Fields

- `year`: Integer representation of the year to use for the calculation.

# Returns

A named tuple `(yr, leapdays, l0, g0)`:

- `yr`: Years since 2000.
- `leapdays`: Number of leap days counted from 1601, offset so that it is 5 for 2020.
- `l0`: Mean longitude of the Sun at the reference epoch of that year [°].
- `g0`: Mean anomaly of the Sun at the reference epoch of that year [°].

# References

- Laundal and Richmond (2017), appendix C.
"""
function solar_coefficients(year::Int)
    yr = year - 2000
    leapdays = floor(Int, (year - 1601) / 4) - 99
    if year ≤ 1900
        leapdays += 3 - floor(Int, (year - 1601) / 100)
    end

    l0 = -79.549 + (-0.238699  * (yr - 4 * leapdays) + 3.08514e-2 * leapdays)
    g0 = -2.472  + (-0.2558905 * (yr - 4 * leapdays) - 3.79617e-2 * leapdays)

    return (yr=yr, leapdays=leapdays, l0=l0, g0=g0)
end

"""
    subsolar_point(year::Int, doy::Int, ut::Real)

Calculates the subsolar colatitude and subsolar longitude, based on the given year, DOY and
time.

# Arguments

- `year`: Current year as integer.
- `doy`: Current day-of-the-year as an integer.
- `ut`:
"""
function subsolar_point(year::Int, doy::Int, ut::Real)
    # Get the solar coefficients
    c = solar_coefficients(year)

    df = (ut/86400 - 1.5) + doy        # Days since the reference epoch
    l_deg = c.l0 + 0.9856474 * df      # Mean longitude of the sun
    g_deg = c.g0 + 0.9856003 * df      # Mean anomaly of the sun

    # Ecliptic longitude of the sun
    g_rad = deg2rad(g_deg)
    λ_deg = l_deg + 1.915 * sin(g_rad) + 0.020 * sin(2*g_rad)
    sin_λ = sind(λ_deg)

    # Obliquity of the ecliptic
    n = df + 365 * c.yr + c.leapdays
    ε_deg = 23.439 - 4.0e-7 * n

    # Right ascension and declination
    α = rad2deg(atan(cosd(ε_deg) * sin_λ, cosd(λ_deg)))
    δ = rad2deg(asin(sind(ε_deg) * sin_λ))

    # Subsolar colatitude
    subsolar_colatitude = 90 - δ

    # Equation of time wrapped to (-180, 180]
    equation_of_time_deg = l_deg - α
    equation_of_time_deg -= 360 * round(equation_of_time_deg / 360)

    # Sub-solar longitude from the solar time
    subsolar_longitude = 180 - ((ut / 240) + equation_of_time_deg)
    subsolar_longitude -= 360 * round(subsolar_longitude / 360)

    return (colat = subsolar_colatitude, lon = subsolar_longitude)
end

function subsolar_point(t::DateTime)
    ut = hour(t) * 3600 + minute(t) * 60 + second(t)
    return subsolar_point(year(t), dayofyear(t), ut)
end

function sun_unit_vector_GEO(t::DateTime)
    p = subsolar_point(t)
    scl = sind(p.colat)
    return [
        scl * cosd(p.lon),
        scl * sind(p.lon),
        cosd(p.colat),
    ]
end

function axis_SM(t::DateTime)
    # TODO: Make the struct to calculate this accurately! Now uses 2020-coefficients for everything
    m̂ = dipole_axis_GEO(t)              # m̂, unit vector to the north geomagnetic pole
    ŝ = sun_unit_vector_GEO(t)          # ŝ, connects the sun and the Earth center

    ŷ = normalize(cross(m̂, ŝ))
    x̂ = cross(ŷ, m̂)
    return x̂, ŷ, m̂      # ẑ = m̂
end

function dipole_tilt(t::DateTime)
    _, _, ẑ = axis_SM(t)
    ŝ = sun_unit_vector_GEO(t)
    ps = asin(dot(ẑ, ŝ))
    return ps
end

const IGRF_DIPOLE_COEFFICIENTS = [
    #(yyyy,  g10     ,  g11    , h11    )
     (2005, -29554.63, -1669.05, 5077.99),
     (2010, -29496.57, -1586.42, 4944.26),
     (2015, -29441.46, -1501.77, 4795.99),
     (2020, -29403.41, -1451.37, 4653.35),
     (2025, -29350.00, -1410.30, 4545.50),
]

const IGRF_DIPOLE_SECULAR_VARIATION = (g10=12.6, g11=10.0, h11=-21.5)

function dipole_axis_GEO(t::DateTime)
    # Time as a decimal year
    t_year = year(t) + (dayofyear(t) - 1) / daysinyear(t)

    first_epoch = IGRF_DIPOLE_COEFFICIENTS[1][1]
    last_epoch = IGRF_DIPOLE_COEFFICIENTS[end][1]

    # Throw an error outside the range the coefficients are valid for
    first_epoch ≤ t_year ≤ last_epoch + 5 || throw(ArgumentError(
        "Year $(round(t_year, digits=2)) is outside the IGRF table " *
        "($first_epoch – $(last_epoch + 5))."
    ))

    if t_year ≥ last_epoch
        # After the last epoch: extrapolate with the secular variation
        _, g10_last, g11_last, h11_last = IGRF_DIPOLE_COEFFICIENTS[end]
        years_after = t_year - last_epoch

        g10 = g10_last + IGRF_DIPOLE_SECULAR_VARIATION.g10 * years_after
        g11 = g11_last + IGRF_DIPOLE_SECULAR_VARIATION.g11 * years_after
        h11 = h11_last + IGRF_DIPOLE_SECULAR_VARIATION.h11 * years_after
    else
        # Find the two epochs around the event time
        i = 1
        while IGRF_DIPOLE_COEFFICIENTS[i + 1][1] ≤ t_year
            i += 1
        end
        epoch_a, g10_a, g11_a, h11_a = IGRF_DIPOLE_COEFFICIENTS[i]
        epoch_b, g10_b, g11_b, h11_b = IGRF_DIPOLE_COEFFICIENTS[i + 1]

        # Linear interpolation: weight 0 at epoch_a, 1 at epoch_b
        w = (t_year - epoch_a) / (epoch_b - epoch_a)
        g10 = (1 - w) * g10_a + w * g10_b
        g11 = (1 - w) * g11_a + w * g11_b
        h11 = (1 - w) * h11_a + w * h11_b
    end

    # Unit vector towards the northern geomagnetic pole
    m = [g11, h11, g10]
    return -m / norm(m)
end

function LLA_to_SM(lat_deg, lon_deg, alt_m, t::DateTime)

    # Take LLA to ECEF using Geodesy
    ref_lla = LLA(lat=lat_deg, lon=lon_deg, alt=alt_m)
    ecef = ECEF(ref_lla, wgs84)

    # Make into Cartesian coordinates
    ref_geo = [ecef.x, ecef.y, ecef.z]

    # Rescale to simulation sphere
    ref_geo_scaled = (RE + z_ionosphere) .* ref_geo ./ norm(ref_geo)
    #ref_geo_scaled = RE .* ref_geo ./ norm(ref_geo)

    # Project onto the SM axes at the correct time
    x̂, ŷ, ẑ = axis_SM(t)
    ref_sm = [dot(ref_geo_scaled, x̂), dot(ref_geo_scaled, ŷ), dot(ref_geo_scaled, ẑ)]

    return ref_sm
end

function LLA_to_SM(lat_deg, lon_deg, alt_m, t::String)
    return LLA_to_SM(lat_deg, lon_deg, alt_m, DateTime(t))
end

function SM_to_GEO(r::Cartesian, t::DateTime)
    x̂, ŷ, ẑ = axis_SM(t)
    geo = r.x .* x̂ .+ r.y .* ŷ .+ r.z .* ẑ
    return Cartesian(geo...)
end

function SM_to_ENU(r_sm::Cartesian, ref::LTPReference, t::DateTime)
    # SM → GEO
    r_geo = SM_to_GEO(r_sm, t)

    # Make ECEF Geodesy-element of position
    ecef = ECEF(r_geo.x, r_geo.y, r_geo.z)

    # Make ECEF Geodesy-element of reference
    ref_lla = LLA(ref.lat_deg, ref.lon_deg, ref.alt_m)
    ref_ecef = ECEF(ref_lla, wgs84)

    # Convert position to ENU with reference
    enu = ENU(ecef, ref_ecef, wgs84)

    return EastNorthUp(enu.e, enu.n, enu.u)
end

function SM_to_ENU(r_sm::Cartesian, ref::Symbol, t::DateTime)
    return SM_to_ENU(r_sm, LTPReference(ref), t)
end


function FP_to_ENU(fp, ref::LTPReference, t::DateTime)
    any(isnan, fp) && return [NaN, NaN, NaN]
    enu = SM_to_ENU(Cartesian(fp...), ref, t)
    return [enu.e, enu.n, enu.u]
end

function FP_to_ENU(fp, ref::LTPReference, t::String)
    return FP_to_ENU(fp, ref, DateTime(t))
end

"""
    longitude_to_MLT(ϕ; degrees::Bool=true)

Convert from longitude to Magnetic Local Time (MLT).

Takes the longitude in either degrees (default) or radians, and converts the position to
magnetic local time.

# Arguments

- `ϕ`: Longitude [° or rad].

# Keyword Arguments

- `degrees`: Indicates the units of the input longitude, default is degrees.
"""
function longitude_to_MLT(ϕ; degrees::Bool=false)
    ϕ_deg = degrees ? ϕ : rad2deg(ϕ)      # degrees=true: input is in degrees
    return mod(12.0 + ϕ_deg / 15.0, 24.0)
end
