using LinearAlgebra
using Dates

abstract type AbstractFieldLine end

"""
    StationFieldLine

Holding all information about the current stations field line, based of the defined by the
storm conditions stored in `StormCondition`, which again controls what `magnetic_field`
looks like. This is further used both to define the `PlasmaState` and `ParticleState`. All
positions are in SM coordinates and [m] or [rad], from the southern footpoint to the
northern footpoint, and `equator` is defined as the point of lowest magnetic field strength.

# Fields

- `magnetic_field`: Magnetic field model used.
- `ref`: Position on Earth used as reference to construct the field line.
- `xs`: The x-positions along the line.
- `ys`: The y-positions along the line.
- `zs`: The z-positions along the line.
- `rs`: Radius at every point.
- `λs`: Latitude at every point.
- `ϕs`: Longitude at every point.
- `s`: Arc length from equator, negative is southern hemisphere.
- `Bs`: Fieldstrength |B| at each point along the line [T].
- `i_eq`: Grid index of equator.
- `position_eq`: Cartesian position at equator [m].
- `r_eq`: Radius at equator [m]
- `λ_eq`: Latitude at equator [rad]
- `ϕ_eq`: Longitude at equator [rad]
- `B_eq`: Fieldstrength at equator [T]
- `r_max`: Maximal radius, which is not necessary the same as equator [m].
- `position_fp_south`: Cartesian southern footpoint [m].
- `position_fp_north`: Cartesian northern footpoint [m].
- `B_along_index`: Motion of particle relative to indexation.

# Constructor

    StationFieldLine(
    magnetic_field,
    ref::LTPReference,
    t::DateTime;
    ds=RE*0.005,
    n_steps=100_000
    )
    StationFieldLine(magnetic_field, station::Symbol, t::DateTime; kwargs...)
    StationFieldLine(magnetic_field, station::Symbol; kwargs...)


The constructor uses `trace_fieldline` to numerically find the values for the field line,
using the `magnetic_field` given, the point-of-reference `ref`, which can either be a
`Symbol` or `LTPReference`. The numerical tracing is done using RK4, with step-size `ds`
(default is 0.005RE) and `n_steps` number of steps (default is 100_000).

Returns the struct containing all information about the stations field line.
"""
struct StationFieldLine{F<:AbstractMagneticField} <: AbstractFieldLine
    magnetic_field::F
    ref::LTPReference

    xs::Vector{Float64}
    ys::Vector{Float64}
    zs::Vector{Float64}
    rs::Vector{Float64}
    λs::Vector{Float64}
    ϕs::Vector{Float64}
    s::Vector{Float64}
    Bs::Vector{Float64}

    i_eq::Int
    position_eq::Cartesian
    r_eq::Float64
    λ_eq::Float64
    ϕ_eq::Float64
    B_eq::Float64

    r_max::Float64

    position_fp_south::Cartesian
    position_fp_north::Cartesian
    B_along_index::Bool
end

function StationFieldLine(
    magnetic_field,
    ref::LTPReference,
    t::DateTime;
    ds=RE*0.005,
    n_steps=100_000
)
    # Get the initial condition based on reference position and time
    position_sm = LLA_to_SM(ref.lat_deg, ref.lon_deg, 0.0, t)
    position = Cartesian(position_sm...)

    # Trace the fieldline
    xs, ys, zs, Bs = trace_fieldline(magnetic_field, position; ds=ds, n_steps=n_steps)
    rs = @. sqrt(xs^2 + ys^2 + zs^2)
    λs = @. asin(zs ./ rs)
    ϕs = @. mod2pi.(atan.(ys, xs))

    # Get index of equator
    i_eq = argmin(Bs)

    # Direction of particles movement compared to the indexation of the fieldline
    j = clamp(i_eq, 2, length(xs) - 1)
    tangent = SVector(xs[j+1] - xs[j-1], ys[j+1] - ys[j-1], zs[j+1] - zs[j-1])
    B_along_index = dot(magnetic_field(Cartesian(xs[j], ys[j], zs[j])), tangent) > 0

    # Get arc-length from magnetic equator, negative is towards the south
    total_s = [0.0; cumsum(sqrt.(diff(xs).^2 .+ diff(ys).^2 .+ diff(zs).^2))]
    s = total_s .- total_s[i_eq]

    # Get equatorial values also, using i_eq
    position_eq = Cartesian(xs[i_eq], ys[i_eq], zs[i_eq])
    r_eq = rs[i_eq]
    λ_eq = λs[i_eq]
    ϕ_eq = ϕs[i_eq]
    B_eq = Bs[i_eq]

    # Get r_max
    i_r_max = argmax(rs)
    r_max = rs[i_r_max]

    # Get footpoint positions
    position_fp_south = Cartesian(xs[1], ys[1], zs[1])
    position_fp_north = Cartesian(xs[end], ys[end], zs[end])

    return StationFieldLine(
        magnetic_field,
        ref,

        xs,
        ys,
        zs,
        rs,
        λs,
        ϕs,
        s,
        Bs,

        i_eq,
        position_eq,
        r_eq,
        λ_eq,
        ϕ_eq,
        B_eq,

        r_max,

        position_fp_south,
        position_fp_north,
        B_along_index
    )
end

function StationFieldLine(magnetic_field, station::Symbol, t::DateTime; kwargs...)
    return StationFieldLine(magnetic_field, LTPReference(station), t; kwargs...)
end

function StationFieldLine(magnetic_field, station::Symbol; kwargs...)
    return StationFieldLine(
        magnetic_field,
        LTPReference(station),
        magnetic_field.t;
        kwargs...
    )
end

function StationFieldLine(magnetic_field::DipoleMagneticField, station::Symbol; kwargs...)
    throw(ArgumentError(
        "A DipoleMagneticField has no time, but the station's position in SM depends on " *
        "it. Use StationFieldLine(magnetic_field, station, t) instead."
    ))
end


"""
    trace_fieldline(
    magnetic_field::AbstractMagneticField,
    position::Cartesian;
    ds::Float64=0.005RE,
    n_steps::Int=100_000,
    r_limit::Float64=15RE
)

Traces the field line in `magnetic_field` from some position `position` in both directions
until reaching `z_ionosphere` (refering to the height of the ionosphere as defined with the
constants for this module).

# Arguments

- `magnetic_field`: Struct describing the magnetic field model used.
- `position`: Some initial position to start from in the field.
- `ds`: Step-size used when tracing the field line, default is `0.005RE`.
- `n_steps`: Maximum number of steps to use in the tracing before giving up, default is
  `100_000`.
- `r_limit`: Maximum radius to use before concluding that the field line is open, default is
  `15RE`.

# Returns

- `xs`: The x-positions along the line.
- `ys`: The y-positions along the line.
- `zs`: The z-positions along the line.
- `Bs`: Fieldstrength |B| at each point along the line [T].

# Throws

- `ArgumentError`: If the magnetic field is evaluated as zero somewhere.
- `error`: If the field line does not close or doesn't reach the ionosphere in `n_steps`
  steps.
"""
function trace_fieldline(
    magnetic_field::AbstractMagneticField,
    position::Cartesian;
    ds::Float64=0.005RE,
    n_steps::Int=100_000,
    r_limit::Float64=15RE
)
    # Radius of the ionosphere and initial position
    r_iono = RE + z_ionosphere
    x, y, z = position.x, position.y, position.z

    # Determine outward direction
    B0  = magnetic_field(position)
    dir = (B0[1]*x + B0[2]*y + B0[3]*z) < 0 ? -1 : 1

    # Store values to return
    xs, ys, zs, Bs = [x], [y], [z], Float64[]

    # Flips to `true` when reaching the ionosphere
    closed_fieldline = false

    # Find the unit vector along the tracing direction at a point
    function step_direction(xp, yp, zp)
        Bp = magnetic_field(Cartesian(xp, yp, zp))
        Bp_mag = norm(Bp)
        (iszero(Bp_mag) || isnan(Bp_mag)) && throw(
            ArgumentError("Field is zero or NaN at ($xp, $yp, $zp)")
        )
        return dir .* (Bp[1], Bp[2], Bp[3]) ./ Bp_mag
    end

    # Trace the fieldline
    for _ in 1:n_steps

        # Check the magnetic field
        B = magnetic_field(Cartesian(x, y, z))
        Bm = norm(B)
        (iszero(Bm) || isnan(Bm)) && throw(
            ArgumentError("Field is zero or NaN at ($x, $y, $z)")
        )

        # Store the current |B| before leaving it
        push!(Bs, Bm)

        # Update position with a fourth-order Runge–Kutta step
        k1 = dir .* (B[1], B[2], B[3]) ./ Bm
        k2 = step_direction(x + 0.5ds * k1[1], y + 0.5ds * k1[2], z + 0.5ds * k1[3])
        k3 = step_direction(x + 0.5ds * k2[1], y + 0.5ds * k2[2], z + 0.5ds * k2[3])
        k4 = step_direction(x + ds * k3[1], y + ds * k3[2], z + ds * k3[3])

        x += ds / 6 * (k1[1] + 2k2[1] + 2k3[1] + k4[1])
        y += ds / 6 * (k1[2] + 2k2[2] + 2k3[2] + k4[2])
        z += ds / 6 * (k1[3] + 2k2[3] + 2k3[3] + k4[3])

        push!(xs, x); push!(ys, y); push!(zs, z)

        # Check if the current position is past the limit
        r = sqrt(x^2 + y^2 + z^2)
        r > r_limit && error("Field line did not close within $(r_limit / RE) RE")

        # Make a note if the fieldline is closed and end the trace
        if r ≤ r_iono
            closed_fieldline = true
            break
        end
    end

    # Error if there was too few steps to either reach the ionosphere or classify as open
    closed_fieldline || error(
        "Field line did not return to the ionosphere in $n_steps steps"
    )

    # The last point is just below r_iono, move it onto the sphere and get its |B|
    r_in, r_out = sqrt(xs[end-1]^2 + ys[end-1]^2 + zs[end-1]^2), sqrt(x^2 + y^2 + z^2)
    f = (r_in - r_iono) / (r_in - r_out)

    xs[end] = xs[end-1] + f * (xs[end] - xs[end-1])
    ys[end] = ys[end-1] + f * (ys[end] - ys[end-1])
    zs[end] = zs[end-1] + f * (zs[end] - zs[end-1])

    push!(Bs, norm(magnetic_field(Cartesian(xs[end], ys[end], zs[end]))))

    # Change order such that it spans from south to north
    if zs[end] < zs[1]
        reverse!(xs); reverse!(ys); reverse!(zs); reverse!(Bs)
    end

    return xs, ys, zs, Bs
end

function Base.show(io::IO, line::StationFieldLine)
    # Helpers that work on the Cartesian footpoints
    radius(p) = sqrt(p.x^2 + p.y^2 + p.z^2) / RE
    latitude(p) = rad2deg(asin(p.z / sqrt(p.x^2 + p.y^2 + p.z^2)))
    mlt(p) = longitude_to_MLT(atan(p.y, p.x); degrees=false)

    # Values to print
    length_RE = (line.s[end] - line.s[1]) / RE
    mlt_eq = longitude_to_MLT(line.ϕ_eq; degrees=false)
    fp_s = line.position_fp_south
    fp_n = line.position_fp_north

    println(io, "StationFieldLine:")
    println(io, "  Trace length      = $(round(length_RE, digits=2)) RE")
    println(io, "  Equator radius    = $(round(line.r_eq / RE, digits=2)) RE")
    println(io, "  Equator latitude  = $(round(rad2deg(line.λ_eq), digits=2))°")
    println(io, "  Equator longitude = $(round(rad2deg(line.ϕ_eq), digits=2))° " *
                "($(round(mlt_eq, digits=2)) MLT)")
    println(io, "  Equator B         = $(round(line.B_eq * 1e9, digits=2)) nT")
    println(io, "  Maximum radius    = $(round(line.r_max / RE, digits=2)) RE")
    println(io, "  Footpoint south   = $(round(latitude(fp_s), digits=2))°, " *
                "$(round(mlt(fp_s), digits=2)) MLT")
    print(io,   "  Footpoint north   = $(round(latitude(fp_n), digits=2))°, " *
                "$(round(mlt(fp_n), digits=2)) MLT")
    return nothing
end
