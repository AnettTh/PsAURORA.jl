"""
    StormConditions

Parameters to define the storm conditions, used to construct the magnetic field.

# Fields

- `t`: Current time, given as a `DateTime` object.
- `pdyn`: Solar wind dynamic pressure [nPa].
- `dst`: Disturbance Storm Time index [nT].
- `byimf`: IMF By component [nT].
- `bzimf`: IMF Bz component [nT].

# Constructor

    StormConditions(t; pdyn, dst, byimf, bzimf)

Fills the struct using named kwargs.
"""
struct StormConditions
    t::DateTime
    pdyn::Float64
    dst::Float64
    byimf::Float64
    bzimf::Float64
end

function StormConditions(t; pdyn, dst, byimf, bzimf)
    return StormConditions(t, pdyn, dst, byimf, bzimf)
end

function Base.show(io::IO, s::StormConditions)
    println(io, "StormConditions at $(s.t):")
    println(io, "  dst   = $(s.dst)" )
    println(io, "  pdyn  = $(s.pdyn)")
    println(io, "  byimf = $(s.byimf)")
    println(io, "  bzimf = $(s.bzimf)")
    return nothing
end
