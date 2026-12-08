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
