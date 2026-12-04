struct StormConditions
    t::DateTime
    pdyn::Float64
    dst::Float64
    byimf::Float64
    bzimf::Float64
end

function StormConditions(; t, pdyn, dst, byimf, bzimf)
    return StormConditions(t, pdyn, dst, byimf, bzimf)
end

function Base.show(io::IO, s::StormConditions)
    println(io, "Conditions at $(s.t)\n" *
           "  dst   = $(s.dst) \n" *
           "  pdyn  = $(s.pdyn) \n" *
           "  byimf = $(s.byimf) \n" *
           "  bzimf = $(s.bzimf) \n"
           )
end
