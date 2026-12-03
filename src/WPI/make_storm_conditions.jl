struct StormConditions
    t::DateTime
    location::LTPReference
    pdyn::Float64
    dst::Float64
    byimf::Float64
    bzimf::Float64
end

function StormConditions(
    t::DateTime,
    location::Union{Symbol, LTPReference},
    pdyn::Real,
    dst::Real,
    byimf::Real,
    bzimf::Real,
)
    loc = location isa Symbol ? LTPReference(location) : location
    return StormConditions(
        t,
        loc,
        Float64(pdyn),
        Float64(dst),
        Float64(byimf),
        Float64(bzimf)
    )
end

function Base.show(io::IO, s::StormConditions)
    println(io, "Conditions at $(s.t), $(s.location.location) \n" *
           "  dst   = $(s.dst) \n" *
           "  pdyn  = $(s.pdyn) \n" *
           "  byimf = $(s.byimf) \n" *
           "  bzimf = $(s.bzimf) \n"
           )
end
