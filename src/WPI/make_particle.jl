using LinearAlgebra

"""
    ParticleState{F<:Function}

Initial state of an electron for wave-particle interaction and time-of-flight calculations.

All derived quantities (speed, pitch angle, L-shell, loss cone angle, ionosphere latitude)
are computed from the initial position `r0`, pitch angle cosine `μ`, energy `E_eV` and
the magnetic field model.

# Fields

- `E_eV`: Kinetic energy [eV].
- `μ0`: Pitch-angle cosine at initial position.
- `α0`: Pitch angle at initial position [rad].
- `r0`: Initial position in Cartesian coordinates [m].
- `ϕ0`: Longitude at the initial position [rad].
- `φ0`: Initial gyrophase of the particle [rad].
- `v0_mag`: Initial speed [m/s].
- `v0`: Initial velocity vector [m/s].
- `B0`: Magnetic field vector at initial position [T].
- `b̂`: Unit vector along the magnetic field at initial position.
- `E0`: Electric field vector at initial position [V/m].
- `r_eq`: Vector with position of lowest fieldstrength, i.e. the equator [m].
- `B_eq`: The lowest field strength along this fieldline, i.e. the magnetic [T].
- `α_eq`: Pitch angle mapped to the equator via the adiabatic invariant [rad].
- `α_eq_lc`: Loss cone angle at the equator [rad].
- `magnetic_field`: Magnetic field model function `f(x, y, z)`.
- `λ_ionosphere`: Magnetic latitude where the field line intersects the ionosphere [rad].
- `γ`: Lorentz factor.

# Constructor

    ParticleState(
    E_eV,
    μ0,
    fieldline::AbstractFieldLine;
    r0::Cartesian=fieldline.position_eq,
    relativistic::Bool=true,
    φ0=deg2rad(0.0),
)

Construct a `ParticleState` from initial conditions.

Computes all derived quantities from the given energy `E_eV`, pitch angle cosine `μ0` and
field line `fieldline`. Keyword arguments can also be given, `r0` to manually decide the
initial position of the particle (default is to use the field lines equatorial position),
`relativistic` as a boolean to apply relativistic corrections and `φ0` to decide the initial
gyrophase of the particle [rad] (default is 0.0)

Returns a fully initialized `ParticleState`.
"""
struct ParticleState{F<:AbstractMagneticField}
    # Initial values
    E_eV::Float64
    μ0::Float64
    α0::Float64
    r0::SVector{3, Float64}
    ϕ0::Float64
    φ0::Float64
    v0_mag::Float64
    v0::SVector{3, Float64}
    B0::SVector{3, Float64}
    b̂::SVector{3, Float64}
    E0::SVector{3, Float64}
    # Values at the equator
    r_eq::Float64
    B_eq::Float64
    α_eq::Float64
    α_eq_lc::Float64
    # Additional information
    magnetic_field::F
    λ_ionosphere::Float64
    γ::Float64
end

function ParticleState(
    E_eV,
    μ0,
    fieldline::AbstractFieldLine;
    r0::Cartesian=fieldline.position_eq,
    relativistic::Bool=true,
    φ0=deg2rad(0.0),
)
    magnetic_field = fieldline.magnetic_field

    # Check validity of initial position
    r_mag = norm((r0.x, r0.y, r0.z))
    r_mag ≤ RE && throw(ArgumentError("r0 must be outside the Earth's surface."))

    # Pitch angle and longitude at initial position
    α0 = acos(abs(μ0))
    ϕ0 = mod2pi(atan(r0.y, r0.x))

    # Get velocity and relativistic constant
    v0_mag, γ = velocity_from_kinetic_energy(
        E_eV;
        m=mₑ,
        relativistic=relativistic,
        return_gamma=true,
    )

    # Fields at initial position
    B0 = magnetic_field(r0)
    b̂, e1, e2, _ = magnetic_basis(B0)

    # Add also an electric field, for consistency
    E0 = 0.0, 0.0, 0.0

    # Find initial velocity
    v_par = -v0_mag * μ0
    v_perp = v0_mag * sqrt(1 - μ0^2)
    v0 = SVector{3}(
        v_par .* b̂ .+
        v_perp .* cos(φ0) .* e1 .+
        v_perp .* sin(φ0) .* e2
    )

    # Values at equator, minimum(|B|), needed to fill the struct
    B_eq = fieldline.B_eq
    α_eq = pitch_angle(α0, norm(B0), B_eq) # Figure out if α_eq should be equal α0 here

    # Loss cone and ionospheric latitude for correct hemisphere
    hemisphere = μ0 < 0 ? :north : :south
    α_eq_lc = losscone_angle(fieldline; hemisphere=hemisphere)
    λ_ionosphere = abs(μ0 < 0 ? fieldline.λs[end] : fieldline.λs[1])

    return ParticleState(
        E_eV,
        μ0,
        α0,
        SVector(r0.x, r0.y, r0.z),
        ϕ0,
        φ0,

        v0_mag,
        v0,
        SVector{3}(B0),
        SVector{3}(b̂),
        SVector{3}(E0),

        fieldline.r_eq,
        B_eq,
        α_eq,
        α_eq_lc,

        magnetic_field,
        λ_ionosphere,
        γ,
    )
end


function Base.show(io::IO, p::ParticleState)
    println(io, "ParticleState:")
    println(io, "  Energy given      = $(round(p.E_eV/1e3, digits=2)) keV")
    println(io, "  Pitch-angle given = $(round(rad2deg(p.α0), digits=2))°")
    println(io, "  Loss cone α_eq_lc = $(round(rad2deg(p.α_eq_lc), digits=2))°")
    println(io, "  Lorentz factor γ  = $(round(p.γ, digits=2))")
    println(io, "  Initial position  = $(round(norm(p.r0) / RE, digits=2)) RE")
end
