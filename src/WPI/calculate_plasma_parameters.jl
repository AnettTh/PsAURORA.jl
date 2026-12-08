using LinearAlgebra
using StaticArrays


"""
    losscone_angle(
    fieldline::AbstractFieldLine;
    degrees::Bool=false,
    hemisphere::Symbol=:north
)
Calculate the equatorial pitch angle for the loss cone.

Using either the dipole approximation, or an arbitrary magnetic field funciton, as well as
the equatorial position, the function calculates the angle of the loss cone, i.e. the pitch
angle a particle in this position will need to have for it to precipitate into the
ionosphere.

# Arguments

- `fieldline`: Struct holding information about the fieldline evaluated, in particular used
  to get the point of least fieldstrength, `B_eq` and the top of the ionosphere, i.e. the
  end of the current fieldline, which holds the fieldstrength at which we want to use as the
  boundary.

# Keyword Arguments

- `degrees`: Choose units for the losscone angle, default is `false` (i.e. radians)
  and passing `true` will return output in degrees.
- `hemisphere` : Symbol to choose which hemisphere to use as the mirrorpoint. Default is
  `:north`, can also be `:south` or `:both`, where the latter picks the one with the highest
  fieldstrength.

# Returns

- Loss cone angle for the given magnetic field and equatorial distance, either in radians
  (default) or degrees.

# Throws

- `ArgumentError`: If the hemisphere-kwarg has an invalid symbol.
- `ArgumentError`: If `B_ratio` is non-physical.
"""
function losscone_angle(
    fieldline::AbstractFieldLine;
    degrees::Bool=false,
    hemisphere::Symbol=:north
)
    # Find the fieldstrength at the mirrorpoint of the correct hemisphere
    # TODO: Check if :both here might be misleading
    B_mirror = hemisphere == :north ? fieldline.Bs[end] :
               hemisphere == :south ? fieldline.Bs[1] :
               hemisphere == :both  ? maximum(fieldline.Bs) :
               throw(ArgumentError("hemisphere must be :north, :south or :both"))

    # Calculate the ratio of the magnetic field at the lowest- (equator) and the mirrorpoint
    B_ratio = fieldline.B_eq / B_mirror

    # Checks if the mirrorpoint has higher fieldstrength, if not, something is off
    if !(0.0 < B_ratio ≤ 1.0)
        throw(ArgumentError("Non-valid B_eq/B_mirror ratio: $B_ratio"))
    end

    # Calculate the losscone angle using conservation of magnetic moment (??)
    # TODO: Add reference for formula, check reasoning and add assumptions
    α_rad = asin(sqrt(B_ratio))
    return degrees ? rad2deg(α_rad) : α_rad
end


"""
    pitch_angle(α_known, B_known, B)

Calculate pitch angle for some magnetic field strength.

Given known pitch angle and magnetic field at some common location, the function calculates
the pitch angle corresponding to some magnetic field strength assuming the second adiabatic
invariant is conserved. If the particle mirrors, i.e. `sin²(α)` becomes larger than one,
`nothing` is returned.

# Arguments

- `α_known`: Known pitch angle at some location [rad].
- `B_known`: Known magnetic field strength at the same location as the pitch angle [T].
- `B`: Magnetic field strength at some position [T].

# Returns

- Pitch angle at the same position as the arbitrary magnetic field strength [rad], `nothing`
  if the particle mirrors.

# Throws

- `ArgumentError`: If `B_known` is zero, which is invalid.
"""
function pitch_angle(α_rad_known, B_known, B)

    iszero(B_known) && throw(ArgumentError("B_known must be nonzero"))

    sin2_α = sin(α_rad_known)^2 * B / B_known

    # Check for mirroring
    sin2_α > 1 && return nothing

    α_rad = asin(sqrt(sin2_α))

    return α_rad
end


"""
    velocity_from_kinetic_energy(
    E_eV;
    m::Float64=mₑ,
    relativistic::Bool=true,
    return_gamma::Bool=false
    )

Calculate magnitude of velocity vector from kinetic energy.

Takes in kinetic energy given as electron volts and mass of some particle, converts the
energy to Joules and then finds the magnitude of the velocity of the given particle, either
with or without relativistic corrections.

# Arguments

- `E_eV`: Kinetic energy of the particle [eV].

# Keyword Arguments

- `m`: Mass of the particle [kg], default is the electron mass `mₑ`.
- `relativistic`: Option to correct for relativistic effects, default is `true`.
- `return_gamma`: Option to also return the relativistic factor `γ`, default is `false`.

# Returns

- Magnitude of the velocity of the particle with the given energy and mass [m/s].

# Throws

- `ArgumentError`: If the given mass is zero or if the particles energy is negative.
"""
function velocity_from_kinetic_energy(
    E_eV;
    m::Float64=mₑ,
    relativistic::Bool=true,
    return_gamma::Bool=false,
    )
    # Guard against stupid errors
    m > 0 || throw(ArgumentError("Mass must be positive"))
    E_eV ≥ 0 || throw(ArgumentError("Kinetic energy must be positive"))

    # Convert to SI-units
    E_J = E_eV * eV_in_J

    # Calculate with or without relativistic corrections
    if relativistic
        γ = E_J / (m * c₀^2) + 1
        v = c₀ * sqrt(1 - 1/γ^2)
    else
        v = sqrt(2E_J / m)
        γ = 1.0
    end

    # Return either just the velocity or both velocity and γ
    if return_gamma
        return v, γ
    else
        return v
    end
end


"""
    kinetic_energy_from_velocity(v, γ0)

Calculate the kinetic energy given some magnitude of velocity, accounting for relativistic
effects.

# Arguments

- `v`: Magnitude of the velocity [m/s].
- `γ0`: The Lorentz factor used for the calculation, if the relativistic effects should not
  be accounted for, `γ0 = 1.0`.

# Returns

- The kinetic energy in electron volts [eV].
"""
function kinetic_energy_from_velocity(v, γ0::Float64)
    if γ0 == 1.0
        return 0.5 * mₑ * v^2 / abs(qₑ)
    else
        γ = 1 / sqrt(1 - (v / c₀)^2)
        return (γ - 1) * mₑ * c₀^2 / abs(qₑ)
    end
end

function kinetic_energy_from_velocity(v, γ0::Int)
    kinetic_energy_from_velocity(v, Float64(γ0))
end
