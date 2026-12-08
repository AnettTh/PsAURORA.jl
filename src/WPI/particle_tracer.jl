"""
    boris_mover(
    particle::ParticleState;
    wave::Union{WaveState, Nothing}=nothing,
    r_resonance::Union{Cartesian, Nothing}=nothing,
    φ0::Float64=particle.φ0,
    n_T::Int=100_000,
    resolution::Int=10,
    store_trajectory::Bool=false,
    count_bounces::Bool=false,
    stop_when_bouncing::Bool=true,
    t_start::Real=0.0,
)
    boris_mover(
    particle::ParticleState,
    fieldline::AbstractFieldLine,
    wave::WaveState;
    ω::Real=wave_frequency(wave, 0.0),
    kwargs...
)

Simulate the trajectory of a charged particle using the Boris mover.

Uses the information about the particle given by `ParticleState` to numerically trace its
gyromotion in a magnetic field. The function also allows for wave-particle interaction
(WPI) with `WaveState`, where the trajectory starts at the point of resonance for the
particle by applying perturbations to the magnetic- and electric fields. The resonance
position can either be given as `r_resonance` or calculated internally from the
`StationFieldLine` and the current frequency sampled for, `ω`. If no position of resonance
is given (`nothing`), it uses the initial position as start of the trajectory. The
resolution of the tracing (`resolution`, being how often during one gyration the position is
sampled), the number of gyrations before timing out (`n_T`), and the initial gyrophase of
the particle (`φ0`) can also be specified. Depending on the purpose of the simulation, it
can be run while storing trajectory, counting bounces or stopping when a bounce is detected.
The time at which the mover starts may also be specified, the default being `0.0`.

# Arguments

- `particle`: Struct holding the state of the particle.

# Keyword Arguments

- `wave`: Struct holding information about the wave, default is `nothing`, which does not
  consider WPI.
- `r_resonance`: Position of the resonance, either `nothing` (calculates it internally) or
  predefined (`Cartesian`). Defualt is `nothing`.
- `φ0`: Initial phase of the velocity vector for the particle [rad], taken from the
  ParticleState.
- `n_T`: Number of (initial) gyroperiods to simulate for, default is `100_000`.
- `resolution`: Steps per gyroperiod, default is `10`.
- `store_trajectory`: Option to store the trajectory, default is `false`.
- `count_bounces`: Option to track how many bounces are done before timing out (or
  precipitating), default is `false`.
- `stop_when_bouncing`: Option to stop the simulation if the particle bounces, default is
  `true`.
- `t_start`: Start of simulation [s], default is `0.0`.

# Returns

- If `store_trajectory`: A named tuple containing the full arrays of `position` [m],
  `velocity` [m/s], `t` [s], the pitch angle- and energy evolution `α` [rad] and `E` [eV],
  the position, pitch-angle and energy at the footpoint, `FP`, `α_FP` and `E_FP`.
- If not `store_trajectory`: A named tuple containing the time-of-flight `t` [s] and the
  position [m], pitch-angle [rad] and energy [eV] at the footpoint, `FP`, `α_FP` and `E_FP`.
- If `count_bounces`: Number of bounces conducted, else this is just an empty variable.

# Throws

- `ArgumentError`: If the maximum number of gyrophases or the number of samples per period
  is set to be a negative integer.
- `ArgumentError`: If the particle mirrors before reaching the starting position in the
  branch that calculates the resonance latitude.
"""
function boris_mover(
    particle::ParticleState;
    wave::Union{WaveState, Nothing}=nothing,
    r_resonance::Union{Cartesian, Nothing}=nothing,
    φ0::Float64=particle.φ0,
    n_T::Int=100_000,
    resolution::Int=10,
    store_trajectory::Bool=false,
    count_bounces::Bool=false,
    stop_when_bouncing::Bool=true,
    t_start::Real=0.0,
)

    #===

    Check that the input is valid before starting the simulation.

    ===#
    n_T > 0 || throw(ArgumentError("n_T must be positive"))
    resolution > 0 || throw(ArgumentError("resolution must be positive"))

    #===

    Initialize the particle.

    ===#

    # Define where the particle has hit the ionosphere
    r_ionosphere = RE + z_ionosphere

    # Find total number of steps reqired
    steps = Int(n_T * resolution)

    if store_trajectory
        r_array = zeros(steps + 1, 3)
        v_array = zeros(steps + 1, 3)
        t_array = zeros(steps + 1)
        α_array = zeros(steps + 1)
        E_array = zeros(steps + 1)
    end

    # Find position, velocity and field direction at the start-point
    if isnothing(r_resonance)
        # If defined by the particle
        x, y, z = particle.r0
        vx, vy, vz = particle.v0
        b̂ = particle.b̂
        α_start = acos(abs(particle.μ0))
    else
        # If given as a position of resonance
        x, y, z = r_resonance.x, r_resonance.y, r_resonance.z
        B_start = particle.magnetic_field(r_resonance)
        b̂, e1, e2, B_start_mag = magnetic_basis(B_start)

        # Use initial pitch angle to decompose velocity
        α = pitch_angle(particle.α_eq, particle.B_eq, B_start_mag)
        isnothing(α) && throw(ArgumentError("The particle mirrors before reaching r_start"))
        α_start = α
        v_par = -particle.v0_mag * cos(α_start) * sign(particle.μ0)
        v_perp = particle.v0_mag * sin(α_start)

        vx, vy, vz = v_par .* b̂ .+ v_perp * cos(φ0) .* e1 .+ v_perp * sin(φ0) .* e2
    end

    # Variable for tracking the time
    #t_current = 0.0
    t_current = Float64(t_start)

    # Variable to detect and count bounces
    if count_bounces || stop_when_bouncing
        n_bounces = 0
        v_par_previous = vx*b̂[1] + vy*b̂[2] + vz*b̂[3]
    end

    # Store initial values
    if store_trajectory
        r_array[1, :] .= (x, y, z)
        v_array[1, :] .= (vx, vy, vz)
        t_array[1] = t_current
        α_array[1] = α_start
        E_array[1] = kinetic_energy_from_velocity(sqrt(vx^2 + vy^2 + vz^2), particle.γ)
    end

    # Keep track of phase if wave is to be considered
    Ψ_current = isnothing(wave) ? 0.0 : wave.Ψ0

    # Get the magnetic fieldstrength at the start of the run, for addaptive resolution
    B_ref = norm(particle.magnetic_field(Cartesian(x, y, z)))

    #===

    Update the particle and fill the arrays containing the trajectory

    ===#
    for i in 2:(steps + 1)

        # Background fields
        B = particle.magnetic_field(Cartesian(x, y, z))
        Bx, By, Bz = B[1], B[2], B[3]
        Ex, Ey, Ez = particle.E0

        # Add wave perturbation at current time-step, if a wave exists
        if !isnothing(wave)
            r_mag = sqrt(x^2 + y^2 + z^2)
            λ_current = asin(z / r_mag)

            # NOTE: Placeholder, this only matters if the amplitude of the wave depends on the position
            s_current = 0.0

            # Find perturbation and update the current field
            w = wave_fields(
                wave,
                t_current,
                s_current,
                Ψ_current,
                SVector(Bx, By, Bz),
                λ_current
            )

            Bx += w.δB[1]
            By += w.δB[2]
            Bz += w.δB[3]

            Ex += w.δE[1]
            Ey += w.δE[2]
            Ez += w.δE[3]
        end

        # Find current magnitude and direction of the magnetic field
        B_mag = sqrt(Bx^2 + By^2 + Bz^2)
        b̂x, b̂y, b̂z = Bx/B_mag, By/B_mag, Bz/B_mag

        # Find current Lorentz factor
        # NOTE: Added, verify!
        v_mag_now = sqrt(vx^2 + vy^2 + vz^2)
        γ_now = particle.γ == 1.0 ? 1.0 : 1 / sqrt(1 - (v_mag_now / c₀)^2)

        # Define cyclotron frequency and period for current timestep
        Ω_e = (B_mag * abs(qₑ)) / (γ_now * mₑ)
        T = 2π / Ω_e

        # Define adaptive timestep, halving the resolution when the field strength has decreased by more than 30%
        # TODO: Add logic to also increase resolution when approaching the ionosphere
        # TODO: Figure out if the logic here must be reversed
        steps_per_gyro = B_mag > 3.0 * B_ref ? (resolution / 2) : resolution
        dt = T / steps_per_gyro #resolution

        # Half electric acceleration
        # NOTE: Added γ, verify!
        q_prime = dt * (-qₑ) / (2 * mₑ * γ_now)

        #===

        This is the core Boris-scheme!

        ===#

        # Half electric acceleration
        vx_minus = vx + q_prime * Ex
        vy_minus = vy + q_prime * Ey
        vz_minus = vz + q_prime * Ez

        # Magnetic rotation vector
        # NOTE: Added, verify!
        θ_half = 0.5 * Ω_e * dt
        h_scale = tan(θ_half) / θ_half
        hx = h_scale * q_prime * Bx
        hy = h_scale * q_prime * By
        hz = h_scale * q_prime * Bz
        h_mag2 = hx^2 + hy^2 + hz^2

        # Some intermediate calculations...
        sx = 2hx / (1 + h_mag2)
        sy = 2hy / (1 + h_mag2)
        sz = 2hz / (1 + h_mag2)

        ux_prime = vx_minus + (vy_minus * hz - vz_minus * hy)
        uy_prime = vy_minus + (vz_minus * hx - vx_minus * hz)
        uz_prime = vz_minus + (vx_minus * hy - vy_minus * hx)

        vx_plus = vx_minus + (uy_prime * sz - uz_prime * sy)
        vy_plus = vy_minus + (uz_prime * sx - ux_prime * sz)
        vz_plus = vz_minus + (ux_prime * sy - uy_prime * sx)

        # Update the velocity
        vx = vx_plus + q_prime * Ex
        vy = vy_plus + q_prime * Ey
        vz = vz_plus + q_prime * Ez

        # Check if the particle has bounced in this time-step
        if stop_when_bouncing || count_bounces
            v_par_current = vx*b̂x + vy*b̂y + vz*b̂z

            # If it bounces, either count it or return it, depending on the config
            if sign(v_par_previous) != sign(v_par_current)

                if count_bounces
                    n_bounces += 1
                end

                if stop_when_bouncing
                    #@info "\nBounced (and told to stop at that), no footpoint detected"
                    if store_trajectory
                        return (
                            position=r_array[1:i-1, :],
                            velocity=v_array[1:i-1, :],
                            t=t_array[1:i-1] .- t_start,
                            α=α_array[1:i-1],
                            E=E_array[1:i-1],
                            FP=nothing,
                            α_FP=nothing,
                            E_FP=nothing,
                            n_bounces=count_bounces ? n_bounces : nothing,
                        )
                    else
                        return (
                            t=t_current - t_start,
                            FP=nothing,
                            α_FP=nothing,
                            E_FP=nothing,
                            n_bounces=count_bounces ? n_bounces : nothing,
                        )
                    end
                end
            end
            # If not, update current parallel velocity to previous parallel velocity
            v_par_previous = v_par_current
        end

        # Update the position
        x += vx * dt
        y += vy * dt
        z += vz * dt

        # Update the phase, if wave is to be considered
        # TODO: Check that this works for waves propagating in any direction, still being righthanded
        if !isnothing(wave)
            # The current velocity parallel to the magnetic field b̂
            v_parallel = vx*b̂x + vy*b̂y + vz*b̂z

            # Update the wave-phase (based on Saito et al. 2012)
            Ψ_current += w.k_parallel * v_parallel * dt - w.ω * dt
        end

        # Update stored values with current values
        t_current += dt

        if store_trajectory
            r_array[i, :] .= (x, y, z)
            v_array[i, :] .= (vx, vy, vz)
            t_array[i] = t_current

            v_mag = sqrt(vx^2 + vy^2 + vz^2)
            v_par = vx*b̂x + vy*b̂y + vz*b̂z
            α_array[i] = acos(clamp(abs(v_par) / v_mag, 0.0, 1.0))
            E_array[i] = kinetic_energy_from_velocity(v_mag, particle.γ)
        end


        #===

        Return if the particle precipitates

        ===#
        # TODO: Change variable names in the named tuples?
        if x^2 + y^2 + z^2 ≤ r_ionosphere^2

            # Find the current pitch angle
            b̂_fp, _, _, _ = magnetic_basis(particle.magnetic_field(Cartesian(x, y, z)))
            v_mag_fp = sqrt(vx^2 + vy^2 + vz^2)
            v_par_fp = vx*b̂_fp[1] + vy*b̂_fp[2] + vz*b̂_fp[3]
            α_FP = acos(clamp(abs(v_par_fp) / v_mag_fp, 0, 1.0))

            # Find the current energy
            if particle.γ == 1.0
                E_FP = (0.5 * mₑ * v_mag_fp^2) / abs(qₑ)
            else
                γ_FP = 1 / sqrt(1 - (v_mag_fp / c₀)^2)
                E_FP = ((γ_FP - 1) * mₑ * c₀^2) / abs(qₑ)
            end

            if store_trajectory
                return (
                    position=r_array[1:i, :],
                    velocity=v_array[1:i, :],
                    t=t_array[1:i] .- t_start,
                    α=α_array[1:i],
                    E=E_array[1:i],
                    FP=(x, y, z),
                    α_FP=α_FP,
                    E_FP=E_FP,
                    n_bounces=count_bounces ? n_bounces : nothing,
                )
            else
                return (
                    t=t_current - t_start,
                    FP=(x, y, z),
                    α_FP=α_FP,
                    E_FP=E_FP,
                    n_bounces=count_bounces ? n_bounces : nothing,
                )
            end
        end
    end

    #===

    Return result if the simulation times out (n_T is exceeded).

    ===#
    if store_trajectory
        return (
            position=r_array,
            velocity=v_array,
            t=t_array .- t_start,
            α=α_array,
            E=E_array,
            FP=nothing,
            α_FP=nothing,
            E_FP=nothing,
            n_bounces=count_bounces ? n_bounces : nothing,
        )
    else
        return (
            t=t_current - t_start,
            FP=nothing,
            α_FP=nothing,
            E_FP=nothing,
            n_bounces=count_bounces ? n_bounces : nothing,
        )
    end
end


function boris_mover(
    particle::ParticleState,
    fieldline::AbstractFieldLine,
    wave::WaveState;
    ω::Real=wave_frequency(wave, 0.0),        # default: the frequency the wave has at t = 0
    kwargs...,
)
    res = point_of_resonance(ω, particle, fieldline, wave.plasma, wave)
    isnothing(res) && return nothing           # no resonance, nothing to simulate
    t_start = wave_launch_time(wave, [ω])[1]
    return boris_mover(particle; wave=wave, r_resonance=res.r, t_start=t_start, kwargs...)
end
