using Printf
using JLD2

function run_particle_tracer(
    outfile;
    cases,
    condition::StormConditions,
    station::Symbol,
    duct_enhancement=0.0,
    chirp_duration=0.2,
    Bw=100e-12,
    n=1,
    stop_when_bouncing=true,
    n_T=400_000,
    resolution=10,
    same_start=false,
    notes="",
)
    mkpath(dirname(outfile))

    # Information about the run
    git_hash, git_dirty = get_git_info()
    date_started = string(now())

    # Setups shared by all cases
    magnetic_field = TsyganenkoMagneticField(condition)
    fieldline = StationFieldLine(magnetic_field, station)
    density = DentonDensity(fieldline; duct_enhancement=duct_enhancement)
    plasma = PlasmaState(density)
    modulation = ChirpModulation(plasma, chirp_duration)
    amplitude = ConstantAmplitude(Bw)

    results = Vector{Any}(nothing, length(cases))
    case_info = Vector{Any}(nothing, length(cases))

    for (k, case) in enumerate(cases)
        @printf("Case %d/%d: E = %.1f keV, α₀ = %.1f°, ω = %.2f Ωₑ, wave %s\n",
                k, length(cases), case.E / 1e3, case.α0, case.ω_frac,
                case.wave_on ? "on" : "off")

        particle = ParticleState(case.E, -cosd(case.α0), fieldline; φ0=case.φ0)

        # The wave is needed for the resonance point, also for wave-off cases with same_start
        wave = WaveState(modulation, amplitude, plasma, fieldline; Ψ0=case.Ψ0)
        ω = case.ω_frac * plasma.Ω_e_eq
        resonance = point_of_resonance(ω, particle, fieldline, plasma, wave; n=n)

        needs_resonance = case.wave_on || same_start
        if needs_resonance && isnothing(resonance)
            println("  No resonance, skipped")
            case_info[k] = (outcome="no resonance", λ_resonance=NaN, t_launch=NaN,
                            start="none")
            continue
        end

        if case.wave_on
            # Starts at the resonance point, with the wave
            t_launch = wave_launch_time(wave, [ω])[1]
            start = "resonance"
            result = boris_mover(
                particle,
                fieldline,
                wave;
                ω=ω,
                store_trajectory=true,
                stop_when_bouncing=stop_when_bouncing,
                n_T=n_T,
                resolution=resolution,
            )
        elseif same_start
            # No wave, but the same start point as the wave-on case
            t_launch = 0.0
            start = "resonance"
            result = boris_mover(
                particle;
                r_resonance=resonance.r,
                store_trajectory=true,
                stop_when_bouncing=stop_when_bouncing,
                n_T=n_T,
                resolution=resolution,
            )
        else
            # No wave, starting at the particle's r0 (the equator)
            t_launch = 0.0
            start = "equator"
            result = boris_mover(
                particle;
                store_trajectory=true,
                stop_when_bouncing=stop_when_bouncing,
                n_T=n_T,
                resolution=resolution,
            )
        end

        # What happened to the particle
        if result.timed_out
            outcome = "timed out"
        elseif isnothing(result.FP)
            outcome = "bounced"
        else
            outcome = "precipitated"
        end

        λ_resonance = isnothing(resonance) ? NaN : resonance.λ
        results[k] = result
        case_info[k] = (outcome=outcome, λ_resonance=λ_resonance, t_launch=t_launch,
                        start=start)

        @printf("  %s after %.4f s, %d stored points\n",
                outcome, result.t[end], size(result.position, 1))
    end

    # Parameters needed to reproduce the run
    params = (
        git_commit=git_hash,
        git_dirty=git_dirty,
        date_started=date_started,
        date_ended=string(now()),

        t=string(condition.t),
        station=station,
        pdyn=condition.pdyn,
        dst=condition.dst,
        byimf=condition.byimf,
        bzimf=condition.bzimf,
        duct_enhancement=duct_enhancement,
        chirp_duration=modulation.t_duration,
        Bw=amplitude.Bw,

        stop_when_bouncing=stop_when_bouncing,
        n_T=n_T,
        resolution=resolution,
        same_start=same_start,
        notes="Additional information:\n" *
              "├── Positions/velocities in SM [m, m/s], t [s] from the start of the " *
              "mover, α [rad], E [eV]\n" *
              "├── Start: resonance point (wave on, or same_start), else the equator\n" *
              "├── info.t_launch: wave clock at the start of the mover [s]\n" *
              "└── " * notes,
    )

    # Save: one group per case
    jldopen(outfile, "w") do file
        file["cases"] = cases
        file["params"] = params
        for k in eachindex(cases)
            group = "case_$k"
            file["$group/info"] = case_info[k]

            # Cases without resonance have no trajectory
            isnothing(results[k]) && continue

            r = results[k]
            file["$group/position"] = r.position      # [n, 3] SM [m]
            file["$group/velocity"] = r.velocity      # [n, 3] [m/s]
            file["$group/t"] = r.t                    # [s]
            file["$group/α"] = r.α                    # [rad]
            file["$group/E"] = r.E                    # [eV]
            file["$group/FP"] = r.FP                  # footpoint or nothing
            file["$group/α_FP"] = r.α_FP
            file["$group/E_FP"] = r.E_FP
        end
    end

    println("Saved to $outfile")
    return (; results, case_info, cases, params)
end
