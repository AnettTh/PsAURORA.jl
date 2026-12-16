using Dates
using JLD2

function run_wave_particle_interaction(
    outfile;
    E,
    α0,
    ω_frac,
    Ψ0,
    φ0=0.0,
    condition::StormConditions,
    station::Symbol,
    duct_enhancement=0.0,
    chirp_duration=0.2,    # [s]
    Bw=100e-12,            # [T]
    n=1,
    notes="",
    denton_density=true,
)

    # Name file and specify folder
    mkpath(dirname(outfile))

    # Make grids, even with just one entry
    E_grid = as_vector(E)         # [eV]
    α0_grid = as_vector(α0)       # [°]
    ω_fracs = as_vector(ω_frac)
    Ψ0_grid = as_vector(Ψ0)
    φ0_grid = as_vector(φ0)

    μ0_grid = -cos.(deg2rad.(α0_grid))

    # Count to decide shape
    nE = length(E_grid)
    nα = length(α0_grid)
    nω = length(ω_fracs)
    nΨ = length(Ψ0_grid)
    nφ = length(φ0_grid)

    # Get info about the run, to put in the saved file
    git_hash, git_dirty = get_git_info()
    date_started = string(now())

    # Setups that are shared over the grid-points
    magnetic_field = TsyganenkoMagneticField(condition)
    fieldline = StationFieldLine(magnetic_field, station)

    if denton_density
        density = DentonDensity(
            fieldline;
            duct_enhancement=duct_enhancement,
            extrapolated=false,
        )
    else
        density = HybridDensity(
            fieldline,
            condition,
            LTPReference(station);
            duct_enhancement=duct_enhancement
        )
    end

    plasma = PlasmaState(density)

    modulation = ChirpModulation(plasma, chirp_duration)
    amplitude = ConstantAmplitude(Bw)

    ωs = ω_fracs .* plasma.Ω_e_eq

    # Make output arrays
    TOF = fill(NaN, nE, nα, nω, nΨ, nφ)
    FP = fill(NaN, 3, nE, nα, nω, nΨ, nφ)
    α_FP = fill(NaN, nE, nα, nω, nΨ, nφ)

    # Make one particle per combination of E and α0
    index_pairs = CartesianIndices((nE, nα))
    particles = Matrix{Union{Nothing, ParticleState}}(nothing, nE, nα)

    for k in eachindex(index_pairs)
        iE, iα = Tuple(index_pairs[k])
        particles[iE, iα] = ParticleState(E_grid[iE], μ0_grid[iα], fieldline)
    end

    # Combinations that are run in parallel for each wave
    index_triples = CartesianIndices((nE, nα, nφ))

    # The main loop, filling the output arrays
    for iΨ in 1:nΨ
        wave = WaveState(modulation, amplitude, plasma, fieldline; Ψ0=Ψ0_grid[iΨ])

        progress_run = Progress(
            length(index_triples);
            desc = "Ψ₀ = $(round(rad2deg(Ψ0_grid[iΨ]), digits=0))° ($iΨ/$nΨ): ",
        )

        Threads.@threads :greedy for k in eachindex(index_triples)
            iE, iα, iφ = Tuple(index_triples[k])
            particle = particles[iE, iα]

            result = wave_particle_interaction(
                ωs,
                particle,
                fieldline,
                plasma,
                wave;
                n=n,
                φ0=φ0_grid[iφ]
            )

            TOF[iE, iα, :, iΨ, iφ]   = result.TOF
            FP[:, iE, iα, :, iΨ, iφ] = result.FP
            α_FP[iE, iα, :, iΨ, iφ]  = result.α_FP

            next!(progress_run)
        end
    end

    # Parameters needed to reproduce the run
    params = (
        # Provenance
        git_commit = git_hash,
        git_dirty = git_dirty,
        date_started = date_started,
        date_ended = string(now()),
        n_threads = Threads.nthreads(),

        t                = string(condition.t),
        station          = station,
        pdyn             = condition.pdyn,
        dst              = condition.dst,
        byimf            = condition.byimf,
        bzimf            = condition.bzimf,
        duct_enhancement = duct_enhancement,
        chirp_duration   = modulation.t_duration,
        Bw               = amplitude.Bw,
        denton_density   = denton_density,

        notes = "Additional information:\n" *
                "├── TOF [s]: NaN = no resonance, 0.0 = bounced, inf = timed out," *
                " FP in SM [m] at `t`\n" *
                "├── Shape of output: TOF/α_FP[E, α0, ω, Ψ0, φ0]," *
                " FP[xyz, E, α0, ω, Ψ0, φ0]\n" *
                "├── E [eV], α0 [deg], ω_frac [1], Ψ0 [rad], φ0 [rad]\n" *
                "└── " * notes
    )

    # NOTE: TEMPORARILY SAVING THE density profile as well, to double-check what it is using
    n_e_profile = plasma.n_e
    r_profile = fieldline.rs

    # Save result
    jldsave(outfile; E_grid, α0_grid, ω_fracs, Ψ0_grid, φ0_grid, TOF, FP, α_FP, params,
        n_e_profile, r_profile)

    # Count precipitations
    n_total = length(TOF)
    n_precipitated = count(x -> isfinite(x) && x > 0, TOF)

    # Calculate total run-time
    run_time = canonicalize(
        round(DateTime(params.date_ended) - DateTime(date_started), Second)
    )

    # Print informative message
    println("Saved to $(outfile)")
    println(
        "  Grid: $(nE) E × $(nα) α₀ × $(nω) ω × $(nΨ) Ψ₀ × $(nφ) φ₀ = $(n_total) samples"
    )
    println("  No resonance: $(count(isnan, TOF))")
    println("  Bounced: $(count(==(0.0), TOF))")
    println("  Timed out: $(count(isinf, TOF))")
    println("  Precipitated: $(n_precipitated) " *
            "($(round(100 * n_precipitated / n_total, digits=2)) %) \n")
    println("$notes \n")
    println("  Run time: $run_time")
    return nothing
end
