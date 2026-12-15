"""
    as_vector(x)

Turn a scalar or a collection into a `Vector{Float64}`, allowing a single value to be passed
where a grid is expected.
"""
function as_vector(x)
    return Float64.(vec([x;]))
end


"""
    get_git_info()

Return the short commit hash of the repo and whether it has uncommitted changes.
"""
function get_git_info()
    git_hash = try
        readchomp(`git -C $(pkgdir(@__MODULE__)) rev-parse --short HEAD`)
    catch
        "unknown"
    end

    git_dirty = try
        !isempty(readchomp(`git -C $(pkgdir(@__MODULE__)) status --porcelain`))
    catch
        missing
    end

    return git_hash, git_dirty
end


function load_precipitated(file; keep=(:E, :α0), flatten=false)
    data = load(file)
    TOF = data["TOF"]                  # [E, α0, ω, Ψ0, φ0]
    FP = data["FP"]                    # [xyz, E, α0, ω, Ψ0, φ0]
    α_FP = data["α_FP"]                # [E, α0, ω, Ψ0, φ0]
    params = data["params"]

    # Grid values per dimension, in the order of the TOF dimensions
    dimension_names = (:E, :α0, :ω, :Ψ0, :φ0)
    grids = (
        data["E_grid"],
        data["α0_grid"],
        data["ω_fracs"],
        data["Ψ0_grid"],
        data["φ0_grid"]
    )

    # Define which dimentions to keep
    kept_dimensions = Int[]
    for name in keep
        d = findfirst(==(name), dimension_names)
        isnothing(d) && throw(ArgumentError("Unknown dimension :$name, use $dimension_names"))
        push!(kept_dimensions, d)
    end

    # For the conversion of footpoints to east/north of the station
    ref = LTPReference(params.station)

    # For the conversion to time-after-first-arrival
    t_sim = DateTime(params.t)
    t_ref = global_time_reference(data)

    # One element per combination of the kept dimensions
    group_size = Tuple(size(TOF, d) for d in kept_dimensions)
    TOF_out    = [Float64[] for _ in CartesianIndices(group_size)]
    t_out      = [Float64[] for _ in CartesianIndices(group_size)]
    E_out      = [Float64[] for _ in CartesianIndices(group_size)]
    α0_out     = [Float64[] for _ in CartesianIndices(group_size)]
    ω_out      = [Float64[] for _ in CartesianIndices(group_size)]
    Ψ0_out     = [Float64[] for _ in CartesianIndices(group_size)]
    φ0_out     = [Float64[] for _ in CartesianIndices(group_size)]
    east_out   = [Float64[] for _ in CartesianIndices(group_size)]
    north_out  = [Float64[] for _ in CartesianIndices(group_size)]
    α_FP_out   = [Float64[] for _ in CartesianIndices(group_size)]
    FP_columns = [Vector{Float64}[] for _ in CartesianIndices(group_size)]

    # Go through the precipitated samples and add each to its group
    idx_precipitated = findall(x -> isfinite(x) && x > 0, TOF)

    for idx in idx_precipitated
        iE, iα, iω, iΨ, iφ = Tuple(idx)
        g = Tuple(Tuple(idx)[d] for d in kept_dimensions)

        fp = FP[:, idx]
        enu = FP_to_ENU(fp, ref, t_sim)

        push!(TOF_out[g...]   , TOF[idx])
        push!(t_out[g...]     , TOF[idx] - t_ref)
        push!(E_out[g...]     , grids[1][iE])
        push!(α0_out[g...]    , grids[2][iα])
        push!(ω_out[g...]     , grids[3][iω])
        push!(Ψ0_out[g...]    , grids[4][iΨ])
        push!(φ0_out[g...]    , grids[5][iφ])
        push!(east_out[g...]  , enu[1] / 1e3)
        push!(north_out[g...] , enu[2] / 1e3)
        push!(α_FP_out[g...]  , α_FP[idx])
        push!(FP_columns[g...], fp)
    end

    # Footpoints as one [3, n] matrix per group
    FP_out = [
        isempty(columns) ? zeros(3, 0) : reduce(hcat, columns) for columns in FP_columns
    ]

    # Grid values of the kept dimensions, to label the groups
    kept_grids = NamedTuple{Tuple(keep)}(Tuple(grids[d] for d in kept_dimensions))

    if flatten
        # Which group each sample came from (index among the kept dimensions)
        group_of_sample = CartesianIndex[]
        for g in CartesianIndices(group_size)
            for _ in 1:length(TOF_out[g])
                push!(group_of_sample, g)
            end
        end

        return (
            TOF   = reduce(vcat, vec(TOF_out); init=Float64[]),
            t     = reduce(vcat, vec(t_out); init=Float64[]),
            E     = reduce(vcat, vec(E_out); init=Float64[]),
            α0    = reduce(vcat, vec(α0_out); init=Float64[]),
            ω_frac= reduce(vcat, vec(ω_out); init=Float64[]),
            Ψ0    = reduce(vcat, vec(Ψ0_out); init=Float64[]),
            φ0    = reduce(vcat, vec(φ0_out); init=Float64[]),
            east  = reduce(vcat, vec(east_out); init=Float64[]),
            north = reduce(vcat, vec(north_out); init=Float64[]),
            α_FP  = reduce(vcat, vec(α_FP_out); init=Float64[]),
            FP    = reduce(hcat, vec(FP_out); init=zeros(3, 0)),

            group=group_of_sample,
            keep=keep,
            grids=kept_grids,
        )
    end

    return (
        TOF=TOF_out,          # [s], as stored
        t=t_out,              # [s] from the earliest arrival in the file
        E=E_out,              # [eV]
        α0=α0_out,            # [°]
        ω_frac=ω_out,         # [Ωₑ at the equator]
        Ψ0=Ψ0_out,            # [rad]
        φ0=φ0_out,            # [rad]
        east=east_out,        # [km] east of the station
        north=north_out,      # [km] north of the station
        α_FP=α_FP_out,        # [rad]
        FP=FP_out,            # [3, n] SM [m] per group
        keep=keep,
        grids=kept_grids,     # values along each kept dimension
    )
end

function list_cases(data; outcome=:precipitated)
    # With shape [E, α0, ω, Ψ0, φ0]
    TOF = data["TOF"]

    # Which samples to select
    if outcome == :precipitated
        selected = findall(x -> isfinite(x) && x > 0, TOF)
    elseif outcome == :resonant
        selected = findall(!isnan, TOF)
    elseif outcome == :bounced
        selected = findall(==(0.0), TOF)
    elseif outcome == :timed_out
        selected = findall(isinf, TOF)
    else
        throw(ArgumentError(
            "outcome must be :precipitated, :resonant, :bounced or :timed_out"
        ))
    end

    # Find the cases with the correct outcome
    cases = []
    for idx in selected
        iE, iα, iω, iΨ, iφ = Tuple(idx)
        push!(cases, (
            E=data["E_grid"][iE],              # [eV]
            α0=data["α0_grid"][iα],            # [°]
            ω_frac=data["ω_fracs"][iω],        # [Ωₑ at the equator]
            Ψ0=data["Ψ0_grid"][iΨ],            # [rad]
            φ0=data["φ0_grid"][iφ],            # [rad]
            TOF=TOF[idx],                      # [s] as stored
            index=idx,                         # position in the TOF array
        ))
    end
    return cases
end

function setup_from_params(params)
    # Make the magnetic field and field line
    conditions = StormConditions(
        DateTime(params.t);
        pdyn=params.pdyn,
        dst=params.dst,
        byimf=params.byimf,
        bzimf=params.bzimf
    )
    magnetic_field = TsyganenkoMagneticField(conditions)
    fieldline = StationFieldLine(magnetic_field, params.station)

    # Get the same density model as in the run
    if params.denton_density
        density = DentonDensity(fieldline; duct_enhancement=params.duct_enhancement)
    else
        density = FieldDependentDensity(
            fieldline,
            params.n_eq;
            duct_enhancement=params.duct_enhancement
        )
    end

    # Make the plasma and the wave parameters
    plasma = PlasmaState(density)
    modulation = ChirpModulation(plasma, params.chirp_duration)
    amplitude = ConstantAmplitude(params.Bw)

    return (; magnetic_field, fieldline, plasma, modulation, amplitude)
end

function build_case(case, setup)

    particle = ParticleState(case.E, -cosd(case.α0), setup.fieldline)
    wave = WaveState(
        setup.modulation,
        setup.amplitude,
        setup.plasma,
        setup.fieldline;
        Ψ0=case.Ψ0
    )
    ω = case.ω_frac * setup.plasma.Ω_e_eq

    return (; particle, wave, ω)
end
