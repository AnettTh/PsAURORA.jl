using AURORA
using CairoMakie
using Dates
using JLD2

## Where the simulation lies
simulation_filename = "src/WPI/data/11-26-2026/energy-time-position.jld2"

# Parent folder for the result, one folder per window
result_folder = "data/12032026"
mkpath(result_folder)

# Where to put the figures
figure_folder = "src/input/test_scripts/full_run/figures/12032026"
mkpath(figure_folder)


## Define time and position of the simulation
station = :sodankyla
ref = LTPReference(station)
t = DateTime("2020-12-21T02:00:00")


## Get magnetic field and fieldline
magnetic_field = TsyganenkoMagneticField(t; pdyn=2.0, dst=-28.0, byimf=0.0, bzimf=2.0)
fieldline = StationFieldLine(magnetic_field, ref, t)

# Define the parameters used in the subtracted bimaxwellian distribution
density_model = DentonDensity(fieldline)
p_distribution = (
    N=electron_density(density_model, fieldline.position_eq),
    T_parallel=10e3,    # ONLY CHANGE MADE FROM PREVIOUS RUN
    A=0.0,
    Δ=0.0,
    r=2.0,
    M=20,
    α_lc=losscone_angle(fieldline)
)

## Get the input flux table
E_grid = range(7e3, 40e3, length=150)
n_E = 150
n_t = 200
n_dx = 5

F = build_input_flux(
    simulation_filename,
    E_grid,
    n_E,
    p_distribution;
    α_deg_use=[1.5, 5.0],
    n_t=n_t,
    n_dx=n_dx
)
save_input_flux(joinpath(result_folder, "input_flux_table.jld2"), F, (; p_distribution))   # keep the table with the runs

## Find all slices that are populated
iμ = 1      # In this data-set, this is 1.5

filled = Int[]
for k in 1:length(F.dx_edges) - 1
    if any(>(0), F.I[:, end, k, iμ])
        push!(filled, k)
    end
end
@show filled

## Make the model once, with an energy grid that covers the highest populated window
E_top_keV = maximum(
    F.E_keV_edges[last(findall(>(0), F.I[:, end, k, iμ])) + 1] for k in filled
)
E_max = ceil(E_top_keV * 1.1) * 1e3              # keV rounded up, converted to eV
@show E_max

altitude_lims = [85, 600];         # USE 85!
θ_lims = 180:-60:0                 # 3 beams (180:-30:0 gives 6)
B_angle_to_zenith = 13;

msis_file = find_msis_file(
    year=year(t), month=month(t), day=day(t), hour=hour(t), minute=minute(t),
    lat=ref.lat_deg, lon=ref.lon_deg, height=85:1:700
)
iri_file = find_iri_file(
    year=year(t), month=month(t), day=day(t), hour=hour(t), minute=minute(t),
    lat=ref.lat_deg, lon=ref.lon_deg, height=85:1:700
)

model = AuroraModel(altitude_lims, θ_lims, E_max, msis_file, iri_file, B_angle_to_zenith)
initialize!(model)
length(model.scattering.Ω_beam) == length(model.pitch_angle_grid.μ_center) ||
    error("Ω_beam is not filled after initialize!")

## Run one simulation per populated dx window
failed = Int[]
for ik in filled
    dx_middle = 0.5 * (F.dx_edges[ik] + F.dx_edges[ik+1])
    run_name  = "window$(ik)_dx$(round(dx_middle, digits=2))_a$(F.α[iμ])"
    run_folder = joinpath(result_folder, run_name)

    if isdir(run_folder)
        @info "Skipping $run_name, the folder already exists"
        continue
    end

    try
        # Get the slice corresponding to the position of this window
        S = FluxSlice(F, dx_middle, F.α[iμ])

        output = AuroraOutputManager(run_folder; overwrite=false)

        spectrum = TableSpectrum(S)
        flux = InputFlux(spectrum; beams=1)

        mode = TimeDependent(duration = 1.05,           # (s) total simulation time
                             dt = 0.05,                 # (s) time step for saving data
                             CFL_number = 400)

        sim = AuroraSimulation(model, flux, output; mode)
        run!(sim)

        ## Run the analysis
        make_Ie_top_file(sim)
        make_volume_excitation_file(sim)
        make_current_file(sim)
        make_column_excitation_file(sim)

        ## Record what this run was
        jldsave(joinpath(run_folder, "run_info.jld2");
            window = ik,
            dx_km_requested = S.dx_km_requested,
            dx_window = S.dx_window,
            α_deg = S.α_deg,
            station, time = string(t),
            p_distribution, E_max,
            table_params = F.params,       # only if you added params to InputFluxTable
        )
    catch e
        @error "Run failed for $run_name" exception=(e, catch_backtrace())
        push!(failed, ik)
    end
end

@show failed


## Find the run folders (each has a run_info.jld2)
run_names = [d for d in sort(readdir(result_folder))
             if isfile(joinpath(result_folder, d, "run_info.jld2"))]
@show run_names

## Pass 1: one colour range for the input flux, shared by all runs
# Same quantity as plot_input!: differential flux per eV per sr for the selected beam
beams = 1
flux_max = 0.0
for name in run_names
    Ie = load_Ie_top(joinpath(result_folder, name))
    Ω  = 2π * abs(Ie.μ_lims[beams + 1] - Ie.μ_lims[beams])
    f  = Ie.Ietop[beams, :, :] ./ Ω ./ Ie.ΔE'            # [t, E]
    flux_max = max(flux_max, maximum(f))
end
input_colorrange = (flux_max / 1e2, flux_max)             # two decades; adjust to taste
@show input_colorrange

## Pass 2: one figure per run
for name in run_names
    run_folder = joinpath(result_folder, name)
    try
        info = load(joinpath(run_folder, "run_info.jld2"))

        fig = Figure(size=(1100, 350))
        Label(fig[0, 1:5],
            "Input flux Iₑ(α=$(info["α_deg"])°, dx=$(round(info["dx_km_requested"], digits=2)) km, E, t) " *
            "at $(info["station"]) $(info["time"])",
            fontsize=20, font=:bold)

        volume_excitation = load_volume_excitation(run_folder)
        ax1 = Axis(fig[1, 1], xlabel="time [s]", ylabel="height [km]", title="Volume excitation rate")
        hm1 = plot_excitation!(ax1, volume_excitation)
        Colorbar(fig[1, 2], hm1; label="Excitation rate")

        column_excitation = load_column_excitation(run_folder)
        ax2 = Axis(fig[1, 3], xlabel="time [s]", ylabel="", title="Column excitation rate")
        plot_column_excitation!(ax2, column_excitation)
        axislegend(ax2; position=:lt)

        Ie_top = load_Ie_top(run_folder)
        ax3 = Axis(fig[1, 4], xlabel="time [s]", ylabel="Energy [keV]", title="Input flux")
        hm3 = plot_input!(ax3, Ie_top; beams=beams, colorrange=input_colorrange, lowclip=:black)
        Colorbar(fig[1, 5], hm3; label="Flux [e⁻/m²/s/eV/sr]")

        save(joinpath(figure_folder, name * ".png"), fig)
    catch e
        @warn "Figure failed for $name" exception=(e, catch_backtrace())
    end
end
