using AURORA
using Dates

## Get the precomputed table-file for input
simulation_filename = "src/WPI/data/11-26-2026/energy-time-position.jld2"
table_file = "src/input/data/test_flux.jld2"
result_folder = "data/12022026"
figure_folder = "src/input/test_scripts/full_run/figures/12022026"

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
    T_parallel=20e3,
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


## Find one slice that is populated
iμ = 1      # In this data-set, this is 1.5

# Get indices of position bins that are populated
filled = Int[]
for k in 1:length(F.dx_edges) - 1
    if any(>(0), F.I[:, end, k, iμ])
        push!(filled, k)
    end
end

# Choose the center of the interval of filled position bins
ik = filled[cld(length(filled), 2)]
dx_middle = 0.5 * (F.dx_edges[ik] + F.dx_edges[ik+1])

# Get the slice corresponding to the position of the middle dx
S = FluxSlice(F, dx_middle, F.α[iμ])

## Make the model
altitude_lims = [85, 600];         # USE 85!
θ_lims = 180:-60:0                  # Gives 6 beams in total
E_max = 25e3 #40e3;
B_angle_to_zenith = 13;

msis_file = find_msis_file(
    year=year(t),
    month=month(t),
    day=day(t),
    hour=hour(t),
    minute=minute(t),
    lat=ref.lat_deg,
    lon=ref.lon_deg,
    height=85:1:700
)

iri_file = find_iri_file(
    year=year(t),
    month=month(t),
    day=day(t),
    hour=hour(t),
    minute=minute(t),
    lat=ref.lat_deg,
    lon=ref.lon_deg,
    height=85:1:700
)

## Build the model
model = AuroraModel(altitude_lims, θ_lims, E_max, msis_file, iri_file, B_angle_to_zenith)

## Define where to save the results
output = AuroraOutputManager(result_folder; overwrite=false)

## Define input flux
spectrum = TableSpectrum(S)
flux = InputFlux(spectrum; beams=1)


## Create and run the simulation
mode = TimeDependent(duration = 1.05,           # (s) total simulation time
                     dt = 0.05,                # (s) time step for saving data
                     CFL_number = 400,
                     #n_loop = 2,             # (optional) define manually the number of loops to run
                     #max_memory_gb = 2.0,     # (optional) or determine n_loop based on limit memory usage
                     )

sim = AuroraSimulation(model, flux, output; mode)

##
initialize!(model)
##
run!(sim)

## Run the analysis
make_Ie_top_file(sim)
make_volume_excitation_file(sim)
make_current_file(sim)
make_column_excitation_file(sim)

## Make the figure
fig = Figure(size=(1100, 350))
Label(fig[0, 1:5], "Input flux Iₑ(α=$(F.α[iμ])°, dx=$(round(dx_middle, digits=2))km, E, t) at $station $t", fontsize = 20, font = :bold)
##
volume_excitation = load_volume_excitation(result_folder)
ax1 = Axis(fig[1,1], xlabel="time [s]", ylabel="height [km]", title="Volume excitation rate")
hm1 = plot_excitation!(ax1, volume_excitation)
Colorbar(fig[1, 2], hm1; label="Excitation rate")

##
column_excitation = load_column_excitation(result_folder)
ax2 = Axis(fig[1, 3], xlabel="time [s]", ylabel="", title="Column excitation rate")
plot_column_excitation!(ax2, column_excitation)
axislegend(ax2; position=:lt)

##
beams = 1
Ie_top = load_Ie_top(result_folder)
ax3 = Axis(fig[1, 4], xlabel="time [s]", ylabel="Energy [keV]", title="Input flux")
hm3 = plot_input!(ax3, Ie_top; beams=beams, lowclip=:black)
Colorbar(fig[1, 5], hm3; label="Flux [e⁻/m²/s/eV/sr]")
##
save(figure_folder*"/results.png", fig)
