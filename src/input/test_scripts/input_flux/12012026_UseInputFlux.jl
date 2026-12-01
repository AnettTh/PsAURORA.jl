using AURORA

## Get one slice of the flux that is populated
table_file = "src/input/data/test_flux.jld2"
F = load_input_flux(table_file)

iμ = 1
filled = [k for k in 1:length(F.dx_edges)-1 if any(>(0), F.I[:, end, k, iμ])]
ik = filled[cld(length(filled), 2)]
dx_mid = 0.5 * (F.dx_edges[ik] + F.dx_edges[ik+1])

S = FluxSlice(F, dx_mid, F.α[iμ])

## Make the model
altitude_lims = [100, 600];     # (km) altitude limits of the ionosphere
θ_lims = 180:-30:0              # (°) angle-limits for the electron beams
E_max = 40e3;                  # (eV) upper limit to the energy grid
B_angle_to_zenith = 13;         # (°) angle between the B-field line and the zenith

msis_file = find_msis_file(
    year=2020, month=12, day=21, hour=02, minute=0, lat=67.37, lon=26.64, height=85:1:700
    );
iri_file = find_iri_file(
    year=2020, month=12, day=21, hour=02, minute=0, lat=67.37, lon=26.64, height=85:1:700
    );

## Build the model
model = AuroraModel(altitude_lims, θ_lims, E_max, msis_file, iri_file, B_angle_to_zenith)

## Define where to save the results
output = AuroraOutputManager("data/WPI_test2"; overwrite=false)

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
length(model.scattering.Ω_beam) == 6 || error("Ω_beam is not filled after initialize!")
##
run!(sim)

## Plot the input
fig = plot_input(sim)
save("src/input/test_scripts/input_flux/figures/12012026_TestFlux.png", fig)

## Run the analysis
make_Ie_top_file(sim)
make_volume_excitation_file(sim)
make_current_file(sim)
make_column_excitation_file(sim)
