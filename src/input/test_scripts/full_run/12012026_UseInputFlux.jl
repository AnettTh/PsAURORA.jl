using AURORA

## Get the precomputed table-file for input
table_file = "src/input/data/test_flux.jld2"
F = load_input_flux(table_file)

## Find one slice that is populated
iμ = 2      # In this data-set, this is 1.5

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
altitude_lims = [100, 600];         # USE 85!
θ_lims = 180:-30:0                  # Gives 6 beams in total
E_max = 40e3;
B_angle_to_zenith = 13;

msis_file = find_msis_file(
    year=2020, month=12, day=21, hour=02, minute=0, lat=67.37, lon=26.64, height=85:1:700
    );
iri_file = find_iri_file(
    year=2020, month=12, day=21, hour=02, minute=0, lat=67.37, lon=26.64, height=85:1:700
    );

## Build the model
model = AuroraModel(altitude_lims, θ_lims, E_max, msis_file, iri_file, B_angle_to_zenith)

## Define where to save the results
folder = "data/WPI_test2"
output = AuroraOutputManager(folder; overwrite=false)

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

## Run the analysis
make_Ie_top_file(sim)
make_volume_excitation_file(sim)
make_current_file(sim)
make_column_excitation_file(sim)

##
volume_excitation = load_volume_excitation(folder)
fig = Figure(size=(1100, 300))
ax1 = Axis(fig[1,1], xlabel="time [s]", ylabel="height [km]", title="Volume excitation rate")
hm1 = plot_excitation!(ax1, volume_excitation)
Colorbar(fig[1, 2], hm1; label="Excitation rate")

##
column_excitation = load_column_excitation(folder)
ax2 = Axis(fig[1, 3], xlabel="", ylabel="", title="Column excitation rate")
plot_column_excitation!(ax2, column_excitation)
axislegend(ax2; position=:lt)

##
beams = 1
Ie_top = load_Ie_top(folder)
ax3 = Axis(fig[1, 4], xlabel="", ylabel="", title="Input flux")
hm3 = plot_input!(ax3, Ie_top; beams=beams, colorrange=colorrange, lowclip=:black)
Colorbar(fig[1, 5], hm3; label="Flux [e⁻/m²/s/eV/sr]")
##
#save("src/input/test_scripts/input_flux/figures/12012026_TestRun/results.png", fig)
