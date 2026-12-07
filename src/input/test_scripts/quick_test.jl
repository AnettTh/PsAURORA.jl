
##
test_file = "data/12072026_EnergyTimePosition/WPI.jld2"

# Distribution parameters (same as your run script)
magnetic_field = TsyganenkoMagneticField(StormConditions(DateTime("2020-12-21T02:00:00"), 2.0, -28.0, 0.0, 2.0))
fieldline      = StationFieldLine(magnetic_field, :sodankyla)
density_model  = DentonDensity(fieldline)

p_distribution = (
    N          = electron_density(density_model, fieldline.position_eq),
    T_parallel = 30e3,
    A          = 0.0,
    Δ          = 0.0,
    r          = 2.0,
    M          = 20,
    α_lc       = losscone_angle(fieldline),
)

## Build the table
F_table = build_input_flux(test_file, p_distribution; α_deg_use=[1.5], n_dx=5)
display(F_table)

# Save and reload
table_file = "data/test/input_flux_table_test.jld2"
save_input_flux(table_file, F_table)
F_loaded = load_input_flux(table_file)
@show F_loaded.I == F_table.I
@show F_loaded.data_params == F_table.data_params
@show F_loaded.flux_params == F_table.flux_params

# Slice and spectrum from the first populated window at 1.5°
ik = findfirst(k -> any(>(0), F_table.I[:, end, k, 1]), 1:length(F_table.dx_edges)-1)
dx_middle = 0.5 * (F_table.dx_edges[ik] + F_table.dx_edges[ik+1])

S_test = FluxSlice(F_table, dx_middle, 1.5)
display(S_test)
spectrum_test = TableSpectrum(S_test)
display(spectrum_test)
