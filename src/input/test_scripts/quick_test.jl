using AURORA
using Dates
using Printf

## Data file and conditions (same as the test run)
test_file = "data/12072026_EnergyTimePosition/WPI.jld2"

station = :sodankyla
t_event = DateTime("2020-12-21T02:00:00")
ref     = LTPReference(station)

#------------------------------------------------------------------------------------------
## 1. Fits for both edges (load_drift_and_onset, polynomial_fit, PolynomialFit, EdgeFits)
#------------------------------------------------------------------------------------------
fits_west = EdgeFits(test_file; α_deg=1.5, edge=:west)
fits_east = EdgeFits(test_file; α_deg=1.5, edge=:east)

println("\n--- 1. Fits ---")
@printf("Valid energy range: %.2f – %.2f keV\n", fits_west.dx_fit.x0, fits_west.dx_fit.x1)
@printf("q_dx west = %.1f, q_dx east = %.1f\n", fits_west.q_dx, fits_east.q_dx)

E_check = range(fits_west.dx_fit.x0, fits_west.dx_fit.x1, length=6)
for E_keV in E_check
    @printf("E = %5.1f keV   west edge = %6.3f km   east edge = %6.3f km   t0 = %6.3f s\n",
            E_keV, fits_west.dx_fit(E_keV), fits_east.dx_fit(E_keV), fits_west.t0_fit(E_keV))
end

#------------------------------------------------------------------------------------------
## 2. Guard: too few points for the polynomial degree (should give an error)
#------------------------------------------------------------------------------------------
println("\n--- 2. Guard for too few points (expect an error message) ---")
try
    EdgeFits(test_file; α_deg=1.5, edge=:west, degree=20)
    println("NO ERROR: the guard did not trigger")
catch e
    println("Error as expected: ", sprint(showerror, e))
end

#------------------------------------------------------------------------------------------
## 3. Distribution parameters
#------------------------------------------------------------------------------------------
conditions     = StormConditions(t_event, 2.0, -28.0, 0.0, 2.0)
magnetic_field = TsyganenkoMagneticField(conditions)
fieldline      = StationFieldLine(magnetic_field, station)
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

#------------------------------------------------------------------------------------------
## 4. Loss-cone check in EdgeSpectrum (should give an error)
#------------------------------------------------------------------------------------------
println("\n--- 4. Loss-cone check (expect an error message) ---")
p_large_losscone = merge(p_distribution, (α_lc = deg2rad(2.0),))   # 2° loss cone > 1.5°
try
    EdgeSpectrum(fits_west, 0.0, p_large_losscone)
    println("NO ERROR: the loss-cone check did not trigger")
catch e
    println("Error as expected: ", sprint(showerror, e))
end

#------------------------------------------------------------------------------------------
## 5. is_inside_patch at several positions, both edges
#------------------------------------------------------------------------------------------
println("\n--- 5. is_inside_patch (rows: positions, columns: energies) ---")
@printf("Energies [keV]: %s\n", join([@sprintf("%.1f", E) for E in E_check], ", "))

for (label, fits) in [("west", fits_west), ("east", fits_east)]
    println("Edge: $label")
    for x in [-1.0, 0.0, 1.0, 1.5, 2.0, 3.0]
        spectrum = EdgeSpectrum(fits, x, p_distribution)
        inside = [is_inside_patch(spectrum, E) for E in E_check]
        @printf("  x = %5.1f km: %s\n", x, join(Int.(inside), " "))
    end
end

#------------------------------------------------------------------------------------------
## 6. Model grids
#------------------------------------------------------------------------------------------
E_max = ceil(fits_west.dx_fit.x1 * 1.1) * 1e3      # [eV]

altitude_lims     = [85, 600]
θ_lims            = 180:-60:0
B_angle_to_zenith = 13

msis_file = find_msis_file(
    year=year(t_event), month=month(t_event), day=day(t_event),
    hour=hour(t_event), minute=minute(t_event),
    lat=ref.lat_deg, lon=ref.lon_deg, height=85:1:700
)
iri_file = find_iri_file(
    year=year(t_event), month=month(t_event), day=day(t_event),
    hour=hour(t_event), minute=minute(t_event),
    lat=ref.lat_deg, lon=ref.lon_deg, height=85:1:700
)

model = AuroraModel(altitude_lims, θ_lims, E_max, msis_file, iri_file, B_angle_to_zenith)

#------------------------------------------------------------------------------------------
## 7. number_flux convergence in one model bin
#------------------------------------------------------------------------------------------
println("\n--- 7. number_flux convergence ---")
iE_check = 2000
E_low  = model.energy_grid.E_edges[iE_check]
E_high = model.energy_grid.E_edges[iE_check + 1]
α_rad  = deg2rad(1.5)

Φ_20  = number_flux(E_low, E_high, α_rad, p_distribution; n=20)
Φ_200 = number_flux(E_low, E_high, α_rad, p_distribution; n=200)
@printf("Φ(n=20) = %.6e, Φ(n=200) = %.6e, relative difference = %.2e\n",
        Φ_20, Φ_200, abs(Φ_20 - Φ_200) / Φ_200)

#------------------------------------------------------------------------------------------
## 8. compute_flux at one position on the western edge
#------------------------------------------------------------------------------------------
println("\n--- 8. compute_flux ---")
x_test     = 2.0
spectrum   = EdgeSpectrum(fits_west, x_test, p_distribution)
input_flux = InputFlux(spectrum; beams=1)

t_test  = 0.0:0.05:1.0
Ie_test = compute_flux(input_flux, model, t_test)
@show size(Ie_test)

E_centers_keV = model.energy_grid.E_centers ./ 1e3
on_at_end = findall(>(0), Ie_test[1, end, :])
if isempty(on_at_end)
    println("No energies are on at the end")
else
    @printf("Energies on at the end: %.2f – %.2f keV (%d bins)\n",
            E_centers_keV[first(on_at_end)], E_centers_keV[last(on_at_end)], length(on_at_end))
end

for k in eachindex(t_test)
    n_on = count(>(0), Ie_test[1, k, :])
    @printf("t = %.2f s: %4d bins on\n", t_test[k], n_on)
end

for i_μ in 1:size(Ie_test, 1)
    @printf("beam %d (μ = %+.2f): max = %.3e\n",
            i_μ, model.pitch_angle_grid.μ_center[i_μ], maximum(Ie_test[i_μ, :, :]))
end
