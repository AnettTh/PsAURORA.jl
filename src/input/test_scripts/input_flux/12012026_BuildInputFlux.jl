using AURORA
using Dates

## Make magnetic field and field lines
station = :sodankyla
ref = LTPReference(station)
t = DateTime("2020-12-21T02:00:00")
pdyn = 2.0
dst = -28.0
byimf = 0.0
bzimf = 2.0

magnetic_field = TsyganenkoMagneticField(t; pdyn=pdyn, dst=dst, byimf=byimf, bzimf=bzimf)
fieldline = StationFieldLine(magnetic_field, ref, t)

# Find the initial density
density_model = DentonDensity(fieldline)

# Define parameters for the subtracted bimaxwellian distribution
p = (
    N=electron_density(density_model, fieldline.position_eq),
    T_parallel=20e3,
    A=0.0,
    Δ=0.0,
    r=2.0,
    M=20,
    α_lc=losscone_angle(fieldline)
)

filename = "src/WPI/data/11-26-2026/energy-time-position.jld2"
E_grid = range(7e3, 40e3, length=150)
n_E = 50

F = build_input_flux(filename, E_grid, n_E, p; α_deg_use=5.0)
