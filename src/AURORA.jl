module AURORA

# TODO: Check all files for radians/degrees-consistency!!!
include("constants.jl")
export RE, mu0, M, z_ionosphere, eV_in_J, mₑ, c₀, BE, qₑ, ε₀, ps
export my_6_favorite_colors

include("grids/abstract_grid.jl")
include("grids/altitude_grid.jl")
include("grids/energy_grid.jl")
include("grids/pitch_angle_grid.jl")
export AbstractGrid, AltitudeGrid, EnergyGrid, PitchAngleGrid

include("ionosphere/ionosphere.jl")
export Ionosphere
include("ionosphere/iri/iri.jl")
include("ionosphere/msis/msis.jl")
export find_msis_file, find_nrlmsis_file
export find_iri_file

include("physics/cross_sections/e_N2_cross_sections.jl")
include("physics/cross_sections/e_O2_cross_sections.jl")
include("physics/cross_sections/e_O_cross_sections.jl")
include("physics/cross_sections/emission_cross_sections.jl")
include("physics/cross_sections/cross_sections.jl")

include("physics/cache_policy.jl")
export CachePolicy
include("physics/scattering.jl")
include("physics/scattering_cache.jl")
export ScatteringData, clear_scattering_cache!
include("physics/phase_functions.jl")
export phase_fcn_N2, phase_fcn_O2, phase_fcn_O, convert_phase_fcn_to_3D

include("physics/laws.jl")
export ExprLaw, @law

include("physics/cascading.jl")
include("physics/cascading_cache.jl")
export clear_cascading_cache!

include("physics/species.jl")
export NeutralSpecies, MSISDensity, VectorDensity
export N2Species, O2Species, OSpecies

include("WPI/coordinates.jl")
export Cartesian, Dipolar, SM_to_GEO, SM_to_ENU, FP_to_ENU, LatitudeLongitudeAltitude, LTPReference
export solar_coefficients, subsolar_point, sun_unit_vector_GEO, axis_SM, dipole_tilt
export LLA_to_SM
export longitude_to_MLT

include("WPI/make_storm_conditions.jl")
export StormConditions

include("WPI/make_magnetic_field.jl")
export AbstractMagneticField, DipoleMagneticField, TsyganenkoMagneticField

include("WPI/magnetic_field.jl")
export dipole_field, tsyganenko_field_gsm, magnetic_basis

include("WPI/make_station_fieldline.jl")
export AbstractFieldLine, StationFieldLine, trace_fieldline

include("WPI/calculate_plasma_parameters.jl")
export velocity_from_kinetic_energy
export gyro_frequency, larmor_radius, gyrocenter
export losscone_angle, pitch_angle
export quarter_bounceperiod, average_driftvelocity, total_drift


include("polynomial_fit.jl")
export PolynomialFit, polynomial_fit

include("WPI/denton_density.jl")
export ne_denton, denton_density_model

include("WPI/make_density.jl")
export AbstractDensityModel, FieldDependentDensity, DentonDensity, HybridDensity
export electron_density, IRI_density

include("WPI/analytical_results.jl")
export minimal_resonance_energy

include("WPI/make_plasma.jl")
export Ωe_at_λ, ωpe_at_λ, PlasmaState, plasma_indices

include("WPI/make_particle.jl")
export ParticleState

include("WPI/make_wave.jl")
export AbstractWaveModulation, ChirpModulation, MonochromaticModulation, DemekhovModulation
export wave_frequency
export AbstractAmplitude, ConstantAmplitude
export wave_amplitude
export WaveState
export wave_fields

include("WPI/dispersion.jl")
export dispersion_relation_whistler_branch, group_velocity_whistler_wave

include("WPI/WPI_dynamics.jl")
export wave_launch_time
export wave_transit, particle_transit, wave_particle_interaction
export parallel_velocity, wave_particle_interaction_field_dependent, t0, point_of_resonance
export wave_transit, electron_transit, parallel_wavenumber, wave_chirp

include("WPI/particle_tracer.jl")
export boris_mover

include("WPI/wrapper_for_simulation.jl")
export run_wave_particle_interaction

include("WPI/wrapper_for_boris.jl")
export run_particle_tracer

#-------------
include("model.jl")
export AuroraModel, make_altitude_grid, make_energy_grid

include("input/make_subtracted_bimaxwellian.jl")
export SubtractedBiMaxwellian

include("input/spectra.jl")
include("input/modulations.jl")
include("input/input_flux.jl")
export AbstractSpectrum, FlatSpectrum, GaussianSpectrum, MaxwellianSpectrum, FileSpectrum
export AbstractModulation, ConstantModulation, SinusoidalFlickering, SquareFlickering, SmoothOnset
export InputFlux, evaluate_spectrum, apply_modulation, compute_flux
export Ie_top_from_file

include("input/make_edge_spectrum.jl")
export EdgeFits, EdgeSpectrum, is_inside_patch, number_flux, global_time_reference

include("input/make_edge_spectrum_flux.jl")
export compute_flux

include("solvers/transport_matrices.jl")
include("solvers/matrix_building.jl")

include("solvers/energy_degradation.jl")

include("solvers/sparse_indexing.jl")
include("solvers/steady_state.jl")
include("solvers/crank_nicolson.jl")

include("simulation/workspace.jl")
include("output/output_manager.jl")
export AuroraOutputManager
include("simulation/loop_planning.jl")
include("simulation/types.jl")
export AuroraSimulation
export AbstractMode, SteadyStateMode, TimeDependentMode, SteadyState, TimeDependent
export AbstractTimeConfig, SingleStepConfig, UniformTimeGrid, RefinedTimeGrid
include("simulation/initialize.jl")
export initialize!
include("output/write.jl")
include("output/read.jl")
export SimulationResult, load_results, load_coordinates
include("simulation/run.jl")
export run!

include("utilities.jl")
export v_of_E, mu_avg, beam_weight
include("WPI/utilities.jl")
export get_git_info, as_vector, load_precipitated, list_cases, setup_from_params, build_case

include("analysis/analysis_types.jl")
export VolumeExcitationResult, ColumnExcitationResult, IeTopResult,
       load_volume_excitation, load_column_excitation, load_Ie_top
include("analysis/psd.jl")
include("analysis/emissions.jl")
include("analysis/fluxes.jl")
include("analysis/heating.jl")
export make_volume_excitation_file, make_column_excitation_file,
       make_Ie_top_file, make_current_file,
       make_heating_rate_file, make_psd_file

include("viz_interface.jl")

# Precompile selected functions
include("precompiles.jl")

end
