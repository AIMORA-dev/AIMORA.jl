module Lines
import ..LineParameters: LineFrequencyPoint,
    CableGeometryConductor,
    CableGeometryConstants,
    CableElectrostaticAdmittance,
    CablePhaseElectrostaticAdmittance,
    CableConductorSeriesImpedance,
    LINE_VACUUM_PERMITTIVITY_F_PER_M,
    LINE_VACUUM_PERMEABILITY_H_PER_M,
    LINE_SKIN_EFFECT_I_APPROX_LIMIT,
    LINE_SKIN_EFFECT_K_APPROX_LIMIT,
    LINE_SKIN_EFFECT_EXPONENT_LIMIT,
    LINE_SKIN_EFFECT_DEFAULT_EPSILN,
    LINE_EARTH_RETURN_EULER_SCALE,
    LINE_EARTH_RETURN_SERIES_LIMIT,
    LINE_EARTH_RETURN_SERIES_TERMS,
    LINE_EARTH_RETURN_SERIES_CONVERGENCE,
    CABLE_FREQUENCY_SCAN_LOG_DECADE,
    CABLE_FREQUENCY_SCAN_DISTANCE_RECORD_SCALE,
    CABLE_PIPE_INFINITY,
    LINE_DEFAULT_LIGHT_SPEED_M_PER_S,
    _checked_line_positive,
    _checked_line_nonnegative,
    _checked_cable_phase_counts,
    cable_geometry_constants,
    _checked_cable_electrostatic_permittivity,
    cable_geometry_electrostatic_admittance,
    _cable_phase_conductor_matrix,
    _cable_phase_average_matrix,
    _line_skin_effect_bessel_i0_i1_k0_k1,
    cable_skin_effect_internal_impedance,
    cable_bounded_skin_effect_internal_impedance,
    _line_homogeneous_earth_return_terms,
    cable_homogeneous_earth_return_impedance,
    cable_homogeneous_earth_return_impedance_matrix,
    cable_bounded_earth_return_impedance_matrix,
    _checked_optional_cable_earth_resistivity,
    _checked_cable_earth_return_model,
    _cable_skin_effect_diffusion_factor_value,
    _cable_skin_effect_diffusion_factor_pair,
    _cable_active_conductor_count,
    _cable_grounded_reduced_series_impedance,
    cable_phase_electrostatic_admittance,
    cable_phase_series_impedance,
    line_characteristic_impedance,
    line_propagation_constant,
    frequency_dependent_line_point,
    LINE_MILE_LENGTH_M,
    LINE_FOOT_LENGTH_M,
    LINE_INCH_LENGTH_M,
    OverheadLineConductor,
    OverheadLineSequenceConstants,
    OverheadLineConstants,
    _overhead_line_phase_count,
    _overhead_line_geometry_checks,
    _overhead_line_potential_coefficients,
    _overhead_line_internal_impedance,
    _overhead_line_effective_radius,
    _overhead_line_physical_impedance,
    _overhead_line_phase_matrices,
    _overhead_line_sequence_transform,
    _overhead_line_sequence_matrices,
    _overhead_line_sequence_row,
    _overhead_line_sequence_constants,
    overhead_line_constants,
    _clearance,
    overhead_primitive,
    cable_primitive,
    modified_carson
export OverheadLineConductor, OverheadLineSequenceConstants, OverheadLineConstants, overhead_line_constants
include(joinpath(@__DIR__, "lines", "modal_state_and_history.jl"))
include(joinpath(@__DIR__, "lines", "cascaded_pi.jl"))
include(joinpath(@__DIR__, "lines", "sampled_frequency_line.jl"))
include(joinpath(@__DIR__, "lines", "frequency_fit_models.jl"))
include(joinpath(@__DIR__, "lines", "complex_modal_bergeron.jl"))
include(joinpath(@__DIR__, "lines", "frequency_runtime.jl"))
include(joinpath(@__DIR__, "lines", "coupled_phase_domain_runtime.jl"))
include(joinpath(@__DIR__, "lines", "semlyen_frequency_dependent_line.jl"))
include(joinpath(@__DIR__, "lines", "cable_geometry.jl"))
include(joinpath(@__DIR__, "lines", "cable_impedance.jl"))
include(joinpath(@__DIR__, "lines", "nested_cable_matrices.jl"))
include(joinpath(@__DIR__, "lines", "wideband_parameters.jl"))

end
