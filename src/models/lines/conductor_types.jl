struct LineFrequencyPoint
    frequency_hz::Float64
    characteristic_impedance::ComplexF64
    propagation_constant::ComplexF64
    propagation_factor::ComplexF64
end
struct CableGeometryConductor
    radius_m::Float64
    horizontal_position_m::Float64
    depth_m::Float64
    resistivity_ohm_m::Float64
    relative_permittivity::Float64
    relative_permeability::Float64
end

struct CableGeometryConstants
    conductors::Vector{CableGeometryConductor}
    phase_conductor_counts::Vector{Int}
    grounded_conductor_count::Int
    radius_m::Vector{Float64}
    horizontal_position_m::Vector{Float64}
    depth_m::Vector{Float64}
    direct_distance_m::Matrix{Float64}
    image_distance_m::Matrix{Float64}
    angle_rad::Matrix{Float64}
    potential_log_matrix::Matrix{Float64}
    resistivity_ohm_m::Vector{Float64}
    conductivity_s_per_m::Vector{Float64}
    relative_permittivity::Vector{Float64}
    permittivity_f_per_m::Vector{Float64}
    relative_permeability::Vector{Float64}
    permeability_h_per_m::Vector{Float64}
    conductor_count::Int
    phase_count::Int
end

struct CableElectrostaticAdmittance
    frequency_hz::Float64
    angular_frequency_rad_s::Float64
    relative_permittivity::Float64
    potential_coefficient_matrix::Matrix{Float64}
    capacitance_matrix_f_per_m::Matrix{Float64}
    shunt_admittance_matrix_s_per_m::Matrix{ComplexF64}
    conductor_count::Int
    phase_count::Int
end

struct CablePhaseElectrostaticAdmittance
    frequency_hz::Float64
    angular_frequency_rad_s::Float64
    relative_permittivity::Float64
    conductor_to_phase_matrix::Matrix{Float64}
    phase_capacitance_matrix_f_per_m::Matrix{Float64}
    phase_shunt_admittance_matrix_s_per_m::Matrix{ComplexF64}
    conductor_admittance::CableElectrostaticAdmittance
    conductor_count::Int
    phase_count::Int
end

struct CableConductorSeriesImpedance
    frequency_hz::Float64
    angular_frequency_rad_s::Float64
    conductor_external_impedance_matrix_ohm_per_m::Matrix{ComplexF64}
    conductor_internal_impedance_ohm_per_m::Vector{ComplexF64}
    conductor_skin_effect_delta_impedance_ohm_per_m::Vector{ComplexF64}
    conductor_earth_return_impedance_matrix_ohm_per_m::Matrix{ComplexF64}
    conductor_series_impedance_matrix_ohm_per_m::Matrix{ComplexF64}
    active_conductor_series_impedance_matrix_ohm_per_m::Matrix{ComplexF64}
    conductor_to_phase_average_matrix::Matrix{Float64}
    phase_series_impedance_unreduced_matrix_ohm_per_m::Matrix{ComplexF64}
    phase_series_impedance_matrix_ohm_per_m::Matrix{ComplexF64}
    bounded_skin_effect_executed::Bool
    skin_effect_internal_impedance_executed::Bool
    bounded_earth_return_executed::Bool
    earth_return_impedance_executed::Bool
    grounded_conductor_reduction_executed::Bool
    earth_resistivity_ohm_m::Float64
    grounded_conductor_count::Int
    conductor_count::Int
    phase_count::Int
end
