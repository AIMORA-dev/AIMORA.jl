module FaultLocationStudy

using SHA
using ..FaultDuty
using ..AIMORA: AbstractAIMORASolverBackend,
                SolverUnavailableResult,
                active_solver_backend,
                _solver_unavailable_result

export FAULT_LOCATION_CONTRACT_VERSION,
       FAULT_LOCATION_STANDARD_ID,
       LineSectionSpec,
       SingleEndedMeasurementSpec,
       DoubleEndedPMUMeasurementSpec,
       TravelingWaveMeasurementSpec,
       FeederSectionSpec,
       FeederSensorSpec,
       DistributionFeederFaultCase,
       FaultLocationCandidate,
       FaultLocationResult,
       FaultLocationSettings,
       validate_fault_location_request,
       fault_location_signature,
       run_single_ended_fault_location,
       run_double_ended_fault_location,
       run_traveling_wave_fault_location,
       run_distribution_fault_location

const FAULT_LOCATION_CONTRACT_VERSION = v"0.1.0"
const FAULT_LOCATION_STANDARD_ID = "IEEE Std C37.114-2014 Fault Location Methods"

"""
    LineSectionSpec

Homogeneous transmission or cable section with length `length_km`, per-km
positive/zero-sequence impedances `z1_ohm_per_km`, `z0_ohm_per_km`, shunt
admittance `y1_s_per_km`, and modal traveling-wave propagation velocity
`velocity_km_per_s` (with optional uncertainty `sigma_velocity_km_per_s`).
"""
struct LineSectionSpec
    id::String
    length_km::Float64
    z1_ohm_per_km::ComplexF64
    z0_ohm_per_km::ComplexF64
    y1_s_per_km::ComplexF64
    velocity_km_per_s::Float64
    sigma_velocity_km_per_s::Float64
    sigma_z_rel::Float64

    function LineSectionSpec(
        id::AbstractString;
        length_km::Real,
        z1_ohm_per_km::Number,
        z0_ohm_per_km::Number = 3.0 * z1_ohm_per_km,
        y1_s_per_km::Number = 0.0 + 0.0im,
        velocity_km_per_s::Real = 295_000.0,
        sigma_velocity_km_per_s::Real = 0.0,
        sigma_z_rel::Real = 0.0,
    )
        isempty(strip(id)) && throw(ArgumentError("section id must be non-empty"))
        L = Float64(length_km); v = Float64(velocity_km_per_s)
        sv = Float64(sigma_velocity_km_per_s); sz = Float64(sigma_z_rel)
        (isfinite(L) && L > 0.0) || throw(ArgumentError("length_km must be > 0"))
        (isfinite(v) && v > 0.0 && v <= 300_000.0) || throw(ArgumentError("velocity_km_per_s must be in (0, 300000]"))
        (isfinite(sv) && sv >= 0.0 && isfinite(sz) && sz >= 0.0) || throw(ArgumentError("uncertainties must be >= 0"))
        z1 = ComplexF64(z1_ohm_per_km); z0 = ComplexF64(z0_ohm_per_km); y1 = ComplexF64(y1_s_per_km)
        abs(z1) > 1e-12 || throw(ArgumentError("z1_ohm_per_km must be non-zero"))
        return new(String(id), L, z1, z0, y1, v, sv, sz)
    end
end

"""
    SingleEndedMeasurementSpec

Local-terminal phasor measurements for single-ended impedance fault location
(Simple Reactance, Takagi, Modified Takagi per IEEE C37.114-2014 §4.2).
Voltages in kV (line-to-neutral for SLG/3ph, or phase-to-phase for LL),
currents in kA.
"""
struct SingleEndedMeasurementSpec
    line::LineSectionSpec
    fault_type::Symbol
    v_fault_kv::ComplexF64
    i_fault_ka::ComplexF64
    i_prefault_ka::ComplexF64
    i0_fault_ka::ComplexF64
    remote_infeed_angle_rad::Float64
    sigma_v_rel::Float64
    sigma_i_rel::Float64
    sigma_angle_rad::Float64

    function SingleEndedMeasurementSpec(
        line::LineSectionSpec;
        fault_type::Symbol = :slg,
        v_fault_kv::Number,
        i_fault_ka::Number,
        i_prefault_ka::Number = 0.0 + 0.0im,
        i0_fault_ka::Number = 0.0 + 0.0im,
        remote_infeed_angle_rad::Real = 0.0,
        sigma_v_rel::Real = 0.005,
        sigma_i_rel::Real = 0.005,
        sigma_angle_rad::Real = 0.003,
    )
        fault_type in (:slg, :ll, :llg, :three_phase) ||
            throw(ArgumentError("fault_type must be :slg, :ll, :llg, or :three_phase"))
        sv = Float64(sigma_v_rel); si = Float64(sigma_i_rel); sa = Float64(sigma_angle_rad)
        (sv >= 0.0 && si >= 0.0 && sa >= 0.0) || throw(ArgumentError("sigmas must be >= 0"))
        return new(
            line, fault_type, ComplexF64(v_fault_kv), ComplexF64(i_fault_ka),
            ComplexF64(i_prefault_ka), ComplexF64(i0_fault_ka),
            Float64(remote_infeed_angle_rad), sv, si, sa,
        )
    end
end

"""
    DoubleEndedPMUMeasurementSpec

Two-terminal phasor measurements `(V_S, I_S)` and `(V_R, I_R)` (positive or
negative sequence, currents entering the line at each terminal) with frequency,
synchronized/unsynchronized mode, optional distributed long-line compensation,
and GPS/channel timing uncertainty `sigma_sync_s`.
"""
struct DoubleEndedPMUMeasurementSpec
    line::LineSectionSpec
    frequency_hz::Float64
    v_local_kv::ComplexF64
    i_local_ka::ComplexF64
    v_remote_kv::ComplexF64
    i_remote_ka::ComplexF64
    synchronized::Bool
    use_distributed_line::Bool
    sigma_v_rel::Float64
    sigma_i_rel::Float64
    sigma_sync_s::Float64

    function DoubleEndedPMUMeasurementSpec(
        line::LineSectionSpec;
        frequency_hz::Real = 60.0,
        v_local_kv::Number,
        i_local_ka::Number,
        v_remote_kv::Number,
        i_remote_ka::Number,
        synchronized::Bool = true,
        use_distributed_line::Bool = false,
        sigma_v_rel::Real = 0.002,
        sigma_i_rel::Real = 0.002,
        sigma_sync_s::Real = 1e-6,
    )
        f = Float64(frequency_hz)
        (isfinite(f) && f > 0.0) || throw(ArgumentError("frequency_hz must be > 0"))
        sv = Float64(sigma_v_rel); si = Float64(sigma_i_rel); st = Float64(sigma_sync_s)
        (sv >= 0.0 && si >= 0.0 && st >= 0.0) || throw(ArgumentError("sigmas must be >= 0"))
        return new(
            line, f, ComplexF64(v_local_kv), ComplexF64(i_local_ka),
            ComplexF64(v_remote_kv), ComplexF64(i_remote_ka),
            synchronized, use_distributed_line, sv, si, st,
        )
    end
end

"""
    TravelingWaveMeasurementSpec

Traveling-wave arrival-time measurement across one or more series
[`LineSectionSpec`](@ref) segments (supporting heterogeneous overhead+cable
lines!).
- `mode`: `:double_ended` (requires `t_local_s` and `t_remote_s`) or
  `:single_ended` (requires `t_local_s` and first fault reflection `t_reflection_s`).
- `channel_bias_s`: known communication/filter delay bias removed from `t_local_s - t_remote_s`.
- `sigma_t_local_s`, `sigma_t_remote_s`: arrival-timestamp + GPS jitter standard deviations (s).
"""
struct TravelingWaveMeasurementSpec
    sections::Vector{LineSectionSpec}
    mode::Symbol
    t_local_s::Float64
    t_remote_s::Float64
    t_reflection_s::Float64
    channel_bias_s::Float64
    sigma_t_local_s::Float64
    sigma_t_remote_s::Float64

    function TravelingWaveMeasurementSpec(
        sections::AbstractVector{LineSectionSpec};
        mode::Symbol = :double_ended,
        t_local_s::Real,
        t_remote_s::Real = 0.0,
        t_reflection_s::Real = 0.0,
        channel_bias_s::Real = 0.0,
        sigma_t_local_s::Real = 1e-6,
        sigma_t_remote_s::Real = 1e-6,
    )
        isempty(sections) && throw(ArgumentError("sections must be non-empty"))
        mode in (:double_ended, :single_ended) ||
            throw(ArgumentError("mode must be :double_ended or :single_ended"))
        tl = Float64(t_local_s); tr = Float64(t_remote_s); tref = Float64(t_reflection_s)
        sl = Float64(sigma_t_local_s); sr = Float64(sigma_t_remote_s)
        (sl >= 0.0 && sr >= 0.0) || throw(ArgumentError("timing uncertainties must be >= 0"))
        if mode == :single_ended && tref <= tl
            throw(ArgumentError("t_reflection_s must be strictly greater than t_local_s in :single_ended mode"))
        end
        return new(collect(LineSectionSpec, sections), mode, tl, tr, tref, Float64(channel_bias_s), sl, sr)
    end
end

"""
    FeederSectionSpec

Distribution-feeder line section in a radial/branched tree with upstream node
`from_bus`, downstream node `to_bus`, length `length_km`, sequence impedances
per km, optional lumped downstream load admittance `y_load_to_s` at `to_bus`,
and switch state `in_service` (modeling live topology dependence!).
"""
struct FeederSectionSpec
    id::String
    from_bus::String
    to_bus::String
    length_km::Float64
    z1_ohm_per_km::ComplexF64
    z0_ohm_per_km::ComplexF64
    y_load_to_s::ComplexF64
    in_service::Bool

    function FeederSectionSpec(
        id::AbstractString,
        from_bus::AbstractString,
        to_bus::AbstractString;
        length_km::Real,
        z1_ohm_per_km::Number,
        z0_ohm_per_km::Number = 3.0 * z1_ohm_per_km,
        y_load_to_s::Number = 0.0 + 0.0im,
        in_service::Bool = true,
    )
        isempty(strip(id)) && throw(ArgumentError("section id must be non-empty"))
        L = Float64(length_km)
        (isfinite(L) && L > 0.0) || throw(ArgumentError("length_km must be > 0"))
        return new(
            String(id), String(from_bus), String(to_bus), L,
            ComplexF64(z1_ohm_per_km), ComplexF64(z0_ohm_per_km),
            ComplexF64(y_load_to_s), in_service,
        )
    end
end

"""
    FeederSensorSpec

Field sensor used to disambiguate multiple equidistant lateral candidates:
- `kind == :fpi`: fault-passage indicator on `target_id` (section ID) with `fault_seen::Bool`
- `kind == :voltage_sag`: smart-meter / sensor at `target_id` (bus ID) measuring faulted-phase residual voltage magnitude `v_meas_kv` with uncertainty `sigma_v_kv`
"""
struct FeederSensorSpec
    id::String
    kind::Symbol
    target_id::String
    fault_seen::Bool
    v_meas_kv::Float64
    sigma_v_kv::Float64

    function FeederSensorSpec(
        id::AbstractString,
        kind::Symbol,
        target_id::AbstractString;
        fault_seen::Bool = false,
        v_meas_kv::Real = 0.0,
        sigma_v_kv::Real = 0.2,
    )
        kind in (:fpi, :voltage_sag) || throw(ArgumentError("sensor kind must be :fpi or :voltage_sag"))
        sv = Float64(sigma_v_kv)
        (isfinite(sv) && sv > 0.0) || throw(ArgumentError("sigma_v_kv must be > 0"))
        return new(String(id), kind, String(target_id), fault_seen, Float64(v_meas_kv), sv)
    end
end

"""
    DistributionFeederFaultCase

Multi-lateral distribution feeder fault-location problem with substation head
voltage/current measurements, live topology (`FeederSectionSpec.in_service`),
and optional FPI / smart-meter voltage-sag disambiguation sensors.
"""
struct DistributionFeederFaultCase
    name::String
    substation_bus::String
    sections::Vector{FeederSectionSpec}
    fault_type::Symbol
    v_sub_kv::ComplexF64
    i_sub_ka::ComplexF64
    i_sub_prefault_ka::ComplexF64
    i0_sub_ka::ComplexF64
    sensors::Vector{FeederSensorSpec}
    sigma_v_rel::Float64
    sigma_i_rel::Float64

    function DistributionFeederFaultCase(;
        name::AbstractString = "distribution_feeder_fl",
        substation_bus::AbstractString,
        sections::AbstractVector{FeederSectionSpec},
        fault_type::Symbol = :slg,
        v_sub_kv::Number,
        i_sub_ka::Number,
        i_sub_prefault_ka::Number = 0.0 + 0.0im,
        i0_sub_ka::Number = 0.0 + 0.0im,
        sensors::AbstractVector{FeederSensorSpec} = FeederSensorSpec[],
        sigma_v_rel::Real = 0.005,
        sigma_i_rel::Real = 0.005,
    )
        isempty(sections) && throw(ArgumentError("feeder must have at least one section"))
        fault_type in (:slg, :ll, :three_phase) || throw(ArgumentError("unsupported fault_type"))
        return new(
            String(name), String(substation_bus), collect(FeederSectionSpec, sections),
            fault_type, ComplexF64(v_sub_kv), ComplexF64(i_sub_ka),
            ComplexF64(i_sub_prefault_ka), ComplexF64(i0_sub_ka),
            collect(FeederSensorSpec, sensors), Float64(sigma_v_rel), Float64(sigma_i_rel),
        )
    end
end

struct FaultLocationSettings
    single_ended_method::Symbol
    ambiguity_score_margin::Float64

    function FaultLocationSettings(;
        single_ended_method::Symbol = :takagi,
        ambiguity_score_margin::Real = 2.0,
    )
        single_ended_method in (:simple_reactance, :takagi, :modified_takagi) ||
            throw(ArgumentError("single_ended_method must be :simple_reactance, :takagi, or :modified_takagi"))
        m = Float64(ambiguity_score_margin)
        (isfinite(m) && m > 0.0) || throw(ArgumentError("ambiguity_score_margin must be > 0"))
        return new(single_ended_method, m)
    end
end

"""
    FaultLocationCandidate

One candidate fault location along a line or distribution-feeder section with
distance from section start and substation head, estimated fault resistance,
1-sigma distance uncertainty, 95% confidence interval, and sensor consistency score.
"""
struct FaultLocationCandidate
    section_id::String
    from_bus::String
    to_bus::String
    distance_in_section_km::Float64
    distance_from_head_km::Float64
    distance_pu::Float64
    r_fault_est_ohm::Float64
    sigma_km::Float64
    ci95_low_km::Float64
    ci95_high_km::Float64
    sensor_score::Float64
    consistent_with_fpi::Bool
    path_sections::Vector{String}
end

"""
    FaultLocationResult

Typed fault-location result across single-ended impedance, double-ended PMU,
traveling-wave, and multi-lateral distribution-feeder methods.
"""
struct FaultLocationResult
    status::Symbol
    method::Symbol
    standard::StandardReference
    best_candidate::Union{Nothing, FaultLocationCandidate}
    candidates::Vector{FaultLocationCandidate}
    ambiguous::Bool
    distance_km::Float64
    distance_pu::Float64
    sigma_km::Float64
    ci95_low_km::Float64
    ci95_high_km::Float64
    r_fault_est_ohm::Float64
    estimated_sync_angle_deg::Float64
    input_signature::String
    diagnostics::Dict{String, Any}
end

function validate_fault_location_request(req)
    req isa Union{
        SingleEndedMeasurementSpec,
        DoubleEndedPMUMeasurementSpec,
        TravelingWaveMeasurementSpec,
        DistributionFeederFaultCase,
    } || throw(ArgumentError("unsupported fault location request type: $(typeof(req))"))
    return true
end

function fault_location_signature(req, settings::FaultLocationSettings = FaultLocationSettings())
    ctx = SHA.SHA2_256_CTX()
    SHA.update!(ctx, Vector{UInt8}(codeunits(string("aimora-fl-v1|", typeof(req), "|", req, "|", settings))))
    return bytes2hex(SHA.digest!(ctx))
end

_execute_single_ended_fl(::AbstractAIMORASolverBackend, ::SingleEndedMeasurementSpec, ::FaultLocationSettings) =
    _solver_unavailable_result(:run_single_ended_fault_location, :fault_location)
_execute_double_ended_fl(::AbstractAIMORASolverBackend, ::DoubleEndedPMUMeasurementSpec, ::FaultLocationSettings) =
    _solver_unavailable_result(:run_double_ended_fault_location, :fault_location)
_execute_traveling_wave_fl(::AbstractAIMORASolverBackend, ::TravelingWaveMeasurementSpec, ::FaultLocationSettings) =
    _solver_unavailable_result(:run_traveling_wave_fault_location, :fault_location)
_execute_distribution_fl(::AbstractAIMORASolverBackend, ::DistributionFeederFaultCase, ::FaultLocationSettings) =
    _solver_unavailable_result(:run_distribution_fault_location, :fault_location)

function run_single_ended_fault_location(
    spec::SingleEndedMeasurementSpec,
    settings::FaultLocationSettings = FaultLocationSettings(),
)
    validate_fault_location_request(spec)
    backend = active_solver_backend()
    backend === nothing && return _solver_unavailable_result(
        :run_single_ended_fault_location, :fault_location;
        message = "Fault location requires an activated AIMORA solver backend.",
    )
    return _execute_single_ended_fl(backend, spec, settings)
end

function run_double_ended_fault_location(
    spec::DoubleEndedPMUMeasurementSpec,
    settings::FaultLocationSettings = FaultLocationSettings(),
)
    validate_fault_location_request(spec)
    backend = active_solver_backend()
    backend === nothing && return _solver_unavailable_result(
        :run_double_ended_fault_location, :fault_location;
        message = "Fault location requires an activated AIMORA solver backend.",
    )
    return _execute_double_ended_fl(backend, spec, settings)
end

function run_traveling_wave_fault_location(
    spec::TravelingWaveMeasurementSpec,
    settings::FaultLocationSettings = FaultLocationSettings(),
)
    validate_fault_location_request(spec)
    backend = active_solver_backend()
    backend === nothing && return _solver_unavailable_result(
        :run_traveling_wave_fault_location, :fault_location;
        message = "Fault location requires an activated AIMORA solver backend.",
    )
    return _execute_traveling_wave_fl(backend, spec, settings)
end

function run_distribution_fault_location(
    case::DistributionFeederFaultCase,
    settings::FaultLocationSettings = FaultLocationSettings(),
)
    validate_fault_location_request(case)
    backend = active_solver_backend()
    backend === nothing && return _solver_unavailable_result(
        :run_distribution_fault_location, :fault_location;
        message = "Fault location requires an activated AIMORA solver backend.",
    )
    return _execute_distribution_fl(backend, case, settings)
end

end
