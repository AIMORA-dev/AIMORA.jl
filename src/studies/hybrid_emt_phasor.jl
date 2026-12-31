module HybridEMTPhasorStudy

using SHA
using ..AIMORA: SolverUnavailableResult, active_solver_backend, _solver_unavailable_result
using ..FaultDuty

export HYBRID_EMT_PHASOR_CONTRACT_VERSION,
       HYBRID_EMT_PHASOR_STANDARD_ID,
       PhasorMachineSpec,
       PhasorBranchSpec,
       EMTBranchSpec,
       EMTLoadSpec,
       HybridEventSpec,
       HybridEMTPhasorCase,
       HybridEMTPhasorSettings,
       HybridPortTrace,
       HybridMachineTrace,
       HybridCheckpoint,
       HybridEMTPhasorResult,
       hybrid_case_signature,
       validate_hybrid_result,
       run_hybrid_emt_phasor,
       resume_hybrid_emt_phasor

const HYBRID_EMT_PHASOR_CONTRACT_VERSION = v"0.1.0"
const HYBRID_EMT_PHASOR_STANDARD_ID = "AIMORA Hybrid EMT-Phasor Multirate Co-Simulation Contract v1"

"""
    PhasorMachineSpec

Synchronous generator in the Phasor-DAE external region (classical electromechanical
swing model `E' ∠ delta` behind `r_a + j*x_d'` connected to `bus_id`).
"""
struct PhasorMachineSpec
    id::String
    bus_id::String
    h_s::Float64
    d_pu::Float64
    r_a_pu::Float64
    x_dp_pu::Float64
    e_prime_pu::Float64
    delta0_rad::Float64
    omega0_pu::Float64
    p_mech_pu::Float64

    function PhasorMachineSpec(
        id::AbstractString,
        bus_id::AbstractString;
        h_s::Real = 4.0,
        d_pu::Real = 2.0,
        r_a_pu::Real = 0.0,
        x_dp_pu::Real = 0.25,
        e_prime_pu::Real = 1.05,
        delta0_rad::Real = 0.0,
        omega0_pu::Real = 1.0,
        p_mech_pu::Real = 0.5,
    )
        isempty(strip(id)) && throw(ArgumentError("machine id must be non-empty"))
        h_s > 0 && x_dp_pu > 0 && e_prime_pu > 0 || throw(ArgumentError("invalid machine parameters on $id"))
        return new(
            String(id), String(bus_id), Float64(h_s), Float64(d_pu),
            Float64(r_a_pu), Float64(x_dp_pu), Float64(e_prime_pu),
            Float64(delta0_rad), Float64(omega0_pu), Float64(p_mech_pu),
        )
    end
end

struct PhasorBranchSpec
    id::String
    from_bus::String
    to_bus::String
    r_pu::Float64
    x_pu::Float64

    function PhasorBranchSpec(id::AbstractString, from_bus::AbstractString, to_bus::AbstractString; r_pu::Real = 0.01, x_pu::Real = 0.10)
        isempty(strip(id)) && throw(ArgumentError("branch id must be non-empty"))
        r_pu >= 0 && x_pu > 0 || throw(ArgumentError("phasor branch requires r_pu >= 0 and x_pu > 0"))
        return new(String(id), String(from_bus), String(to_bus), Float64(r_pu), Float64(x_pu))
    end
end

"""
    EMTBranchSpec

Three-phase balanced RL series branch in the detailed instantaneous EMT region
connecting `from_bus` and `to_bus` (per-unit at `frequency_hz`, converted
internally to exact physical `L = x_pu / (2*pi*f)` for Dommel trapezoidal integration).
"""
struct EMTBranchSpec
    id::String
    from_bus::String
    to_bus::String
    r_pu::Float64
    x_pu::Float64

    function EMTBranchSpec(id::AbstractString, from_bus::AbstractString, to_bus::AbstractString; r_pu::Real = 0.01, x_pu::Real = 0.10)
        isempty(strip(id)) && throw(ArgumentError("EMT branch id must be non-empty"))
        r_pu >= 0 && x_pu > 0 || throw(ArgumentError("EMT branch requires r_pu >= 0 and x_pu > 0"))
        return new(String(id), String(from_bus), String(to_bus), Float64(r_pu), Float64(x_pu))
    end
end

"""
    EMTLoadSpec

Three-phase shunt RL or resistive load in the EMT region (`r_pu`, optional `x_pu`
parallel or series resistance `r_load_pu` and parallel inductance `x_load_pu`).
"""
struct EMTLoadSpec
    id::String
    bus_id::String
    r_shunt_pu::Float64
    x_shunt_pu::Float64

    function EMTLoadSpec(id::AbstractString, bus_id::AbstractString; r_shunt_pu::Real = 2.0, x_shunt_pu::Real = Inf)
        r_shunt_pu > 0 && (x_shunt_pu > 0 || isinf(x_shunt_pu)) || throw(ArgumentError("invalid EMT load impedance"))
        return new(String(id), String(bus_id), Float64(r_shunt_pu), Float64(x_shunt_pu))
    end
end

"""
    HybridEventSpec

Timed disturbance in either the EMT region (`:emt_3ph_fault`, `:emt_slg_fault`,
`:emt_fault_clear`, `:emt_load_step`) or Phasor region (`:phasor_pmech_step`),
synchronized strictly on the macro/micro event calendar.
"""
struct HybridEventSpec
    id::String
    time_s::Float64
    kind::Symbol
    target_id::String
    value::Float64

    function HybridEventSpec(id::AbstractString, time_s::Real, kind::Symbol, target_id::AbstractString; value::Real = 0.01)
        time_s >= 0 && isfinite(time_s) || throw(ArgumentError("event time_s must be finite and >= 0"))
        kind in (:emt_3ph_fault, :emt_slg_fault, :emt_fault_clear, :emt_load_step, :phasor_pmech_step) ||
            throw(ArgumentError("unsupported hybrid event kind: $kind"))
        return new(String(id), Float64(time_s), kind, String(target_id), Float64(value))
    end
end

struct HybridEMTPhasorCase
    name::String
    frequency_hz::Float64
    base_mva::Float64
    phasor_buses::Vector{String}
    emt_buses::Vector{String}
    boundary_bus::String
    phasor_machines::Vector{PhasorMachineSpec}
    phasor_branches::Vector{PhasorBranchSpec}
    emt_branches::Vector{EMTBranchSpec}
    emt_loads::Vector{EMTLoadSpec}
    events::Vector{HybridEventSpec}

    function HybridEMTPhasorCase(;
        name::AbstractString = "hybrid_emt_phasor",
        frequency_hz::Real = 60.0,
        base_mva::Real = 100.0,
        phasor_buses::AbstractVector{<:AbstractString},
        emt_buses::AbstractVector{<:AbstractString},
        boundary_bus::AbstractString,
        phasor_machines::AbstractVector{PhasorMachineSpec},
        phasor_branches::AbstractVector{PhasorBranchSpec} = PhasorBranchSpec[],
        emt_branches::AbstractVector{EMTBranchSpec} = EMTBranchSpec[],
        emt_loads::AbstractVector{EMTLoadSpec} = EMTLoadSpec[],
        events::AbstractVector{HybridEventSpec} = HybridEventSpec[],
    )
        frequency_hz > 0 && base_mva > 0 || throw(ArgumentError("frequency_hz and base_mva must be positive"))
        pb = String[String(b) for b in phasor_buses]
        eb = String[String(b) for b in emt_buses]
        bb = String(boundary_bus)
        (bb in pb && bb in eb) || throw(ArgumentError("boundary_bus $bb must belong to both phasor_buses and emt_buses"))
        isempty(phasor_machines) && throw(ArgumentError("at least one phasor machine is required"))
        return new(
            String(name), Float64(frequency_hz), Float64(base_mva),
            pb, eb, bb,
            PhasorMachineSpec[m for m in phasor_machines],
            PhasorBranchSpec[b for b in phasor_branches],
            EMTBranchSpec[b for b in emt_branches],
            EMTLoadSpec[l for l in emt_loads],
            HybridEventSpec[e for e in events],
        )
    end
end

struct HybridEMTPhasorSettings
    t_end_s::Float64
    dt_macro_s::Float64
    substeps_per_macro::Int
    coupling_mode::Symbol
    extractor_mode::Symbol
    max_wr_iterations::Int
    interface_tol_pu::Float64
    max_allowed_interface_residual_pu::Float64
    fail_on_interface_exceedance::Bool

    function HybridEMTPhasorSettings(;
        t_end_s::Real = 0.20,
        dt_macro_s::Real = 0.002,
        substeps_per_macro::Integer = 20,
        coupling_mode::Symbol = :iterative_waveform_relaxation,
        extractor_mode::Symbol = :clarke_park,
        max_wr_iterations::Integer = 8,
        interface_tol_pu::Real = 1e-8,
        max_allowed_interface_residual_pu::Real = 1.0,
        fail_on_interface_exceedance::Bool = false,
    )
        t_end_s > 0 && dt_macro_s > 0 && substeps_per_macro >= 1 ||
            throw(ArgumentError("t_end_s, dt_macro_s must be positive and substeps_per_macro >= 1"))
        coupling_mode in (:serial_explicit, :iterative_waveform_relaxation) ||
            throw(ArgumentError("coupling_mode must be :serial_explicit or :iterative_waveform_relaxation"))
        extractor_mode in (:clarke_park, :dft_one_cycle) ||
            throw(ArgumentError("extractor_mode must be :clarke_park or :dft_one_cycle"))
        return new(
            Float64(t_end_s), Float64(dt_macro_s), Int(substeps_per_macro),
            coupling_mode, extractor_mode, Int(max_wr_iterations),
            Float64(interface_tol_pu), Float64(max_allowed_interface_residual_pu),
            fail_on_interface_exceedance,
        )
    end
end

struct HybridPortTrace
    times_macro_s::Vector{Float64}
    v_phasor_pu::Vector{ComplexF64}
    i_phasor_pu::Vector{ComplexF64}
    v_emt_pos_seq_pu::Vector{ComplexF64}
    i_emt_pos_seq_pu::Vector{ComplexF64}
    p_phasor_pu::Vector{Float64}
    p_emt_pu::Vector{Float64}
    q_phasor_pu::Vector{Float64}
    q_emt_pu::Vector{Float64}
    interface_power_residual_pu::Vector{Float64}
    times_micro_s::Vector{Float64}
    v_abc_boundary_pu::Matrix{Float64}
    i_abc_boundary_pu::Matrix{Float64}
end

struct HybridMachineTrace
    machine_id::String
    delta_rad::Vector{Float64}
    omega_pu::Vector{Float64}
    p_elec_pu::Vector{Float64}
end

"""
    HybridCheckpoint

Complete portable quiescent-boundary checkpoint of both Phasor-DAE and EMT
subsystems (including trapezoidal companion histories, active fault conductances,
and sliding DFT buffer) supporting atomic rollback and bit-for-bit cold restart.
"""
struct HybridCheckpoint
    step_index::Int
    time_s::Float64
    delta_rad::Vector{Float64}
    omega_pu::Vector{Float64}
    p_mech_pu::Vector{Float64}
    v_phasor_pu::Vector{ComplexF64}
    i_port_phasor_pu::ComplexF64
    emt_v_abc::Matrix{Float64}
    emt_i_br_abc::Matrix{Float64}
    emt_i_th_abc::Vector{Float64}
    emt_fault_g_abc::Matrix{Float64}
    emt_load_scale::Vector{Float64}
    dft_i_hist_abc::Matrix{Float64}
    dft_v_hist_abc::Matrix{Float64}
    dft_cursor::Int
    signature_sha256::String
end

struct HybridEMTPhasorResult
    status::Symbol
    converged::Bool
    standard::StandardReference
    port_trace::HybridPortTrace
    machine_traces::Vector{HybridMachineTrace}
    max_interface_power_residual_pu::Float64
    mean_wr_iterations::Float64
    rolled_back_steps::Int
    final_checkpoint::HybridCheckpoint
    input_signature::String
    warnings::Vector{String}
    diagnostics::Dict{String, Any}
end

function validate_hybrid_result(res::HybridEMTPhasorResult)
    isempty(res.input_signature) && throw(ArgumentError("input_signature must be non-empty"))
    isempty(res.final_checkpoint.signature_sha256) && throw(ArgumentError("checkpoint signature must be non-empty"))
    all(isfinite, res.port_trace.interface_power_residual_pu) ||
        throw(ArgumentError("non-finite interface power residual"))
    return true
end

function hybrid_case_signature(
    case::HybridEMTPhasorCase,
    settings::HybridEMTPhasorSettings = HybridEMTPhasorSettings(),
)
    parts = String[
        "aimora-hybrid-emt-phasor-v1",
        case.name,
        "$(case.frequency_hz):$(case.base_mva):$(case.boundary_bus)",
        "$(settings.t_end_s):$(settings.dt_macro_s):$(settings.substeps_per_macro):$(settings.coupling_mode):$(settings.extractor_mode)",
    ]
    for m in case.phasor_machines; push!(parts, repr(m)); end
    for b in case.phasor_branches; push!(parts, repr(b)); end
    for b in case.emt_branches; push!(parts, repr(b)); end
    for l in case.emt_loads; push!(parts, repr(l)); end
    for e in case.events; push!(parts, repr(e)); end
    return bytes2hex(sha256(join(parts, "\n")))
end

function _execute_hybrid_emt_phasor end
function _execute_resume_hybrid_emt_phasor end

function run_hybrid_emt_phasor(
    case::HybridEMTPhasorCase;
    settings::HybridEMTPhasorSettings = HybridEMTPhasorSettings(),
    backend = active_solver_backend(),
)
    backend === nothing && return _solver_unavailable_result(
        :run_hybrid_emt_phasor, :hybrid_emt_phasor;
        message = "Hybrid EMT-Phasor co-simulation requires an activated AIMORA solver backend.",
    )
    return _execute_hybrid_emt_phasor(backend, case, settings)
end

function resume_hybrid_emt_phasor(
    case::HybridEMTPhasorCase,
    checkpoint::HybridCheckpoint;
    settings::HybridEMTPhasorSettings = HybridEMTPhasorSettings(),
    backend = active_solver_backend(),
)
    backend === nothing && return _solver_unavailable_result(
        :resume_hybrid_emt_phasor, :hybrid_emt_phasor;
        message = "Resuming Hybrid EMT-Phasor co-simulation requires an activated AIMORA solver backend.",
    )
    return _execute_resume_hybrid_emt_phasor(backend, case, checkpoint, settings)
end

end
