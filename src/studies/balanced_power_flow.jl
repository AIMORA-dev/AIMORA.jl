module BalancedPowerFlow

using ..StudyCore
import ..AIMORA
using SHA: sha256

export BALANCED_PF_CONTRACT_VERSION,
       BALANCED_POWER_FLOW_STUDY,
       BalancedPFDiagnostic,
       BalancedBus,
       BalancedGenerator,
       BalancedLoad,
       BalancedShunt,
       BalancedBranch,
       BalancedPowerFlowSettings,
       BalancedPowerFlowCase,
       BalancedBusResult,
       BalancedGeneratorResult,
       BalancedBranchResult,
       BalancedIslandSummary,
       BalancedOperatingPointResult,
       cable_branch_from_si,
       transformer_branch_from_si,
       validate_balanced_case,
       balanced_case_signature,
       intact,
       current_result,
       run_balanced_power_flow

const BALANCED_PF_CONTRACT_VERSION = v"1.0.0"

const BALANCED_POWER_FLOW_STUDY = StudyDescriptor(
    :balanced_power_flow,
    "AC balanced positive-sequence power flow",
    :static,
    :implemented,
    "src/studies/balanced_power_flow.jl",
)

"""Structured diagnostic produced during balanced power-flow validation or execution."""
struct BalancedPFDiagnostic
    code::Symbol
    entity_id::String
    message::String
end

Base.:(==)(a::BalancedPFDiagnostic, b::BalancedPFDiagnostic) =
    a.code == b.code && a.entity_id == b.entity_id && a.message == b.message

"""
    BalancedBus(; id, nominal_kv, bus_type=:pq, v_init_pu=1.0, angle_init_deg=0.0,
                  v_min_pu=0.90, v_max_pu=1.10)

Positive-sequence AC bus with line-to-line RMS nominal voltage `nominal_kv > 0`.
`bus_type` must be `:slack`, `:pv`, or `:pq`.
"""
struct BalancedBus
    id::String
    nominal_kv::Float64
    bus_type::Symbol
    v_init_pu::Float64
    angle_init_deg::Float64
    v_min_pu::Float64
    v_max_pu::Float64
end

function BalancedBus(;
    id::AbstractString,
    nominal_kv::Real,
    bus_type::Symbol = :pq,
    v_init_pu::Real = 1.0,
    angle_init_deg::Real = 0.0,
    v_min_pu::Real = 0.90,
    v_max_pu::Real = 1.10,
)
    return BalancedBus(
        String(id),
        Float64(nominal_kv),
        bus_type,
        Float64(v_init_pu),
        Float64(angle_init_deg),
        Float64(v_min_pu),
        Float64(v_max_pu),
    )
end

"""
    BalancedGenerator(; id, bus, p_mw=0.0, q_mvar=0.0, v_setpoint_pu=1.0,
                        q_min_mvar=-Inf, q_max_mvar=Inf, p_min_mw=-Inf, p_max_mw=Inf,
                        slack_weight=0.0, in_service=true)

Positive-sequence generator or grid-infeed asset attached to `bus`.
Positive `p_mw` and `q_mvar` inject active and inductive reactive power into `bus`.
"""
struct BalancedGenerator
    id::String
    bus::String
    p_mw::Float64
    q_mvar::Float64
    v_setpoint_pu::Float64
    q_min_mvar::Float64
    q_max_mvar::Float64
    p_min_mw::Float64
    p_max_mw::Float64
    slack_weight::Float64
    in_service::Bool
end

function BalancedGenerator(;
    id::AbstractString,
    bus::AbstractString,
    p_mw::Real = 0.0,
    q_mvar::Real = 0.0,
    v_setpoint_pu::Real = 1.0,
    q_min_mvar::Real = -Inf,
    q_max_mvar::Real = Inf,
    p_min_mw::Real = -Inf,
    p_max_mw::Real = Inf,
    slack_weight::Real = 0.0,
    in_service::Bool = true,
)
    return BalancedGenerator(
        String(id),
        String(bus),
        Float64(p_mw),
        Float64(q_mvar),
        Float64(v_setpoint_pu),
        Float64(q_min_mvar),
        Float64(q_max_mvar),
        Float64(p_min_mw),
        Float64(p_max_mw),
        Float64(slack_weight),
        Bool(in_service),
    )
end

"""
    BalancedLoad(; id, bus, p_mw=0.0, q_mvar=0.0,
                   zip_z_p=0.0, zip_i_p=0.0, zip_p_p=1.0,
                   zip_z_q=0.0, zip_i_q=0.0, zip_p_q=1.0, in_service=true)

Three-phase balanced ZIP load at `bus` in total three-phase MW and Mvar.
Positive `p_mw` consumes active power; positive `q_mvar` is inductive demand.
At bus voltage magnitude `V` (pu), effective demand is:
    P(V) = p_mw * (zip_z_p * V^2 + zip_i_p * V + zip_p_p)
    Q(V) = q_mvar * (zip_z_q * V^2 + zip_i_q * V + zip_p_q)
"""
struct BalancedLoad
    id::String
    bus::String
    p_mw::Float64
    q_mvar::Float64
    zip_z_p::Float64
    zip_i_p::Float64
    zip_p_p::Float64
    zip_z_q::Float64
    zip_i_q::Float64
    zip_p_q::Float64
    in_service::Bool
end

function BalancedLoad(;
    id::AbstractString,
    bus::AbstractString,
    p_mw::Real = 0.0,
    q_mvar::Real = 0.0,
    zip_z_p::Real = 0.0,
    zip_i_p::Real = 0.0,
    zip_p_p::Real = 1.0,
    zip_z_q::Real = 0.0,
    zip_i_q::Real = 0.0,
    zip_p_q::Real = 1.0,
    in_service::Bool = true,
)
    return BalancedLoad(
        String(id),
        String(bus),
        Float64(p_mw),
        Float64(q_mvar),
        Float64(zip_z_p),
        Float64(zip_i_p),
        Float64(zip_p_p),
        Float64(zip_z_q),
        Float64(zip_i_q),
        Float64(zip_p_q),
        Bool(in_service),
    )
end

"""
    BalancedShunt(; id, bus, g_mw=0.0, b_mvar=0.0, in_service=true)

Fixed bus shunt admittance at `|V| = 1.0 pu` (MATPOWER `GS`/`BS` convention):
`g_mw > 0` consumes active power (`G_pu * V^2`), `b_mvar > 0` is capacitive
(injects reactive power `B_pu * V^2`, contributing `+j B_pu` to `Y_bus[i, i]`).
"""
struct BalancedShunt
    id::String
    bus::String
    g_mw::Float64
    b_mvar::Float64
    in_service::Bool
end

function BalancedShunt(;
    id::AbstractString,
    bus::AbstractString,
    g_mw::Real = 0.0,
    b_mvar::Real = 0.0,
    in_service::Bool = true,
)
    return BalancedShunt(
        String(id),
        String(bus),
        Float64(g_mw),
        Float64(b_mvar),
        Bool(in_service),
    )
end

"""
    BalancedBranch(; id, from_bus, to_bus, r_pu=0.0, x_pu=0.0, b_ch_pu=0.0,
                     tap_ratio=1.0, shift_deg=0.0, g_m_pu=0.0, b_m_pu=0.0,
                     kind=:line, rating_mva=nothing, rating_a=nothing, closed=true)

Positive-sequence two-port branch (`:line`, `:cable`, `:transformer`, or `:breaker`).
Uses the standard complex off-nominal tap model `a = tap_ratio * exp(j * deg2rad(shift_deg))`
on the `from_bus` side (matching MATPOWER/IEEE conventions):
    Y_ff = (y_s + j*b_ch/2) / tap_ratio^2 + (g_m + j*b_m)
    Y_ft = -y_s / conj(a),   Y_tf = -y_s / a,   Y_tt = y_s + j*b_ch/2
For `:breaker` with `r_pu == 0 && x_pu == 0`, the solver contracts closed breakers
into exact zero-impedance supernodes and recovers exact complex terminal currents via KCL.
"""
struct BalancedBranch
    id::String
    from_bus::String
    to_bus::String
    r_pu::Float64
    x_pu::Float64
    b_ch_pu::Float64
    tap_ratio::Float64
    shift_deg::Float64
    g_m_pu::Float64
    b_m_pu::Float64
    kind::Symbol
    rating_mva::Union{Nothing,Float64}
    rating_a::Union{Nothing,Float64}
    closed::Bool
end

function BalancedBranch(;
    id::AbstractString,
    from_bus::AbstractString,
    to_bus::AbstractString,
    r_pu::Real = 0.0,
    x_pu::Real = 0.0,
    b_ch_pu::Real = 0.0,
    tap_ratio::Real = 1.0,
    shift_deg::Real = 0.0,
    g_m_pu::Real = 0.0,
    b_m_pu::Real = 0.0,
    kind::Symbol = :line,
    rating_mva::Union{Nothing,Real} = nothing,
    rating_a::Union{Nothing,Real} = nothing,
    closed::Bool = true,
)
    return BalancedBranch(
        String(id),
        String(from_bus),
        String(to_bus),
        Float64(r_pu),
        Float64(x_pu),
        Float64(b_ch_pu),
        Float64(tap_ratio),
        Float64(shift_deg),
        Float64(g_m_pu),
        Float64(b_m_pu),
        kind,
        rating_mva === nothing ? nothing : Float64(rating_mva),
        rating_a === nothing ? nothing : Float64(rating_a),
        Bool(closed),
    )
end

"""
    cable_branch_from_si(; id, from_bus, to_bus, nominal_kv, base_mva, length_km,
                           r_ohm_km, x_ohm_km, c_nf_km=0.0, frequency_hz=50.0,
                           circuits=1, ampacity_a=nothing, closed=true)

Construct a positive-sequence `:cable` `BalancedBranch` from physical SI parameters,
matching the exact per-unit conversion of AIMORA's balanced radial feeder model.
"""
function cable_branch_from_si(;
    id::AbstractString,
    from_bus::AbstractString,
    to_bus::AbstractString,
    nominal_kv::Real,
    base_mva::Real,
    length_km::Real,
    r_ohm_km::Real,
    x_ohm_km::Real,
    c_nf_km::Real = 0.0,
    frequency_hz::Real = 50.0,
    circuits::Integer = 1,
    ampacity_a::Union{Nothing,Real} = nothing,
    closed::Bool = true,
)
    z_base = (Float64(nominal_kv)^2) / Float64(base_mva)
    r_pu = (Float64(r_ohm_km) * Float64(length_km) / Int(circuits)) / z_base
    x_pu = (Float64(x_ohm_km) * Float64(length_km) / Int(circuits)) / z_base
    b_ch_s = 2.0 * pi * Float64(frequency_hz) * Float64(c_nf_km) * 1.0e-9 * Float64(length_km) * Int(circuits)
    b_ch_pu = b_ch_s * z_base
    total_amp = ampacity_a === nothing ? nothing : Float64(ampacity_a) * Int(circuits)
    return BalancedBranch(
        id = id,
        from_bus = from_bus,
        to_bus = to_bus,
        r_pu = r_pu,
        x_pu = x_pu,
        b_ch_pu = b_ch_pu,
        kind = :cable,
        rating_a = total_amp,
        closed = closed,
    )
end

"""
    transformer_branch_from_si(; id, from_bus, to_bus, base_mva, rating_mva,
                                 test_mva=rating_mva, uk_ratio, loss_kw=0.0,
                                 tap_ratio=1.0, shift_deg=0.0, closed=true)

Construct a positive-sequence two-winding `:transformer` `BalancedBranch` from
short-circuit impedance `uk_ratio` (fraction, e.g., `0.06` for 6%) and load loss
`loss_kw` at `test_mva`, matching AIMORA's balanced radial feeder transformer model.
"""
function transformer_branch_from_si(;
    id::AbstractString,
    from_bus::AbstractString,
    to_bus::AbstractString,
    base_mva::Real,
    rating_mva::Real,
    test_mva::Real = rating_mva,
    uk_ratio::Real,
    loss_kw::Real = 0.0,
    tap_ratio::Real = 1.0,
    shift_deg::Real = 0.0,
    closed::Bool = true,
)
    r_test = Float64(loss_kw) / (1000.0 * Float64(test_mva))
    uk = Float64(uk_ratio)
    uk > r_test || throw(ArgumentError("Transformer uk_ratio ($uk) must exceed resistance ratio ($r_test)."))
    x_test = sqrt(uk^2 - r_test^2)
    scale = Float64(base_mva) / Float64(test_mva)
    return BalancedBranch(
        id = id,
        from_bus = from_bus,
        to_bus = to_bus,
        r_pu = r_test * scale,
        x_pu = x_test * scale,
        tap_ratio = Float64(tap_ratio),
        shift_deg = Float64(shift_deg),
        kind = :transformer,
        rating_mva = Float64(rating_mva),
        closed = closed,
    )
end

"""Numerical settings for balanced positive-sequence AC power flow."""
struct BalancedPowerFlowSettings
    method::Symbol               # :newton_raphson or :fast_decoupled_xb
    max_iterations::Int
    tolerance_pu::Float64
    enforce_q_limits::Bool
    max_q_limit_iterations::Int
    flat_start::Bool
    damping::Bool
    min_voltage_pu::Float64
end

function BalancedPowerFlowSettings(;
    method::Symbol = :newton_raphson,
    max_iterations::Integer = 60,
    tolerance_pu::Real = 1.0e-11,
    enforce_q_limits::Bool = true,
    max_q_limit_iterations::Integer = 25,
    flat_start::Bool = false,
    damping::Bool = true,
    min_voltage_pu::Real = 0.05,
)
    return BalancedPowerFlowSettings(
        method,
        Int(max_iterations),
        Float64(tolerance_pu),
        Bool(enforce_q_limits),
        Int(max_q_limit_iterations),
        Bool(flat_start),
        Bool(damping),
        Float64(min_voltage_pu),
    )
end

"""Immutable study request for balanced positive-sequence AC power flow."""
struct BalancedPowerFlowCase
    revision::String
    base_mva::Float64
    frequency_hz::Float64
    buses::Vector{BalancedBus}
    generators::Vector{BalancedGenerator}
    loads::Vector{BalancedLoad}
    shunts::Vector{BalancedShunt}
    branches::Vector{BalancedBranch}
    settings::BalancedPowerFlowSettings
end

function BalancedPowerFlowCase(;
    revision::AbstractString,
    base_mva::Real = 100.0,
    frequency_hz::Real = 60.0,
    buses::AbstractVector{BalancedBus},
    generators::AbstractVector{BalancedGenerator} = BalancedGenerator[],
    loads::AbstractVector{BalancedLoad} = BalancedLoad[],
    shunts::AbstractVector{BalancedShunt} = BalancedShunt[],
    branches::AbstractVector{BalancedBranch} = BalancedBranch[],
    settings::BalancedPowerFlowSettings = BalancedPowerFlowSettings(),
)
    return BalancedPowerFlowCase(
        String(revision),
        Float64(base_mva),
        Float64(frequency_hz),
        collect(BalancedBus, buses),
        collect(BalancedGenerator, generators),
        collect(BalancedLoad, loads),
        collect(BalancedShunt, shunts),
        collect(BalancedBranch, branches),
        settings,
    )
end

struct BalancedBusResult
    id::String
    island_id::Int
    bus_type::Symbol
    effective_type::Symbol
    voltage_pu::Float64
    voltage_kv::Float64
    angle_rad::Float64
    angle_deg::Float64
    p_gen_mw::Float64
    q_gen_mvar::Float64
    p_load_mw::Float64
    q_load_mvar::Float64
    p_shunt_mw::Float64
    q_shunt_mvar::Float64
    p_mismatch_pu::Float64
    q_mismatch_pu::Float64
    voltage_violation::Bool
end

struct BalancedGeneratorResult
    id::String
    bus::String
    in_service::Bool
    p_mw::Float64
    q_mvar::Float64
    q_clamped::Symbol # :none, :q_max, :q_min
end

struct BalancedBranchResult
    id::String
    from_bus::String
    to_bus::String
    kind::Symbol
    island_id::Int
    closed::Bool
    p_from_mw::Float64
    q_from_mvar::Float64
    p_to_mw::Float64
    q_to_mvar::Float64
    p_loss_mw::Float64
    q_loss_mvar::Float64
    i_from_a::Float64
    i_to_a::Float64
    loading_percent::Union{Nothing,Float64}
    overloaded::Bool
end

struct BalancedIslandSummary
    island_id::Int
    bus_count::Int
    closed_branch_count::Int
    reference_bus_id::String
    distributed_slack::Bool
    total_p_gen_mw::Float64
    total_q_gen_mvar::Float64
    total_p_load_mw::Float64
    total_q_load_mvar::Float64
    total_p_shunt_mw::Float64
    total_q_shunt_mvar::Float64
    total_p_loss_mw::Float64
    total_q_loss_mvar::Float64
    p_balance_residual_mw::Float64
    q_balance_residual_mvar::Float64
    max_mismatch_pu::Float64
    min_voltage_pu::Float64
    max_voltage_pu::Float64
end

"""Canonical operating-point result for balanced positive-sequence AC power flow."""
struct BalancedOperatingPointResult
    revision::String
    input_signature_sha256::String
    contract_version::VersionNumber
    representation::Symbol
    fidelity::Symbol
    method::Symbol
    base_mva::Float64
    frequency_hz::Float64
    status::Symbol
    iterations::Int
    q_limit_iterations::Int
    diagnostics::Vector{BalancedPFDiagnostic}
    assumptions::Vector{StudyAssumption}
    buses::Vector{BalancedBusResult}
    generators::Vector{BalancedGeneratorResult}
    branches::Vector{BalancedBranchResult}
    islands::Vector{BalancedIslandSummary}
    total_p_gen_mw::Float64
    total_q_gen_mvar::Float64
    total_p_load_mw::Float64
    total_q_load_mvar::Float64
    total_p_loss_mw::Float64
    total_q_loss_mvar::Float64
    p_balance_residual_mw::Float64
    q_balance_residual_mvar::Float64
    max_mismatch_pu::Float64
    output_digest::String

    function BalancedOperatingPointResult(
        revision::String,
        input_signature_sha256::String,
        contract_version::VersionNumber,
        representation::Symbol,
        fidelity::Symbol,
        method::Symbol,
        base_mva::Float64,
        frequency_hz::Float64,
        status::Symbol,
        iterations::Int,
        q_limit_iterations::Int,
        diagnostics::Vector{BalancedPFDiagnostic},
        assumptions::Vector{StudyAssumption},
        buses::Vector{BalancedBusResult},
        generators::Vector{BalancedGeneratorResult},
        branches::Vector{BalancedBranchResult},
        islands::Vector{BalancedIslandSummary},
        total_p_gen_mw::Float64,
        total_q_gen_mvar::Float64,
        total_p_load_mw::Float64,
        total_q_load_mvar::Float64,
        total_p_loss_mw::Float64,
        total_q_loss_mvar::Float64,
        p_balance_residual_mw::Float64,
        q_balance_residual_mvar::Float64,
        max_mismatch_pu::Float64,
    )
        data = (
            revision,
            input_signature_sha256,
            contract_version,
            representation,
            fidelity,
            method,
            base_mva,
            frequency_hz,
            status,
            iterations,
            q_limit_iterations,
            diagnostics,
            buses,
            generators,
            branches,
            islands,
            total_p_gen_mw,
            total_q_gen_mvar,
            total_p_load_mw,
            total_q_load_mvar,
            total_p_loss_mw,
            total_q_loss_mvar,
            p_balance_residual_mw,
            q_balance_residual_mvar,
            max_mismatch_pu,
        )
        return new(
            revision,
            input_signature_sha256,
            contract_version,
            representation,
            fidelity,
            method,
            base_mva,
            frequency_hz,
            status,
            iterations,
            q_limit_iterations,
            diagnostics,
            assumptions,
            buses,
            generators,
            branches,
            islands,
            total_p_gen_mw,
            total_q_gen_mvar,
            total_p_load_mw,
            total_q_load_mvar,
            total_p_loss_mw,
            total_q_loss_mvar,
            p_balance_residual_mw,
            q_balance_residual_mvar,
            max_mismatch_pu,
            _output_digest(data),
        )
    end
end

_identity_repr(x) = repr(x; context = (:limit => false, :module => Base))
_output_digest(data) = bytes2hex(sha256(_identity_repr(data)))

function intact(r::BalancedOperatingPointResult)::Bool
    data = (
        r.revision,
        r.input_signature_sha256,
        r.contract_version,
        r.representation,
        r.fidelity,
        r.method,
        r.base_mva,
        r.frequency_hz,
        r.status,
        r.iterations,
        r.q_limit_iterations,
        r.diagnostics,
        r.buses,
        r.generators,
        r.branches,
        r.islands,
        r.total_p_gen_mw,
        r.total_q_gen_mvar,
        r.total_p_load_mw,
        r.total_q_load_mvar,
        r.total_p_loss_mw,
        r.total_q_loss_mvar,
        r.p_balance_residual_mw,
        r.q_balance_residual_mvar,
        r.max_mismatch_pu,
    )
    return r.output_digest == _output_digest(data)
end

function balanced_case_signature(c::BalancedPowerFlowCase)::String
    return bytes2hex(sha256(_identity_repr((
        "aimora.balanced_power_flow",
        BALANCED_PF_CONTRACT_VERSION,
        c.revision,
        c.base_mva,
        c.frequency_hz,
        c.buses,
        c.generators,
        c.loads,
        c.shunts,
        c.branches,
        c.settings,
    ))))
end

function current_result(c::BalancedPowerFlowCase, r::BalancedOperatingPointResult)::Bool
    return r.status === :converged &&
           c.revision == r.revision &&
           r.contract_version == BALANCED_PF_CONTRACT_VERSION &&
           intact(r) &&
           balanced_case_signature(c) == r.input_signature_sha256
end

function balanced_power_flow_assumptions(method::Symbol)::Vector{StudyAssumption}
    return StudyAssumption[
        study_assumption(
            :balanced_positive_sequence,
            "Balanced three-phase sinusoidal steady-state positive-sequence AC equations at fundamental frequency; phase unbalance, neutrals, and harmonics are outside this formulation.",
        ),
        study_assumption(
            :solver_method,
            method === :fast_decoupled_xb ?
            "Solved with Stott-Alsac Fast Decoupled Load Flow (XB) verified against exact nonlinear AC power-balance residuals." :
            "Solved with full sparse analytical polar Newton-Raphson with active-set reactive power limit enforcement.",
        ),
    ]
end

# ---------------------------------------------------------------------------
# Input Validation
# ---------------------------------------------------------------------------

function _connected_components(n::Int, edges::Vector{Tuple{Int,Int}})
    adj = [Int[] for _ in 1:n]
    for (u, v) in edges
        push!(adj[u], v)
        push!(adj[v], u)
    end
    island_of = zeros(Int, n)
    islands = Vector{Vector{Int}}()
    for s in 1:n
        island_of[s] != 0 && continue
        id = length(islands) + 1
        comp = Int[]
        queue = Int[s]
        island_of[s] = id
        head = 1
        while head <= length(queue)
            u = queue[head]
            head += 1
            push!(comp, u)
            for w in adj[u]
                if island_of[w] == 0
                    island_of[w] = id
                    push!(queue, w)
                end
            end
        end
        sort!(comp)
        push!(islands, comp)
    end
    return island_of, islands
end

function validate_balanced_case(c::BalancedPowerFlowCase)::Vector{BalancedPFDiagnostic}
    diags = BalancedPFDiagnostic[]
    issue(code, id, msg) = push!(diags, BalancedPFDiagnostic(code, String(id), msg))

    isempty(strip(c.revision)) && issue(:invalid_revision, "", "Case revision must not be empty.")
    (isfinite(c.base_mva) && c.base_mva > 0.0) || issue(:invalid_base_mva, "", "System base_mva must be finite and positive.")
    (isfinite(c.frequency_hz) && c.frequency_hz > 0.0) || issue(:invalid_frequency, "", "System frequency_hz must be finite and positive.")
    c.settings.method in (:newton_raphson, :fast_decoupled_xb) ||
        issue(:invalid_method, "", "Unsupported balanced power-flow method: $(c.settings.method).")
    c.settings.max_iterations > 0 || issue(:invalid_settings, "", "max_iterations must be positive.")
    c.settings.max_q_limit_iterations > 0 || issue(:invalid_settings, "", "max_q_limit_iterations must be positive.")
    (isfinite(c.settings.tolerance_pu) && c.settings.tolerance_pu > 0.0) ||
        issue(:invalid_tolerance, "", "tolerance_pu must be finite and positive.")
    (isfinite(c.settings.min_voltage_pu) && 0.0 < c.settings.min_voltage_pu < 1.0) ||
        issue(:invalid_settings, "", "min_voltage_pu must lie in (0, 1).")
    isempty(c.buses) && issue(:empty_network, "", "Balanced power-flow case requires at least one bus.")

    bus_idx = Dict{String,Int}()
    for (i, b) in enumerate(c.buses)
        if isempty(strip(b.id))
            issue(:invalid_bus_id, "", "Bus at index $i has empty id.")
        elseif haskey(bus_idx, b.id)
            issue(:duplicate_bus_id, b.id, "Duplicate bus id $(b.id).")
        else
            bus_idx[b.id] = i
        end
        (isfinite(b.nominal_kv) && b.nominal_kv > 0.0) || issue(:invalid_voltage, b.id, "Bus $(b.id) nominal_kv must be finite and positive.")
        b.bus_type in (:slack, :pv, :pq) || issue(:invalid_bus_type, b.id, "Bus $(b.id) has unsupported bus_type $(b.bus_type).")
        (isfinite(b.v_init_pu) && b.v_init_pu > 0.0) || issue(:invalid_voltage, b.id, "Bus $(b.id) v_init_pu must be finite and positive.")
        isfinite(b.angle_init_deg) || issue(:nonfinite_value, b.id, "Bus $(b.id) angle_init_deg must be finite.")
        (isfinite(b.v_min_pu) && isfinite(b.v_max_pu) && 0.0 < b.v_min_pu <= b.v_max_pu) ||
            issue(:invalid_voltage_limits, b.id, "Bus $(b.id) requires 0 < v_min_pu <= v_max_pu.")
    end

    gen_ids = Set{String}()
    gens_on_bus = [Int[] for _ in eachindex(c.buses)]
    for (k, g) in enumerate(c.generators)
        if isempty(strip(g.id))
            issue(:invalid_id, "", "Generator at index $k has empty id.")
        elseif g.id in gen_ids
            issue(:duplicate_id, g.id, "Duplicate generator id $(g.id).")
        else
            push!(gen_ids, g.id)
        end
        if haskey(bus_idx, g.bus)
            g.in_service && push!(gens_on_bus[bus_idx[g.bus]], k)
        else
            issue(:unknown_bus, g.id, "Generator $(g.id) references unknown bus $(g.bus).")
        end
        isfinite(g.p_mw) || issue(:nonfinite_value, g.id, "Generator $(g.id) p_mw must be finite.")
        isfinite(g.q_mvar) || issue(:nonfinite_value, g.id, "Generator $(g.id) q_mvar must be finite.")
        (isfinite(g.v_setpoint_pu) && g.v_setpoint_pu > 0.0) || issue(:invalid_voltage, g.id, "Generator $(g.id) v_setpoint_pu must be finite and positive.")
        (!isnan(g.q_min_mvar) && !isnan(g.q_max_mvar) && g.q_min_mvar <= g.q_max_mvar) ||
            issue(:invalid_q_limits, g.id, "Generator $(g.id) requires q_min_mvar <= q_max_mvar.")
        (!isnan(g.p_min_mw) && !isnan(g.p_max_mw) && g.p_min_mw <= g.p_max_mw) ||
            issue(:invalid_p_limits, g.id, "Generator $(g.id) requires p_min_mw <= p_max_mw.")
        (isfinite(g.slack_weight) && g.slack_weight >= 0.0) ||
            issue(:invalid_slack_weight, g.id, "Generator $(g.id) slack_weight must be finite and non-negative.")
    end

    # Check conflicting voltage setpoints among in-service generators on the same PV/slack bus
    for (i, b) in enumerate(c.buses)
        b.bus_type in (:slack, :pv) || continue
        glist = gens_on_bus[i]
        if length(glist) > 1
            v0 = c.generators[glist[1]].v_setpoint_pu
            for gk in glist[2:end]
                if abs(c.generators[gk].v_setpoint_pu - v0) > 1.0e-9
                    issue(:conflicting_v_setpoint, b.id, "Multiple generators on bus $(b.id) declare conflicting voltage setpoints.")
                    break
                end
            end
        end
    end

    load_ids = Set{String}()
    for (k, l) in enumerate(c.loads)
        if isempty(strip(l.id))
            issue(:invalid_id, "", "Load at index $k has empty id.")
        elseif l.id in load_ids
            issue(:duplicate_id, l.id, "Duplicate load id $(l.id).")
        else
            push!(load_ids, l.id)
        end
        haskey(bus_idx, l.bus) || issue(:unknown_bus, l.id, "Load $(l.id) references unknown bus $(l.bus).")
        isfinite(l.p_mw) && isfinite(l.q_mvar) || issue(:nonfinite_value, l.id, "Load $(l.id) p_mw and q_mvar must be finite.")
        all(isfinite, (l.zip_z_p, l.zip_i_p, l.zip_p_p, l.zip_z_q, l.zip_i_q, l.zip_p_q)) ||
            issue(:nonfinite_value, l.id, "Load $(l.id) ZIP shares must be finite.")
        if isfinite(l.zip_z_p) && isfinite(l.zip_i_p) && isfinite(l.zip_p_p)
            abs((l.zip_z_p + l.zip_i_p + l.zip_p_p) - 1.0) <= 1.0e-9 ||
                issue(:invalid_zip_shares, l.id, "Load $(l.id) active ZIP shares must sum to 1.0.")
        end
        if isfinite(l.zip_z_q) && isfinite(l.zip_i_q) && isfinite(l.zip_p_q)
            abs((l.zip_z_q + l.zip_i_q + l.zip_p_q) - 1.0) <= 1.0e-9 ||
                issue(:invalid_zip_shares, l.id, "Load $(l.id) reactive ZIP shares must sum to 1.0.")
        end
    end

    shunt_ids = Set{String}()
    for (k, sh) in enumerate(c.shunts)
        if isempty(strip(sh.id))
            issue(:invalid_id, "", "Shunt at index $k has empty id.")
        elseif sh.id in shunt_ids
            issue(:duplicate_id, sh.id, "Duplicate shunt id $(sh.id).")
        else
            push!(shunt_ids, sh.id)
        end
        haskey(bus_idx, sh.bus) || issue(:unknown_bus, sh.id, "Shunt $(sh.id) references unknown bus $(sh.bus).")
        isfinite(sh.g_mw) && isfinite(sh.b_mvar) || issue(:nonfinite_value, sh.id, "Shunt $(sh.id) g_mw and b_mvar must be finite.")
    end

    branch_ids = Set{String}()
    closed_edges = Tuple{Int,Int}[]
    zero_z_edges = Tuple{Int,Int,String}[]
    for (k, br) in enumerate(c.branches)
        if isempty(strip(br.id))
            issue(:invalid_id, "", "Branch at index $k has empty id.")
        elseif br.id in branch_ids
            issue(:duplicate_id, br.id, "Duplicate branch id $(br.id).")
        else
            push!(branch_ids, br.id)
        end
        br.kind in (:line, :cable, :transformer, :breaker) ||
            issue(:invalid_branch_kind, br.id, "Branch $(br.id) has unsupported kind $(br.kind).")
        has_from = haskey(bus_idx, br.from_bus)
        has_to = haskey(bus_idx, br.to_bus)
        has_from || issue(:unknown_bus, br.id, "Branch $(br.id) references unknown from_bus $(br.from_bus).")
        has_to || issue(:unknown_bus, br.id, "Branch $(br.id) references unknown to_bus $(br.to_bus).")
        if has_from && has_to && br.from_bus == br.to_bus
            issue(:self_loop_branch, br.id, "Branch $(br.id) connects bus $(br.from_bus) to itself.")
        end
        all(isfinite, (br.r_pu, br.x_pu, br.b_ch_pu, br.tap_ratio, br.shift_deg, br.g_m_pu, br.b_m_pu)) ||
            issue(:nonfinite_value, br.id, "Branch $(br.id) electrical parameters must be finite.")
        (isfinite(br.tap_ratio) && br.tap_ratio > 0.0) ||
            issue(:invalid_tap_ratio, br.id, "Branch $(br.id) tap_ratio must be finite and positive.")
        if br.kind === :breaker
            (br.r_pu >= 0.0 && br.tap_ratio == 1.0 && br.shift_deg == 0.0 && br.b_ch_pu == 0.0 && br.g_m_pu == 0.0 && br.b_m_pu == 0.0) ||
                issue(:invalid_breaker, br.id, "Breaker $(br.id) requires nominal tap, zero shift, zero shunt, and r_pu >= 0.")
        else
            hypot(br.r_pu, br.x_pu) > 0.0 ||
                issue(:zero_impedance, br.id, "Non-breaker branch $(br.id) requires nonzero series impedance.")
        end
        if br.rating_mva !== nothing && (!isfinite(br.rating_mva) || br.rating_mva <= 0.0)
            issue(:invalid_rating, br.id, "Branch $(br.id) rating_mva must be finite and positive.")
        end
        if br.rating_a !== nothing && (!isfinite(br.rating_a) || br.rating_a <= 0.0)
            issue(:invalid_rating, br.id, "Branch $(br.id) rating_a must be finite and positive.")
        end
        if br.closed && has_from && has_to && br.from_bus != br.to_bus
            u, v = bus_idx[br.from_bus], bus_idx[br.to_bus]
            push!(closed_edges, (u, v))
            if br.r_pu == 0.0 && br.x_pu == 0.0
                push!(zero_z_edges, (u, v, br.id))
            end
        end
    end

    if isempty(diags) && !isempty(c.buses)
        # Validate ideal zero-impedance breakers: reject loops and conflicting voltage sources
        parent = collect(1:length(c.buses))
        find_r(x) = (while parent[x] != x; parent[x] = parent[parent[x]]; x = parent[x]; end; x)
        for (u, v, bid) in zero_z_edges
            ru, rv = find_r(u), find_r(v)
            if ru == rv
                issue(:zero_impedance_loop, bid, "Closed zero-impedance breaker $(bid) closes a zero-impedance loop.")
            else
                parent[ru] = rv
            end
        end
        groups = Dict{Int,Vector{Int}}()
        for i in eachindex(c.buses)
            push!(get!(groups, find_r(i), Int[]), i)
        end
        for grp in values(groups)
            length(grp) > 1 || continue
            # Check voltage-controlled buses (slack/PV) in the same zero-impedance supernode
            slacks = [i for i in grp if c.buses[i].bus_type === :slack]
            if length(slacks) > 1
                issue(:indeterminate_slack_short, c.buses[slacks[2]].id, "Ideal closed breaker directly shorts multiple slack buses.")
            end
            pvs = [i for i in grp if c.buses[i].bus_type in (:slack, :pv)]
            if length(pvs) > 1
                vsets = Float64[]
                for i in pvs
                    vsp = isempty(gens_on_bus[i]) ? c.buses[i].v_init_pu : c.generators[gens_on_bus[i][1]].v_setpoint_pu
                    push!(vsets, vsp)
                end
                if maximum(vsets) - minimum(vsets) > 1.0e-9
                    issue(:conflicting_v_setpoint, c.buses[pvs[1]].id, "Ideal closed breaker connects voltage-controlled buses with different voltage setpoints.")
                end
            end
        end

        _, islands = _connected_components(length(c.buses), closed_edges)
        for (isl_id, comp) in enumerate(islands)
            slacks = [c.buses[i].id for i in comp if c.buses[i].bus_type === :slack]
            if isempty(slacks)
                issue(:unsupplied_bus, c.buses[comp[1]].id, "Island $isl_id ($(length(comp)) buses) has no :slack reference bus.")
            elseif length(slacks) > 1
                issue(:multiple_slacks, slacks[2], "Island $isl_id has multiple :slack reference buses: $(join(slacks, ", ")). Use generator slack_weight for distributed slack.")
            end
        end
    end

    return diags
end

function _balanced_failure(
    c::BalancedPowerFlowCase,
    status::Symbol,
    diags::Vector{BalancedPFDiagnostic};
    iterations::Int = 0,
    q_limit_iterations::Int = 0,
)::BalancedOperatingPointResult
    return BalancedOperatingPointResult(
        c.revision,
        balanced_case_signature(c),
        BALANCED_PF_CONTRACT_VERSION,
        :StaticPhasor,
        :BalancedPositiveSequenceAC,
        c.settings.method,
        c.base_mva,
        c.frequency_hz,
        status,
        iterations,
        q_limit_iterations,
        diags,
        balanced_power_flow_assumptions(c.settings.method),
        BalancedBusResult[],
        BalancedGeneratorResult[],
        BalancedBranchResult[],
        BalancedIslandSummary[],
        NaN,
        NaN,
        NaN,
        NaN,
        NaN,
        NaN,
        NaN,
        NaN,
        NaN,
    )
end

function _has_balanced_capability()::Bool
    return any(AIMORA.solver_capabilities()) do cap
        cap.id === :balanced_power_flow &&
        cap.representation === :StaticPhasor &&
        cap.fidelity === :BalancedPositiveSequenceAC &&
        cap.version == BALANCED_PF_CONTRACT_VERSION
    end
end

"""
    run_balanced_power_flow(case::BalancedPowerFlowCase)

Validate `case`, prepare the sparse balanced AC power-flow runtime via the active
production solver backend, and execute the solve. Returns `SolverUnavailableResult`
when no compatible backend is active.
"""
function run_balanced_power_flow(case::BalancedPowerFlowCase)
    snapshot = deepcopy(case)
    diags = validate_balanced_case(snapshot)
    if !isempty(diags)
        status = all(d -> d.code === :unsupplied_bus, diags) ? :unsupplied : :invalid_input
        return _balanced_failure(snapshot, status, diags)
    end
    if !_has_balanced_capability()
        return AIMORA.SolverUnavailableResult(
            :run_balanced_power_flow,
            :balanced_power_flow,
            :open_core,
            "Activate a solver backend supporting :balanced_power_flow v$(BALANCED_PF_CONTRACT_VERSION).",
        )
    end
    prepared = AIMORA.prepare_study(snapshot, BALANCED_POWER_FLOW_STUDY)
    prepared isa AIMORA.SolverUnavailableResult && return prepared
    return AIMORA.execute_study!(prepared)
end

end
