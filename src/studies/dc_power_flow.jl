module DCPowerFlowStudy

using ..StudyCore
import ..AIMORA
using SHA

export AC_LINEARIZED_CONTRACT_VERSION,
       PHYSICAL_DC_CONTRACT_VERSION,
       AC_LINEARIZED_POWER_FLOW_STUDY,
       PHYSICAL_DC_POWER_FLOW_STUDY,
       DCPowerFlowDiagnostic,
       ACLinearizedBus,
       ACLinearizedBranch,
       ACLinearizedPowerFlowSettings,
       ACLinearizedPowerFlowCase,
       ACLinearizedBusResult,
       ACLinearizedBranchResult,
       ACLinearizedIslandSummary,
       ACLinearizedPowerFlowResult,
       PhysicalDCBus,
       PhysicalDCBranch,
       PhysicalDCPowerFlowSettings,
       PhysicalDCNetworkCase,
       PhysicalDCBusResult,
       PhysicalDCBranchResult,
       PhysicalDCIslandSummary,
       PhysicalDCNetworkResult,
       validate_ac_linearized_case,
       validate_physical_dc_case,
       ac_linearized_signature,
       physical_dc_signature,
       current_result,
       run_ac_linearized_power_flow,
       run_physical_dc_power_flow,
       compute_ac_linearized_ptdf

const AC_LINEARIZED_CONTRACT_VERSION = v"1.0.0"
const PHYSICAL_DC_CONTRACT_VERSION = v"1.0.0"

const AC_LINEARIZED_POWER_FLOW_STUDY = StudyDescriptor(
    :ac_linearized_power_flow,
    "AC linearized (DC approximation) power flow",
    :static,
    :implemented,
    "src/studies/dc_power_flow.jl",
)

const PHYSICAL_DC_POWER_FLOW_STUDY = StudyDescriptor(
    :physical_dc_power_flow,
    "Physical DC network power flow",
    :static,
    :implemented,
    "src/studies/dc_power_flow.jl",
)

"""Structured diagnostic produced during input validation or solver execution."""
struct DCPowerFlowDiagnostic
    code::Symbol
    entity_id::String
    message::String
end

Base.:(==)(a::DCPowerFlowDiagnostic, b::DCPowerFlowDiagnostic) =
    a.code == b.code && a.entity_id == b.entity_id && a.message == b.message

# ---------------------------------------------------------------------------
# Formulation 1: AC Linearized ("DC") Power Flow
# Representation: StaticPhasor / Fidelity: LinearizedACApproximation
# ---------------------------------------------------------------------------

"""
    ACLinearizedBus(; id, nominal_kv, bus_type=:pq, p_gen_mw=0.0, p_load_mw=0.0,
                      g_shunt_mw=0.0, reference_angle_deg=0.0, slack_weight=0.0)

Bus specification for the AC linearized active-power ("DC") approximation.
`bus_type` must be `:slack`, `:pv`, or `:pq`. Positive `g_shunt_mw` represents
constant-impedance active shunt consumption at `|V| = 1.0 pu` (MATPOWER `GS` convention).
"""
struct ACLinearizedBus
    id::String
    nominal_kv::Float64
    bus_type::Symbol
    p_gen_mw::Float64
    p_load_mw::Float64
    g_shunt_mw::Float64
    reference_angle_deg::Float64
    slack_weight::Float64
end

function ACLinearizedBus(;
    id::AbstractString,
    nominal_kv::Real,
    bus_type::Symbol = :pq,
    p_gen_mw::Real = 0.0,
    p_load_mw::Real = 0.0,
    g_shunt_mw::Real = 0.0,
    reference_angle_deg::Real = 0.0,
    slack_weight::Real = 0.0,
)
    return ACLinearizedBus(
        String(id),
        Float64(nominal_kv),
        bus_type,
        Float64(p_gen_mw),
        Float64(p_load_mw),
        Float64(g_shunt_mw),
        Float64(reference_angle_deg),
        Float64(slack_weight),
    )
end

"""
    ACLinearizedBranch(; id, from_bus, to_bus, x_pu, tap_ratio=1.0,
                         phase_shift_deg=0.0, rating_mw=nothing, closed=true)

Transmission branch for the AC linearized active-power ("DC") approximation.
Signed active-power flow from `from_bus` to `to_bus` (in pu on system `base_mva`) is:

    P_from = (theta_from - theta_to - deg2rad(phase_shift_deg)) / (tap_ratio * x_pu)
    P_to   = -P_from
"""
struct ACLinearizedBranch
    id::String
    from_bus::String
    to_bus::String
    x_pu::Float64
    tap_ratio::Float64
    phase_shift_deg::Float64
    rating_mw::Union{Nothing,Float64}
    closed::Bool
end

function ACLinearizedBranch(;
    id::AbstractString,
    from_bus::AbstractString,
    to_bus::AbstractString,
    x_pu::Real,
    tap_ratio::Real = 1.0,
    phase_shift_deg::Real = 0.0,
    rating_mw::Union{Nothing,Real} = nothing,
    closed::Bool = true,
)
    return ACLinearizedBranch(
        String(id),
        String(from_bus),
        String(to_bus),
        Float64(x_pu),
        Float64(tap_ratio),
        Float64(phase_shift_deg),
        rating_mw === nothing ? nothing : Float64(rating_mw),
        Bool(closed),
    )
end

"""Numerical policy for AC linearized power flow."""
struct ACLinearizedPowerFlowSettings
    island_policy::Symbol
    tolerance_pu::Float64
    compute_ptdf::Bool
end

function ACLinearizedPowerFlowSettings(;
    island_policy::Symbol = :require_slack,
    tolerance_pu::Real = 1.0e-11,
    compute_ptdf::Bool = false,
)
    return ACLinearizedPowerFlowSettings(
        island_policy,
        Float64(tolerance_pu),
        Bool(compute_ptdf),
    )
end

"""Immutable study request for AC linearized ("DC") power flow."""
struct ACLinearizedPowerFlowCase
    revision::String
    base_mva::Float64
    frequency_hz::Float64
    buses::Vector{ACLinearizedBus}
    branches::Vector{ACLinearizedBranch}
    settings::ACLinearizedPowerFlowSettings
end

function ACLinearizedPowerFlowCase(;
    revision::AbstractString,
    base_mva::Real = 100.0,
    frequency_hz::Real = 60.0,
    buses::AbstractVector{ACLinearizedBus},
    branches::AbstractVector{ACLinearizedBranch},
    settings::ACLinearizedPowerFlowSettings = ACLinearizedPowerFlowSettings(),
)
    return ACLinearizedPowerFlowCase(
        String(revision),
        Float64(base_mva),
        Float64(frequency_hz),
        collect(ACLinearizedBus, buses),
        collect(ACLinearizedBranch, branches),
        settings,
    )
end

struct ACLinearizedBusResult
    id::String
    island_id::Int
    bus_type::Symbol
    voltage_pu::Float64
    angle_rad::Float64
    angle_deg::Float64
    p_gen_scheduled_mw::Float64
    p_slack_adjustment_mw::Float64
    p_gen_total_mw::Float64
    p_load_mw::Float64
    p_shunt_mw::Float64
    p_net_injection_mw::Float64
    p_mismatch_mw::Float64
end

struct ACLinearizedBranchResult
    id::String
    from_bus::String
    to_bus::String
    island_id::Int
    closed::Bool
    p_from_mw::Float64
    p_to_mw::Float64
    angle_diff_deg::Float64
    rating_mw::Union{Nothing,Float64}
    loading_percent::Union{Nothing,Float64}
    overloaded::Bool
end

struct ACLinearizedIslandSummary
    island_id::Int
    bus_count::Int
    closed_branch_count::Int
    reference_bus_id::String
    distributed_slack::Bool
    total_generation_mw::Float64
    total_load_mw::Float64
    total_shunt_mw::Float64
    total_slack_adjustment_mw::Float64
    max_mismatch_mw::Float64
    min_angle_deg::Float64
    max_angle_deg::Float64
end

struct ACLinearizedPowerFlowResult
    revision::String
    input_signature_sha256::String
    contract_version::VersionNumber
    representation::Symbol
    fidelity::Symbol
    base_mva::Float64
    frequency_hz::Float64
    status::Symbol
    diagnostics::Vector{DCPowerFlowDiagnostic}
    assumptions::Vector{StudyAssumption}
    buses::Vector{ACLinearizedBusResult}
    branches::Vector{ACLinearizedBranchResult}
    islands::Vector{ACLinearizedIslandSummary}
    max_power_mismatch_pu::Float64
    max_power_mismatch_mw::Float64
    ptdf::Union{Nothing,Matrix{Float64}}
    factorization_count::Int
    solve_count::Int
end

# ---------------------------------------------------------------------------
# Formulation 2: Physical DC Network Power Flow
# Representation: StaticDCNetwork / Fidelity: NonlinearResistiveDC
# ---------------------------------------------------------------------------

"""
    PhysicalDCBus(; id, nominal_v, bus_type=:power, v_spec_v=nominal_v,
                    p_gen_w=0.0, p_load_w=0.0, zip_z=0.0, zip_i=0.0, zip_p=1.0,
                    g_shunt_s=0.0, droop_v_per_w=0.0, p_min_w=-Inf, p_max_w=Inf)

Bus specification for a physical DC electrical network in SI units (`V`, `A`, `W`, `S`).
`bus_type` must be `:slack` (fixed voltage `v_spec_v`), `:power` (ZIP load + constant
power injection), or `:droop` (voltage-power droop `V = v_spec_v - droop_v_per_w * (P_gen - p_gen_w)`
subject to `[p_min_w, p_max_w]`).
"""
struct PhysicalDCBus
    id::String
    nominal_v::Float64
    bus_type::Symbol
    v_spec_v::Float64
    p_gen_w::Float64
    p_load_w::Float64
    zip_z::Float64
    zip_i::Float64
    zip_p::Float64
    g_shunt_s::Float64
    droop_v_per_w::Float64
    p_min_w::Float64
    p_max_w::Float64
end

function PhysicalDCBus(;
    id::AbstractString,
    nominal_v::Real,
    bus_type::Symbol = :power,
    v_spec_v::Real = nominal_v,
    p_gen_w::Real = 0.0,
    p_load_w::Real = 0.0,
    zip_z::Real = 0.0,
    zip_i::Real = 0.0,
    zip_p::Real = 1.0,
    g_shunt_s::Real = 0.0,
    droop_v_per_w::Real = 0.0,
    p_min_w::Real = -Inf,
    p_max_w::Real = Inf,
)
    return PhysicalDCBus(
        String(id),
        Float64(nominal_v),
        bus_type,
        Float64(v_spec_v),
        Float64(p_gen_w),
        Float64(p_load_w),
        Float64(zip_z),
        Float64(zip_i),
        Float64(zip_p),
        Float64(g_shunt_s),
        Float64(droop_v_per_w),
        Float64(p_min_w),
        Float64(p_max_w),
    )
end

"""
    PhysicalDCBranch(; id, from_bus, to_bus, r_ohm, kind=:line,
                       voltage_ratio=1.0, ampacity_a=nothing, closed=true)

Physical DC branch in SI units (`Ω`, `A`). `kind` must be `:line`, `:cable`,
`:dc_dc_converter`, or `:breaker`.
- For `:line` / `:cable`: `r_ohm > 0`, `voltage_ratio == 1.0`.
- For `:dc_dc_converter`: `r_ohm > 0` (secondary-referred series resistance),
  `voltage_ratio > 0` (`V_sec_ideal = voltage_ratio * V_from`, exact Joule loss
  `I_to^2 * r_ohm`).
- For `:breaker`: `r_ohm >= 0`, `voltage_ratio == 1.0`; `r_ohm == 0.0` is solved
  via an exact MNA branch-current constraint `V_from - V_to = 0` without any
  artificial small-resistance proxy.
"""
struct PhysicalDCBranch
    id::String
    from_bus::String
    to_bus::String
    r_ohm::Float64
    kind::Symbol
    voltage_ratio::Float64
    ampacity_a::Union{Nothing,Float64}
    closed::Bool
end

function PhysicalDCBranch(;
    id::AbstractString,
    from_bus::AbstractString,
    to_bus::AbstractString,
    r_ohm::Real,
    kind::Symbol = :line,
    voltage_ratio::Real = 1.0,
    ampacity_a::Union{Nothing,Real} = nothing,
    closed::Bool = true,
)
    return PhysicalDCBranch(
        String(id),
        String(from_bus),
        String(to_bus),
        Float64(r_ohm),
        kind,
        Float64(voltage_ratio),
        ampacity_a === nothing ? nothing : Float64(ampacity_a),
        Bool(closed),
    )
end

"""Numerical policy for physical DC network power flow."""
struct PhysicalDCPowerFlowSettings
    max_iterations::Int
    current_tolerance_a::Float64
    power_tolerance_w::Float64
    voltage_tolerance_v::Float64
    min_voltage_pu::Float64
    max_active_set_iterations::Int
end

function PhysicalDCPowerFlowSettings(;
    max_iterations::Integer = 50,
    current_tolerance_a::Real = 1.0e-12,
    power_tolerance_w::Real = 1.0e-10,
    voltage_tolerance_v::Real = 1.0e-12,
    min_voltage_pu::Real = 1.0e-3,
    max_active_set_iterations::Integer = 25,
)
    return PhysicalDCPowerFlowSettings(
        Int(max_iterations),
        Float64(current_tolerance_a),
        Float64(power_tolerance_w),
        Float64(voltage_tolerance_v),
        Float64(min_voltage_pu),
        Int(max_active_set_iterations),
    )
end

"""Immutable study request for physical DC network power flow."""
struct PhysicalDCNetworkCase
    revision::String
    buses::Vector{PhysicalDCBus}
    branches::Vector{PhysicalDCBranch}
    settings::PhysicalDCPowerFlowSettings
end

function PhysicalDCNetworkCase(;
    revision::AbstractString,
    buses::AbstractVector{PhysicalDCBus},
    branches::AbstractVector{PhysicalDCBranch},
    settings::PhysicalDCPowerFlowSettings = PhysicalDCPowerFlowSettings(),
)
    return PhysicalDCNetworkCase(
        String(revision),
        collect(PhysicalDCBus, buses),
        collect(PhysicalDCBranch, branches),
        settings,
    )
end

struct PhysicalDCBusResult
    id::String
    island_id::Int
    bus_type::Symbol
    effective_mode::Symbol
    voltage_v::Float64
    voltage_pu::Float64
    p_gen_w::Float64
    p_load_w::Float64
    p_shunt_w::Float64
    p_net_w::Float64
    i_net_a::Float64
    current_mismatch_a::Float64
    power_mismatch_w::Float64
    limit_clamped::Bool
end

struct PhysicalDCBranchResult
    id::String
    from_bus::String
    to_bus::String
    kind::Symbol
    island_id::Int
    closed::Bool
    i_from_a::Float64
    i_to_a::Float64
    p_from_w::Float64
    p_to_w::Float64
    p_loss_w::Float64
    ampacity_a::Union{Nothing,Float64}
    loading_percent::Union{Nothing,Float64}
    overloaded::Bool
end

struct PhysicalDCIslandSummary
    island_id::Int
    bus_count::Int
    closed_branch_count::Int
    reference_buses::Vector{String}
    total_generation_w::Float64
    total_load_w::Float64
    total_shunt_loss_w::Float64
    total_branch_loss_w::Float64
    energy_balance_residual_w::Float64
    max_current_mismatch_a::Float64
    max_power_mismatch_w::Float64
    min_voltage_pu::Float64
    max_voltage_pu::Float64
end

struct PhysicalDCNetworkResult
    revision::String
    input_signature_sha256::String
    contract_version::VersionNumber
    representation::Symbol
    fidelity::Symbol
    status::Symbol
    iterations::Int
    active_set_iterations::Int
    diagnostics::Vector{DCPowerFlowDiagnostic}
    assumptions::Vector{StudyAssumption}
    buses::Vector{PhysicalDCBusResult}
    branches::Vector{PhysicalDCBranchResult}
    islands::Vector{PhysicalDCIslandSummary}
    total_generation_w::Float64
    total_load_w::Float64
    total_branch_loss_w::Float64
    total_shunt_loss_w::Float64
    energy_balance_residual_w::Float64
    max_current_mismatch_a::Float64
    max_power_mismatch_w::Float64
end

# ---------------------------------------------------------------------------
# Canonical Input Signatures & Invalidation
# ---------------------------------------------------------------------------

function _hash_u64!(ctx, buf::Vector{UInt8}, x::UInt64)
    @inbounds for i in 1:8
        buf[i] = UInt8((x >> (8 * (i - 1))) & 0xff)
    end
    SHA.update!(ctx, buf)
    return nothing
end

@inline _hash_f64!(ctx, buf::Vector{UInt8}, x::Float64) =
    _hash_u64!(ctx, buf, reinterpret(UInt64, iszero(x) ? 0.0 : x))

@inline function _hash_opt_f64!(ctx, buf::Vector{UInt8}, x::Union{Nothing,Float64})
    if x === nothing
        _hash_u64!(ctx, buf, UInt64(0))
    else
        _hash_u64!(ctx, buf, UInt64(1))
        _hash_f64!(ctx, buf, x)
    end
    return nothing
end

function _hash_str!(ctx, buf::Vector{UInt8}, s::AbstractString)
    cu = codeunits(String(s))
    _hash_u64!(ctx, buf, UInt64(length(cu)))
    SHA.update!(ctx, cu)
    return nothing
end

@inline _hash_sym!(ctx, buf::Vector{UInt8}, s::Symbol) = _hash_str!(ctx, buf, String(s))
@inline _hash_bool!(ctx, buf::Vector{UInt8}, b::Bool) = _hash_u64!(ctx, buf, b ? UInt64(1) : UInt64(0))

function ac_linearized_signature(
    c::ACLinearizedPowerFlowCase;
    p_gen_mw_override::Union{Nothing,AbstractVector{<:Real}} = nothing,
    p_load_mw_override::Union{Nothing,AbstractVector{<:Real}} = nothing,
    compute_ptdf_override::Union{Nothing,Bool} = nothing,
)::String
    ctx = SHA.SHA2_256_CTX()
    buf = Vector{UInt8}(undef, 8)
    _hash_str!(ctx, buf, "aimora.ac_linearized_power_flow.v2")
    _hash_str!(ctx, buf, string(AC_LINEARIZED_CONTRACT_VERSION))
    _hash_str!(ctx, buf, c.revision)
    _hash_f64!(ctx, buf, c.base_mva)
    _hash_f64!(ctx, buf, c.frequency_hz)
    _hash_u64!(ctx, buf, UInt64(length(c.buses)))
    @inbounds for i in eachindex(c.buses)
        b = c.buses[i]
        pg = p_gen_mw_override === nothing ? b.p_gen_mw : Float64(p_gen_mw_override[i])
        pl = p_load_mw_override === nothing ? b.p_load_mw : Float64(p_load_mw_override[i])
        _hash_str!(ctx, buf, b.id)
        _hash_f64!(ctx, buf, b.nominal_kv)
        _hash_sym!(ctx, buf, b.bus_type)
        _hash_f64!(ctx, buf, pg)
        _hash_f64!(ctx, buf, pl)
        _hash_f64!(ctx, buf, b.g_shunt_mw)
        _hash_f64!(ctx, buf, b.reference_angle_deg)
        _hash_f64!(ctx, buf, b.slack_weight)
    end
    _hash_u64!(ctx, buf, UInt64(length(c.branches)))
    @inbounds for br in c.branches
        _hash_str!(ctx, buf, br.id)
        _hash_str!(ctx, buf, br.from_bus)
        _hash_str!(ctx, buf, br.to_bus)
        _hash_f64!(ctx, buf, br.x_pu)
        _hash_f64!(ctx, buf, br.tap_ratio)
        _hash_f64!(ctx, buf, br.phase_shift_deg)
        _hash_opt_f64!(ctx, buf, br.rating_mw)
        _hash_bool!(ctx, buf, br.closed)
    end
    ptdf_flag = compute_ptdf_override === nothing ? c.settings.compute_ptdf : compute_ptdf_override
    _hash_sym!(ctx, buf, c.settings.island_policy)
    _hash_f64!(ctx, buf, c.settings.tolerance_pu)
    _hash_bool!(ctx, buf, ptdf_flag)
    return bytes2hex(SHA.digest!(ctx))
end

function physical_dc_signature(c::PhysicalDCNetworkCase)::String
    ctx = SHA.SHA2_256_CTX()
    buf = Vector{UInt8}(undef, 8)
    _hash_str!(ctx, buf, "aimora.physical_dc_power_flow.v2")
    _hash_str!(ctx, buf, string(PHYSICAL_DC_CONTRACT_VERSION))
    _hash_str!(ctx, buf, c.revision)
    _hash_u64!(ctx, buf, UInt64(length(c.buses)))
    @inbounds for b in c.buses
        _hash_str!(ctx, buf, b.id)
        _hash_f64!(ctx, buf, b.nominal_v)
        _hash_sym!(ctx, buf, b.bus_type)
        _hash_f64!(ctx, buf, b.v_spec_v)
        _hash_f64!(ctx, buf, b.p_gen_w)
        _hash_f64!(ctx, buf, b.p_load_w)
        _hash_f64!(ctx, buf, b.zip_z)
        _hash_f64!(ctx, buf, b.zip_i)
        _hash_f64!(ctx, buf, b.zip_p)
        _hash_f64!(ctx, buf, b.g_shunt_s)
        _hash_f64!(ctx, buf, b.droop_v_per_w)
        _hash_f64!(ctx, buf, b.p_min_w)
        _hash_f64!(ctx, buf, b.p_max_w)
    end
    _hash_u64!(ctx, buf, UInt64(length(c.branches)))
    @inbounds for br in c.branches
        _hash_str!(ctx, buf, br.id)
        _hash_str!(ctx, buf, br.from_bus)
        _hash_str!(ctx, buf, br.to_bus)
        _hash_f64!(ctx, buf, br.r_ohm)
        _hash_sym!(ctx, buf, br.kind)
        _hash_f64!(ctx, buf, br.voltage_ratio)
        _hash_opt_f64!(ctx, buf, br.ampacity_a)
        _hash_bool!(ctx, buf, br.closed)
    end
    st = c.settings
    _hash_u64!(ctx, buf, UInt64(st.max_iterations))
    _hash_f64!(ctx, buf, st.current_tolerance_a)
    _hash_f64!(ctx, buf, st.power_tolerance_w)
    _hash_f64!(ctx, buf, st.voltage_tolerance_v)
    _hash_f64!(ctx, buf, st.min_voltage_pu)
    _hash_u64!(ctx, buf, UInt64(st.max_active_set_iterations))
    return bytes2hex(SHA.digest!(ctx))
end

current_result(c::ACLinearizedPowerFlowCase, r::ACLinearizedPowerFlowResult)::Bool =
    c.revision == r.revision &&
    r.contract_version == AC_LINEARIZED_CONTRACT_VERSION &&
    ac_linearized_signature(c) == r.input_signature_sha256

current_result(c::PhysicalDCNetworkCase, r::PhysicalDCNetworkResult)::Bool =
    c.revision == r.revision &&
    r.contract_version == PHYSICAL_DC_CONTRACT_VERSION &&
    physical_dc_signature(c) == r.input_signature_sha256

current_result(::ACLinearizedPowerFlowCase, ::PhysicalDCNetworkResult)::Bool = false
current_result(::PhysicalDCNetworkCase, ::ACLinearizedPowerFlowResult)::Bool = false

# ---------------------------------------------------------------------------
# Explicit Study Assumptions
# ---------------------------------------------------------------------------

function ac_linearized_assumptions()::Vector{StudyAssumption}
    return StudyAssumption[
        study_assumption(
            :linearized_ac_approximation,
            "Linearized active-power AC approximation: |V| = 1.0 pu at all buses, R << X neglected, sin(delta) ≈ delta, zero reactive-power model, zero series I^2*R line losses.",
        ),
        study_assumption(
            :distinct_from_physical_dc,
            "This formulation models an AC transmission/distribution network under the DC power-flow approximation and is not a physical DC circuit solve.",
        ),
    ]
end

function physical_dc_assumptions()::Vector{StudyAssumption}
    return StudyAssumption[
        study_assumption(
            :steady_state_resistive_dc,
            "Steady-state physical DC circuit equations: Ohm's law, nodal KCL, nonlinear ZIP/constant-power/droop characteristics, exact DC-DC converter voltage ratio, and exact I^2*R Joule losses in SI units.",
        ),
        study_assumption(
            :distinct_from_ac_linearized,
            "This formulation solves physical DC network equations and is distinct from the AC linearized (DC approximation) power flow.",
        ),
    ]
end

# ---------------------------------------------------------------------------
# Validation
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

function validate_ac_linearized_case(c::ACLinearizedPowerFlowCase)::Vector{DCPowerFlowDiagnostic}
    diags = DCPowerFlowDiagnostic[]
    isempty(strip(c.revision)) &&
        push!(diags, DCPowerFlowDiagnostic(:invalid_revision, "", "Case revision must not be empty."))
    (isfinite(c.base_mva) && c.base_mva > 0.0) ||
        push!(diags, DCPowerFlowDiagnostic(:invalid_base_mva, "", "System base_mva must be finite and positive."))
    (isfinite(c.frequency_hz) && c.frequency_hz > 0.0) ||
        push!(diags, DCPowerFlowDiagnostic(:invalid_frequency, "", "System frequency_hz must be finite and positive."))
    (isfinite(c.settings.tolerance_pu) && c.settings.tolerance_pu > 0.0) ||
        push!(diags, DCPowerFlowDiagnostic(:invalid_tolerance, "", "Settings tolerance_pu must be finite and positive."))
    c.settings.island_policy in (:require_slack, :allow_deenergized_zero_injection) ||
        push!(diags, DCPowerFlowDiagnostic(:invalid_island_policy, "", "Unsupported island_policy: $(c.settings.island_policy)."))
    isempty(c.buses) &&
        push!(diags, DCPowerFlowDiagnostic(:empty_network, "", "AC linearized case requires at least one bus."))

    bus_idx = Dict{String,Int}()
    for (i, b) in enumerate(c.buses)
        if isempty(strip(b.id))
            push!(diags, DCPowerFlowDiagnostic(:invalid_bus_id, "", "Bus at index $i has empty id."))
        elseif haskey(bus_idx, b.id)
            push!(diags, DCPowerFlowDiagnostic(:duplicate_bus_id, b.id, "Duplicate bus id $(b.id)."))
        else
            bus_idx[b.id] = i
        end
        (isfinite(b.nominal_kv) && b.nominal_kv > 0.0) ||
            push!(diags, DCPowerFlowDiagnostic(:invalid_nominal_kv, b.id, "Bus $(b.id) nominal_kv must be finite and positive."))
        b.bus_type in (:slack, :pv, :pq) ||
            push!(diags, DCPowerFlowDiagnostic(:invalid_bus_type, b.id, "Bus $(b.id) has unsupported bus_type $(b.bus_type)."))
        isfinite(b.p_gen_mw) ||
            push!(diags, DCPowerFlowDiagnostic(:nonfinite_value, b.id, "Bus $(b.id) p_gen_mw must be finite."))
        isfinite(b.p_load_mw) ||
            push!(diags, DCPowerFlowDiagnostic(:nonfinite_value, b.id, "Bus $(b.id) p_load_mw must be finite."))
        isfinite(b.g_shunt_mw) ||
            push!(diags, DCPowerFlowDiagnostic(:nonfinite_value, b.id, "Bus $(b.id) g_shunt_mw must be finite."))
        isfinite(b.reference_angle_deg) ||
            push!(diags, DCPowerFlowDiagnostic(:nonfinite_value, b.id, "Bus $(b.id) reference_angle_deg must be finite."))
        (isfinite(b.slack_weight) && b.slack_weight >= 0.0) ||
            push!(diags, DCPowerFlowDiagnostic(:invalid_slack_weight, b.id, "Bus $(b.id) slack_weight must be finite and non-negative."))
    end

    branch_ids = Set{String}()
    closed_edges = Tuple{Int,Int}[]
    for (k, br) in enumerate(c.branches)
        if isempty(strip(br.id))
            push!(diags, DCPowerFlowDiagnostic(:invalid_branch_id, "", "Branch at index $k has empty id."))
        elseif br.id in branch_ids
            push!(diags, DCPowerFlowDiagnostic(:duplicate_branch_id, br.id, "Duplicate branch id $(br.id)."))
        else
            push!(branch_ids, br.id)
        end
        has_from = haskey(bus_idx, br.from_bus)
        has_to = haskey(bus_idx, br.to_bus)
        has_from || push!(diags, DCPowerFlowDiagnostic(:unknown_bus, br.id, "Branch $(br.id) references unknown from_bus $(br.from_bus)."))
        has_to || push!(diags, DCPowerFlowDiagnostic(:unknown_bus, br.id, "Branch $(br.id) references unknown to_bus $(br.to_bus)."))
        if has_from && has_to && br.from_bus == br.to_bus
            push!(diags, DCPowerFlowDiagnostic(:self_loop_branch, br.id, "Branch $(br.id) connects bus $(br.from_bus) to itself."))
        end
        (isfinite(br.x_pu) && br.x_pu != 0.0) ||
            push!(diags, DCPowerFlowDiagnostic(:zero_or_nonfinite_reactance, br.id, "Branch $(br.id) x_pu must be finite and nonzero."))
        (isfinite(br.tap_ratio) && br.tap_ratio > 0.0) ||
            push!(diags, DCPowerFlowDiagnostic(:invalid_tap_ratio, br.id, "Branch $(br.id) tap_ratio must be finite and positive."))
        isfinite(br.phase_shift_deg) ||
            push!(diags, DCPowerFlowDiagnostic(:nonfinite_value, br.id, "Branch $(br.id) phase_shift_deg must be finite."))
        if br.rating_mw !== nothing && (!isfinite(br.rating_mw) || br.rating_mw <= 0.0)
            push!(diags, DCPowerFlowDiagnostic(:invalid_rating, br.id, "Branch $(br.id) rating_mw must be finite and positive when specified."))
        end
        if br.closed && has_from && has_to && br.from_bus != br.to_bus
            push!(closed_edges, (bus_idx[br.from_bus], bus_idx[br.to_bus]))
        end
    end

    if isempty(diags) && !isempty(c.buses)
        _, islands = _connected_components(length(c.buses), closed_edges)
        for (isl_id, comp) in enumerate(islands)
            slacks = [c.buses[i].id for i in comp if c.buses[i].bus_type === :slack]
            if isempty(slacks)
                if c.settings.island_policy === :allow_deenergized_zero_injection &&
                   length(comp) == 1 &&
                   c.buses[comp[1]].p_gen_mw == 0.0 &&
                   c.buses[comp[1]].p_load_mw == 0.0 &&
                   c.buses[comp[1]].g_shunt_mw == 0.0
                    continue
                end
                push!(
                    diags,
                    DCPowerFlowDiagnostic(
                        :missing_slack,
                        c.buses[comp[1]].id,
                        "Island $isl_id ($(length(comp)) buses) has no :slack reference bus.",
                    ),
                )
            elseif length(slacks) > 1
                push!(
                    diags,
                    DCPowerFlowDiagnostic(
                        :multiple_slacks_in_island,
                        slacks[2],
                        "Island $isl_id has multiple :slack angle-reference buses: $(join(slacks, ", ")). Use slack_weight for distributed slack.",
                    ),
                )
            end
        end
    end

    return diags
end

function validate_physical_dc_case(c::PhysicalDCNetworkCase)::Vector{DCPowerFlowDiagnostic}
    diags = DCPowerFlowDiagnostic[]
    isempty(strip(c.revision)) &&
        push!(diags, DCPowerFlowDiagnostic(:invalid_revision, "", "Case revision must not be empty."))
    c.settings.max_iterations > 0 ||
        push!(diags, DCPowerFlowDiagnostic(:invalid_settings, "", "max_iterations must be positive."))
    c.settings.max_active_set_iterations > 0 ||
        push!(diags, DCPowerFlowDiagnostic(:invalid_settings, "", "max_active_set_iterations must be positive."))
    (isfinite(c.settings.current_tolerance_a) && c.settings.current_tolerance_a > 0.0) ||
        push!(diags, DCPowerFlowDiagnostic(:invalid_tolerance, "", "current_tolerance_a must be finite and positive."))
    (isfinite(c.settings.power_tolerance_w) && c.settings.power_tolerance_w > 0.0) ||
        push!(diags, DCPowerFlowDiagnostic(:invalid_tolerance, "", "power_tolerance_w must be finite and positive."))
    (isfinite(c.settings.voltage_tolerance_v) && c.settings.voltage_tolerance_v > 0.0) ||
        push!(diags, DCPowerFlowDiagnostic(:invalid_tolerance, "", "voltage_tolerance_v must be finite and positive."))
    (isfinite(c.settings.min_voltage_pu) && 0.0 < c.settings.min_voltage_pu < 1.0) ||
        push!(diags, DCPowerFlowDiagnostic(:invalid_settings, "", "min_voltage_pu must be in (0, 1)."))
    isempty(c.buses) &&
        push!(diags, DCPowerFlowDiagnostic(:empty_network, "", "Physical DC case requires at least one bus."))

    bus_idx = Dict{String,Int}()
    for (i, b) in enumerate(c.buses)
        if isempty(strip(b.id))
            push!(diags, DCPowerFlowDiagnostic(:invalid_bus_id, "", "Bus at index $i has empty id."))
        elseif haskey(bus_idx, b.id)
            push!(diags, DCPowerFlowDiagnostic(:duplicate_bus_id, b.id, "Duplicate bus id $(b.id)."))
        else
            bus_idx[b.id] = i
        end
        (isfinite(b.nominal_v) && b.nominal_v > 0.0) ||
            push!(diags, DCPowerFlowDiagnostic(:invalid_nominal_v, b.id, "Bus $(b.id) nominal_v must be finite and positive."))
        b.bus_type in (:slack, :power, :droop) ||
            push!(diags, DCPowerFlowDiagnostic(:invalid_bus_type, b.id, "Bus $(b.id) has unsupported bus_type $(b.bus_type)."))
        (isfinite(b.v_spec_v) && b.v_spec_v > 0.0) ||
            push!(diags, DCPowerFlowDiagnostic(:invalid_v_spec, b.id, "Bus $(b.id) v_spec_v must be finite and positive."))
        isfinite(b.p_gen_w) ||
            push!(diags, DCPowerFlowDiagnostic(:nonfinite_value, b.id, "Bus $(b.id) p_gen_w must be finite."))
        isfinite(b.p_load_w) ||
            push!(diags, DCPowerFlowDiagnostic(:nonfinite_value, b.id, "Bus $(b.id) p_load_w must be finite."))
        (isfinite(b.g_shunt_s) && b.g_shunt_s >= 0.0) ||
            push!(diags, DCPowerFlowDiagnostic(:invalid_shunt, b.id, "Bus $(b.id) g_shunt_s must be finite and non-negative."))
        all(isfinite, (b.zip_z, b.zip_i, b.zip_p)) ||
            push!(diags, DCPowerFlowDiagnostic(:nonfinite_value, b.id, "Bus $(b.id) ZIP shares must be finite."))
        if isfinite(b.zip_z) && isfinite(b.zip_i) && isfinite(b.zip_p)
            abs((b.zip_z + b.zip_i + b.zip_p) - 1.0) <= 1.0e-9 ||
                push!(diags, DCPowerFlowDiagnostic(:invalid_zip_shares, b.id, "Bus $(b.id) ZIP shares must sum to 1.0."))
        end
        if b.bus_type === :droop
            (isfinite(b.droop_v_per_w) && b.droop_v_per_w > 0.0) ||
                push!(diags, DCPowerFlowDiagnostic(:invalid_droop, b.id, "Droop bus $(b.id) requires finite droop_v_per_w > 0."))
        else
            (isfinite(b.droop_v_per_w) && b.droop_v_per_w >= 0.0) ||
                push!(diags, DCPowerFlowDiagnostic(:invalid_droop, b.id, "Bus $(b.id) droop_v_per_w must be finite and non-negative."))
        end
        (!isnan(b.p_min_w) && !isnan(b.p_max_w) && b.p_min_w <= b.p_max_w) ||
            push!(diags, DCPowerFlowDiagnostic(:invalid_power_limits, b.id, "Bus $(b.id) requires p_min_w <= p_max_w."))
    end

    branch_ids = Set{String}()
    closed_edges = Tuple{Int,Int}[]
    zero_r_edges = Tuple{Int,Int,String}[]
    for (k, br) in enumerate(c.branches)
        if isempty(strip(br.id))
            push!(diags, DCPowerFlowDiagnostic(:invalid_branch_id, "", "Branch at index $k has empty id."))
        elseif br.id in branch_ids
            push!(diags, DCPowerFlowDiagnostic(:duplicate_branch_id, br.id, "Duplicate branch id $(br.id)."))
        else
            push!(branch_ids, br.id)
        end
        br.kind in (:line, :cable, :dc_dc_converter, :breaker) ||
            push!(diags, DCPowerFlowDiagnostic(:invalid_branch_kind, br.id, "Branch $(br.id) has unsupported kind $(br.kind)."))
        has_from = haskey(bus_idx, br.from_bus)
        has_to = haskey(bus_idx, br.to_bus)
        has_from || push!(diags, DCPowerFlowDiagnostic(:unknown_bus, br.id, "Branch $(br.id) references unknown from_bus $(br.from_bus)."))
        has_to || push!(diags, DCPowerFlowDiagnostic(:unknown_bus, br.id, "Branch $(br.id) references unknown to_bus $(br.to_bus)."))
        if has_from && has_to && br.from_bus == br.to_bus
            push!(diags, DCPowerFlowDiagnostic(:self_loop_branch, br.id, "Branch $(br.id) connects bus $(br.from_bus) to itself."))
        end
        if br.kind === :breaker
            (isfinite(br.r_ohm) && br.r_ohm >= 0.0) ||
                push!(diags, DCPowerFlowDiagnostic(:invalid_resistance, br.id, "Breaker $(br.id) r_ohm must be finite and >= 0."))
            (isfinite(br.voltage_ratio) && br.voltage_ratio == 1.0) ||
                push!(diags, DCPowerFlowDiagnostic(:invalid_voltage_ratio, br.id, "Breaker $(br.id) requires voltage_ratio == 1.0."))
        elseif br.kind === :dc_dc_converter
            (isfinite(br.r_ohm) && br.r_ohm > 0.0) ||
                push!(diags, DCPowerFlowDiagnostic(:invalid_resistance, br.id, "DC-DC converter $(br.id) r_ohm must be finite and > 0."))
            (isfinite(br.voltage_ratio) && br.voltage_ratio > 0.0) ||
                push!(diags, DCPowerFlowDiagnostic(:invalid_voltage_ratio, br.id, "DC-DC converter $(br.id) voltage_ratio must be finite and > 0."))
        else
            (isfinite(br.r_ohm) && br.r_ohm > 0.0) ||
                push!(diags, DCPowerFlowDiagnostic(:invalid_resistance, br.id, "Branch $(br.id) r_ohm must be finite and > 0."))
            (isfinite(br.voltage_ratio) && br.voltage_ratio == 1.0) ||
                push!(diags, DCPowerFlowDiagnostic(:invalid_voltage_ratio, br.id, "Line/cable $(br.id) requires voltage_ratio == 1.0."))
        end
        if br.ampacity_a !== nothing && (!isfinite(br.ampacity_a) || br.ampacity_a <= 0.0)
            push!(diags, DCPowerFlowDiagnostic(:invalid_rating, br.id, "Branch $(br.id) ampacity_a must be finite and > 0 when specified."))
        end
        if br.closed && has_from && has_to && br.from_bus != br.to_bus
            u, v = bus_idx[br.from_bus], bus_idx[br.to_bus]
            push!(closed_edges, (u, v))
            if br.r_ohm == 0.0
                push!(zero_r_edges, (u, v, br.id))
            end
        end
    end

    if isempty(diags) && !isempty(c.buses)
        # Check zero-impedance breaker cycles and conflicting slack voltages across ideal breakers
        parent = collect(1:length(c.buses))
        find_root(x) = (while parent[x] != x; parent[x] = parent[parent[x]]; x = parent[x]; end; x)
        for (u, v, bid) in zero_r_edges
            ru, rv = find_root(u), find_root(v)
            if ru == rv
                push!(
                    diags,
                    DCPowerFlowDiagnostic(
                        :zero_impedance_loop,
                        bid,
                        "Closed zero-resistance breaker $(bid) closes a zero-impedance loop; branch current distribution is indeterminate.",
                    ),
                )
            else
                parent[ru] = rv
            end
        end
        groups = Dict{Int,Vector{Int}}()
        for i in eachindex(c.buses)
            r = find_root(i)
            push!(get!(groups, r, Int[]), i)
        end
        for grp in values(groups)
            slacks = [c.buses[i] for i in grp if c.buses[i].bus_type === :slack]
            if length(slacks) > 1
                v0 = slacks[1].v_spec_v
                for s in slacks[2:end]
                    if abs(s.v_spec_v - v0) > 1.0e-12 * max(1.0, v0)
                        push!(
                            diags,
                            DCPowerFlowDiagnostic(
                                :inconsistent_voltage_sources,
                                s.id,
                                "Ideal closed breaker connects slack buses $(slacks[1].id) ($(v0) V) and $(s.id) ($(s.v_spec_v) V) with conflicting voltages.",
                            ),
                        )
                    else
                        push!(
                            diags,
                            DCPowerFlowDiagnostic(
                                :indeterminate_slack_short,
                                s.id,
                                "Ideal closed breaker directly shorts slack buses $(slacks[1].id) and $(s.id) with zero resistance; breaker current is physically indeterminate.",
                            ),
                        )
                    end
                end
            end
        end

        _, islands = _connected_components(length(c.buses), closed_edges)
        for (isl_id, comp) in enumerate(islands)
            has_ref = any(i -> c.buses[i].bus_type === :slack || c.buses[i].bus_type === :droop, comp)
            if !has_ref
                push!(
                    diags,
                    DCPowerFlowDiagnostic(
                        :missing_voltage_reference,
                        c.buses[comp[1]].id,
                        "DC island $isl_id ($(length(comp)) buses) has no :slack or :droop voltage reference bus.",
                    ),
                )
            end
        end
    end

    return diags
end

# ---------------------------------------------------------------------------
# Failure Constructors
# ---------------------------------------------------------------------------

function _ac_failure(
    c::ACLinearizedPowerFlowCase,
    status::Symbol,
    diags::Vector{DCPowerFlowDiagnostic},
)::ACLinearizedPowerFlowResult
    return ACLinearizedPowerFlowResult(
        c.revision,
        ac_linearized_signature(c),
        AC_LINEARIZED_CONTRACT_VERSION,
        :StaticPhasor,
        :LinearizedACApproximation,
        c.base_mva,
        c.frequency_hz,
        status,
        diags,
        ac_linearized_assumptions(),
        ACLinearizedBusResult[],
        ACLinearizedBranchResult[],
        ACLinearizedIslandSummary[],
        NaN,
        NaN,
        nothing,
        0,
        0,
    )
end

function _dc_failure(
    c::PhysicalDCNetworkCase,
    status::Symbol,
    diags::Vector{DCPowerFlowDiagnostic};
    iterations::Int = 0,
    active_set_iterations::Int = 0,
)::PhysicalDCNetworkResult
    return PhysicalDCNetworkResult(
        c.revision,
        physical_dc_signature(c),
        PHYSICAL_DC_CONTRACT_VERSION,
        :StaticDCNetwork,
        :NonlinearResistiveDC,
        status,
        iterations,
        active_set_iterations,
        diags,
        physical_dc_assumptions(),
        PhysicalDCBusResult[],
        PhysicalDCBranchResult[],
        PhysicalDCIslandSummary[],
        NaN,
        NaN,
        NaN,
        NaN,
        NaN,
        NaN,
        NaN,
    )
end

# ---------------------------------------------------------------------------
# Public Entry Points & Explicit Cross-Formulation Refusal
# ---------------------------------------------------------------------------

function _has_capability(cap_id::Symbol, representation::Symbol, fidelity::Symbol, ver::VersionNumber)::Bool
    return any(AIMORA.solver_capabilities()) do cap
        cap.id === cap_id &&
        cap.representation === representation &&
        cap.fidelity === fidelity &&
        cap.version == ver
    end
end

"""
    run_ac_linearized_power_flow(case::ACLinearizedPowerFlowCase)

Validate `case`, prepare the sparse AC linearized ("DC") power-flow runtime via the
active production solver backend, and execute the solve. Returns
`SolverUnavailableResult` when no compatible solver backend is active.
"""
function run_ac_linearized_power_flow(case::ACLinearizedPowerFlowCase)
    snapshot = deepcopy(case)
    diags = validate_ac_linearized_case(snapshot)
    isempty(diags) || return _ac_failure(snapshot, :invalid_input, diags)
    if !_has_capability(
        :ac_linearized_power_flow,
        :StaticPhasor,
        :LinearizedACApproximation,
        AC_LINEARIZED_CONTRACT_VERSION,
    )
        return AIMORA.SolverUnavailableResult(
            :run_ac_linearized_power_flow,
            :ac_linearized_power_flow,
            :open_core,
            "Activate a solver backend supporting :ac_linearized_power_flow v$(AC_LINEARIZED_CONTRACT_VERSION).",
        )
    end
    prepared = AIMORA.prepare_study(snapshot, AC_LINEARIZED_POWER_FLOW_STUDY)
    prepared isa AIMORA.SolverUnavailableResult && return prepared
    return AIMORA.execute_study!(prepared)
end

function run_ac_linearized_power_flow(::PhysicalDCNetworkCase)
    throw(ArgumentError(
        "PhysicalDCNetworkCase models physical DC circuit physics and cannot be solved " *
        "by run_ac_linearized_power_flow; call run_physical_dc_power_flow instead.",
    ))
end

"""
    compute_ac_linearized_ptdf(case::ACLinearizedPowerFlowCase)

Convenience wrapper that executes the AC linearized power flow with `compute_ptdf = true`.
"""
function compute_ac_linearized_ptdf(case::ACLinearizedPowerFlowCase)
    updated = ACLinearizedPowerFlowCase(
        case.revision,
        case.base_mva,
        case.frequency_hz,
        case.buses,
        case.branches,
        ACLinearizedPowerFlowSettings(
            case.settings.island_policy,
            case.settings.tolerance_pu,
            true,
        ),
    )
    return run_ac_linearized_power_flow(updated)
end

"""
    run_physical_dc_power_flow(case::PhysicalDCNetworkCase)

Validate `case`, prepare the sparse nonlinear physical DC network runtime via the
active production solver backend, and execute the solve. Returns
`SolverUnavailableResult` when no compatible solver backend is active.
"""
function run_physical_dc_power_flow(case::PhysicalDCNetworkCase)
    snapshot = deepcopy(case)
    diags = validate_physical_dc_case(snapshot)
    isempty(diags) || return _dc_failure(snapshot, :invalid_input, diags)
    if !_has_capability(
        :physical_dc_power_flow,
        :StaticDCNetwork,
        :NonlinearResistiveDC,
        PHYSICAL_DC_CONTRACT_VERSION,
    )
        return AIMORA.SolverUnavailableResult(
            :run_physical_dc_power_flow,
            :physical_dc_power_flow,
            :open_core,
            "Activate a solver backend supporting :physical_dc_power_flow v$(PHYSICAL_DC_CONTRACT_VERSION).",
        )
    end
    prepared = AIMORA.prepare_study(snapshot, PHYSICAL_DC_POWER_FLOW_STUDY)
    prepared isa AIMORA.SolverUnavailableResult && return prepared
    return AIMORA.execute_study!(prepared)
end

function run_physical_dc_power_flow(::ACLinearizedPowerFlowCase)
    throw(ArgumentError(
        "ACLinearizedPowerFlowCase models the AC linearized approximation and cannot be " *
        "solved by run_physical_dc_power_flow; call run_ac_linearized_power_flow instead.",
    ))
end

end
