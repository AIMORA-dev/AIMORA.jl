module PowerFlowStudy

using ..StudyCore
import ..AIMORA
using SHA: sha256

export POWER_FLOW_STUDY, run_power_flow, BalancedCase, Bus, Grid, Load, Branch,
       Cable, Breaker, Transformer, Diagnostic, OperatingPointResult, BusResult,
       BranchResult, TerminalResult, validate_case

const RADIAL_CONTRACT = v"0.1.0"

const POWER_FLOW_STUDY = StudyDescriptor(
    :power_flow, "AC balanced power flow", :static, :prototype, "src/studies/power_flow.jl",
)

"""Nominal line-to-line RMS voltage, used as the local voltage base."""
struct Bus
    id::String
    nominal_kv::Float64
end

"""Fixed positive-sequence slack. Angle is the phase A reference in degrees."""
struct Grid
    id::String
    bus::String
    voltage_pu::Float64
    angle_deg::Float64
end

"""Total three-phase constant demand. Positive reactive power means inductive."""
struct Load
    id::String
    bus::String
    p_kw::Float64
    q_kvar::Float64
end

abstract type Branch end

"""Equal parallel circuits with per-phase impedance and per-circuit ampacity.
R is supplied at the stated temperature. Nothing means an as-given resistance
with unknown temperature. No temperature correction or shunt is inferred.
"""
struct Cable <: Branch
    id::String
    from::String
    to::String
    length_km::Float64
    r_ohm_km::Float64
    x_ohm_km::Float64
    temperature_c::Union{Nothing,Float64}
    circuits::Int
    ampacity_a::Float64
    closed::Bool
    model::Symbol
end

"""Ideal three-pole switch. Rating is continuous RMS current per phase."""
struct Breaker <: Branch
    id::String
    from::String
    to::String
    rating_a::Float64
    closed::Bool
end

"""Fixed primary to secondary two-winding series model. Shift is LV minus HV.
uk_ratio is a fraction. loss_kw is the three-phase load loss corrected to
test_temperature_c at test_mva. No excitation or core, ground or neutral model.
"""
struct Transformer <: Branch
    id::String
    from::String
    to::String
    hv_kv::Float64
    lv_kv::Float64
    rating_mva::Float64
    vector_group::Symbol
    shift_deg::Float64
    tap_side::Symbol
    tap_ratio::Float64
    test_mva::Float64
    test_temperature_c::Float64
    uk_ratio::Float64
    loss_kw::Float64
    model::Symbol
end

"""One revision of a radial ABC network with a common three-phase MVA base."""
struct BalancedCase
    revision::String
    frequency_hz::Float64
    base_mva::Float64
    phases::Symbol
    buses::Vector{Bus}
    grids::Vector{Grid}
    loads::Vector{Load}
    branches::Vector{Branch}
end

struct Diagnostic
    code::Symbol
    id::String
    message::String
end

struct BusResult
    id::String
    island::String
    voltage_kv::Float64
    angle_deg::Float64
end

struct BranchResult
    id::String
    from_port::String
    to_port::String
    closed::Bool
    p_loss_kw::Float64
    q_loss_kvar::Float64
    loading_percent::Float64
end

"""Line RMS amperes and signed total three-phase power entering the asset."""
struct TerminalResult
    id::String
    bus::String
    current_a::Float64
    p_kw::Float64
    q_kvar::Float64
end

struct OperatingPointResult
    revision::String
    signature::String
    status::Symbol
    diagnostics::Vector{Diagnostic}
    iterations::Int
    mismatch_pu::Union{Nothing,Float64}
    buses::Vector{BusResult}
    branches::Vector{BranchResult}
    terminals::Vector{TerminalResult}
    output_digest::String
    function OperatingPointResult(revision,signature,status,diagnostics,iterations,mismatch,buses,branches,terminals)
        # Bind the stored values after the conversions of the nine-argument constructor.
        fields = Tuple{fieldtypes(OperatingPointResult)[1:9]...}
        data = convert(fields, (revision,signature,status,diagnostics,iterations,mismatch,buses,branches,terminals))
        new(data...,output_identity(data))
    end
end

# Keep type names independent of imports in the caller's Main module.
identity_repr(x) = repr(x; context=(:limit=>false, :module=>Base))
output_identity(data) = bytes2hex(sha256(identity_repr(data)))
intact(r::OperatingPointResult) = r.output_digest == output_identity((r.revision,r.signature,
    r.status,r.diagnostics,r.iterations,r.mismatch_pu,r.buses,r.branches,r.terminals))

closed(x::Union{Cable,Breaker}) = x.closed
closed(::Transformer) = true
roles(::Cable) = ("from", "to")
roles(::Breaker) = ("incoming", "outgoing")
roles(::Transformer) = ("primary", "secondary")
positive(x) = isfinite(x) && x > 0
nonnegative(x) = isfinite(x) && x >= 0
temperature(x) = isfinite(x) && x >= -273.15

function validate_branch!(issue, x::Cable)
    x.model === :series_only || issue(:unsupported_model, x.id, "Declare series-only cable")
    positive(x.length_km) && nonnegative(x.r_ohm_km) && nonnegative(x.x_ohm_km) &&
        positive(hypot(x.r_ohm_km, x.x_ohm_km)) ||
        issue(:invalid_impedance, x.id, "Check length and positive-sequence series impedance")
    x.circuits > 0 && positive(x.ampacity_a) && positive(x.circuits*x.ampacity_a) ||
        issue(:invalid_rating, x.id, "Require circuit count and per-circuit ampacity")
    isnothing(x.temperature_c) || temperature(x.temperature_c) ||
        issue(:invalid_temperature, x.id, "Invalid cable operating temperature")
end

function validate_branch!(issue, x::Breaker)
    positive(x.rating_a) || issue(:invalid_rating, x.id, "Require breaker current rating")
end

function validate_branch!(issue, x::Transformer)
    x.model === :series_only && x.vector_group === :Yy0 && iszero(x.shift_deg) &&
        x.tap_side === :primary && x.tap_ratio == 1 ||
        issue(:unsupported_model, x.id, "Require Yy0, zero shift, nominal primary tap and series-only model")
    positive(x.lv_kv) && positive(x.hv_kv) && x.hv_kv > x.lv_kv &&
        positive(x.rating_mva) && positive(x.test_mva) && temperature(x.test_temperature_c) ||
        issue(:invalid_rating, x.id, "Check winding voltages, ratings and test temperature")
    nonnegative(x.loss_kw) && positive(x.uk_ratio) && x.uk_ratio > x.loss_kw / (1000*x.test_mva) ||
        issue(:invalid_impedance, x.id, "Require positive leakage reactance on the stated test base")
end

"""Validate model inputs and topology before numerical execution."""
function validate_case(c::BalancedCase)
    errors = Diagnostic[]
    issue(code, id, msg) = push!(errors, Diagnostic(code, id, msg))
    positive(c.frequency_hz) && positive(c.base_mva) && positive(1000*c.base_mva) ||
        issue(:invalid_base, c.revision, "Require positive frequency and total MVA base")
    c.phases === :ABC || issue(:unsupported_phases, c.revision, "Require ABC positive sequence")
    isempty(strip(c.revision)) && issue(:missing_revision, c.revision, "Supply scenario revision")
    isempty(c.buses) && issue(:missing_bus, c.revision, "Supply at least one bus")
    seen = Set{String}()
    for group in (c.buses, c.grids, c.loads, c.branches), a in group
        isempty(strip(a.id)) && issue(:missing_id, a.id, "Missing asset or bus ID")
        a.id in seen && issue(:duplicate_id, a.id, "Duplicate asset or bus ID")
        push!(seen, a.id)
    end
    kv = Dict(b.id => b.nominal_kv for b in c.buses)
    for b in c.buses
        positive(b.nominal_kv) || issue(:invalid_voltage, b.id, "Require nominal kV LL RMS")
    end
    for group in (c.grids, c.loads), x in group
        haskey(kv, x.bus) || issue(:unknown_bus, x.id, "Unknown terminal bus $(x.bus)")
    end
    for x in c.grids
        positive(x.voltage_pu) && isfinite(x.angle_deg) ||
            issue(:invalid_slack, x.id, "Require finite angle and positive slack voltage")
    end
    for x in c.loads
        nonnegative(x.p_kw) && isfinite(x.q_kvar) ||
            issue(:invalid_demand, x.id, "Require nonnegative kW and signed kvar")
    end
    for x in c.branches
        if !(x isa Union{Cable,Breaker,Transformer})
            issue(:unsupported_model, x.id, "Unsupported branch")
            continue
        end
        validate_branch!(issue, x)
        if !haskey(kv, x.from) || !haskey(kv, x.to)
            issue(:unknown_bus, x.id, "Resolve both branch ends")
            continue
        end
        x.from == x.to && issue(:self_loop, x.id, "Identical branch ends")
        if x isa Transformer
            (kv[x.from],kv[x.to]) == (x.hv_kv,x.lv_kv) ||
                issue(:voltage_mismatch, x.id, "Check primary and secondary bases")
        elseif kv[x.from] != kv[x.to]
            issue(:voltage_mismatch, x.id, "Both ends require the same kV base")
        end
    end
    isempty(errors) || return errors

    # A closed forest has a unique current through each ideal breaker.
    parent = Dict(b.id => b.id for b in c.buses)
    function root(k)
        while parent[k] != k
            parent[k] = parent[parent[k]]
            k = parent[k]
        end
        return k
    end
    for x in c.branches
        if !closed(x)
            continue
        end
        a, b = root(x.from), root(x.to)
        a == b && issue(:loop, x.id, "Closed mesh outside radial scope")
        parent[b] = a
    end
    sources = Set{String}()
    for g in c.grids
        island = root(g.bus)
        island in sources && issue(:multiple_slacks, g.id, "Only one slack per island")
        push!(sources, island)
    end
    for b in c.buses
        root(b.id) in sources || issue(:unsupplied_bus, b.id, "Island has no slack")
    end
    if any(d -> d.code === :unsupplied_bus, errors)
        for x in c.branches
            if !closed(x) && xor(root(x.from) in sources, root(x.to) in sources)
                issue(:open_branch, x.id, "Open branch separates an unsupplied island")
            end
        end
    end
    return errors
end

function failure(c, status, diagnostics, iterations=0, mismatch=nothing)
    return OperatingPointResult(c.revision, signature(c), status, diagnostics, iterations,
        mismatch, BusResult[], BranchResult[], TerminalResult[])
end

signature(c::BalancedCase) = bytes2hex(sha256("balanced-radial-v1\n" * identity_repr(c)))

"""Check a converged operating point against its input and original output rows.

Call before displaying a result after an edit. The digest detects mutation of a
constructed result. It cannot authenticate the creator or certify a new solve.
"""
current_result(c::BalancedCase, r::OperatingPointResult) = _current_result(c, r, c.revision)

function _current_result(c, r, revision)
    r.status === :converged && revision == r.revision && intact(r) &&
        signature(c) == r.signature && isempty(validate_case(c))
end

"""Run one snapshot through the active backend. Never returns partial voltages on failure."""
function run_power_flow(c::BalancedCase)
    snapshot = deepcopy(c)
    errors = validate_case(snapshot)
    if !isempty(errors)
        status = all(e -> e.code in (:unsupplied_bus, :open_branch), errors) ?
            :unsupplied : :invalid_input
        return failure(snapshot, status, errors)
    end
    supported = any(AIMORA.solver_capabilities()) do cap
        cap.id === :power_flow && cap.representation === :positive_sequence &&
            cap.fidelity === :radial_slack_pq && cap.version == RADIAL_CONTRACT
    end
    supported || return AIMORA.SolverUnavailableResult(
        :run_power_flow, :power_flow, :open_core,
        "Activate a backend supporting balanced radial slack/PQ version $RADIAL_CONTRACT.",
    )
    prepared = AIMORA.prepare_study(snapshot, POWER_FLOW_STUDY)
    prepared isa AIMORA.SolverUnavailableResult && return prepared
    return AIMORA.execute_study!(prepared)
end

include("four_wire.jl")
include("conductor_tree.jl")
include("zip_loads.jl")
include("capacitor_banks.jl")
include("pq_generation.jl")
include("regulators.jl")
include("tap_control.jl")
include("winding_tree.jl")
include("conductor_ties.jl")
include("dispatch_control.jl")
include("terminal_network.jl")
include("conductor_study.jl")
include("conductor_loading.jl")
include("voltage_unbalance.jl")

end
