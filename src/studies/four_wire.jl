export FOUR_WIRE_STUDY, FourWireCase, PhaseLoad, ConductorTerminal, FourWireResult

const FOUR_WIRE_CONTRACT = v"0.1.0"
const FOUR_WIRE_STUDY = StudyDescriptor(
    :unbalanced_power_flow, "AC conductor power flow", :static, :prototype, "src/studies/four_wire.jl",
)

"""Constant phase-to-neutral demand at the receiving bus. Inductive var positive."""
struct PhaseLoad
    id::String
    phase::Symbol
    p_w::Float64
    q_var::Float64
end

"""Single unreduced ABCN span at the primitive frequency. Source phasors are
earth-referenced RMS volts. Require :solid source N and :isolated receiving N
(no external bond). The declared line shunts remain connected to earth.
"""
struct FourWireCase{T}
    revision::String
    grid_id::String
    from_bus::String
    to_bus::String
    line::T
    source_v::Dict{Symbol,ComplexF64}
    source_neutral::Symbol
    receiving_neutral::Symbol
    loads::Vector{PhaseLoad}
end

"""RMS phasors and VA entering the asset, all referred to earth.
Sum both conductors of a load for its terminal-pair power.
"""
struct ConductorTerminal
    id::String
    bus::String
    conductor::Symbol
    voltage_v::ComplexF64
    current_a::ComplexF64
    power_va::ComplexF64
end

struct FourWireResult
    revision::String
    signature::String
    status::Symbol
    diagnostics::Vector{Diagnostic}
    iterations::Int
    mismatch_a::Union{Nothing,Float64}
    terminals::Vector{ConductorTerminal}
    loss_va::Union{Nothing,ComplexF64}
    output_digest::String
    function FourWireResult(revision,signature,status,diagnostics,iterations,mismatch,terminals,loss)
        fields = Tuple{fieldtypes(FourWireResult)[1:8]...}
        data = convert(fields, (revision,signature,status,diagnostics,iterations,mismatch,terminals,loss))
        new(data...,output_identity(data))
    end
end

intact(r::FourWireResult) = r.output_digest == output_identity((r.revision,r.signature,
    r.status,r.diagnostics,r.iterations,r.mismatch_a,r.terminals,r.loss_va))

export FourWireSpan, BusPhaseLoad, FourWireTree

"""A directed span away from the source. FourWireTree requires :isolated.
ConductorTree also permits :absent for a span without N or :impedance
with a matching NeutralGround at the receiving bus.
"""
struct FourWireSpan{T}
    from_bus::String
    to_bus::String
    line::T
    receiving_neutral::Symbol
end

struct BusPhaseLoad
    bus::String
    load::PhaseLoad
end

"""Energized ABCN tree. Each non-source bus is defined by its sole incoming
span. All voltages refer to earth, with a solid neutral only at the source.
Loads are connected between the named phase and local neutral at non-source buses.
"""
struct FourWireTree{T}
    revision::String
    grid_id::String
    source_bus::String
    source_v::Dict{Symbol,ComplexF64}
    source_neutral::Symbol
    spans::Vector{FourWireSpan{T}}
    loads::Vector{BusPhaseLoad}
end

const TREE_CONTRACT = v"0.1.0"
const ConductorCase = Union{FourWireTree,FourWireCase}

as_tree(c::FourWireTree) = c
as_tree(c::FourWireCase) = FourWireTree(c.revision,c.grid_id,c.from_bus,c.source_v,
    c.source_neutral,[FourWireSpan(c.from_bus,c.to_bus,c.line,c.receiving_neutral)],
    [BusPhaseLoad(c.to_bus,l) for l in c.loads])

signature(c::FourWireTree) = AIMORA.PhysicalParameters.digest((
    TREE_CONTRACT,c.revision,c.grid_id,c.source_bus,sort!(collect(c.source_v);by=first),
    c.source_neutral,c.spans,c.loads))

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
const SpanStudyInput = Union{ConductorCase,ConductorTree,ZIPTree,ShuntTree,GenerationTree,RegulatedTree,WindingTree,MeshedFeeder}
const ConductorStudyInput = Union{SpanStudyInput,TerminalNetwork}

network_case(c) = c
network_case(c::ZIPTree) = c.tree

"""Invalidate solved quantities when an input, primitive or output has changed."""
current_result(c::ConductorStudyInput, r::FourWireResult) =
    _current_result(c, r, network_case(c).revision)
current_result(::BalancedCase, ::FourWireResult) = false
current_result(::ConductorStudyInput, ::OperatingPointResult) = false

signature(c::FourWireCase) = AIMORA.PhysicalParameters.digest((
    FOUR_WIRE_CONTRACT,c.revision,c.grid_id,c.from_bus,c.to_bus,c.line,
    sort!(collect(c.source_v);by=first),c.source_neutral,c.receiving_neutral,c.loads))

validate_case(c::ConductorCase) = validate_tree(ConductorTree(as_tree(c)); four_wire=true)
validate_case(c::ConductorTree) = validate_tree(c; four_wire=false)

function failure(c::ConductorStudyInput,status,errors,iterations=0,mismatch=nothing)
    FourWireResult(network_case(c).revision,signature(c),status,errors,iterations,mismatch,ConductorTerminal[],nothing)
end

function run_power_flow(c::Union{ConductorStudyInput,TapControlCase,DispatchCase})
    snapshot = deepcopy(c)
    errors = validate_case(snapshot)
    isempty(errors) || return failure(snapshot,:invalid_input,errors)
    fidelity, version = if c isa TerminalNetwork
        (:terminal_network,TERMINAL_NETWORK_CONTRACT)
    elseif c isa DispatchCase
        (:dispatch_control, DISPATCH_CONTRACT)
    elseif c isa TapControlCase
        (:tap_control, TAP_CONTROL_CONTRACT)
    elseif c isa MeshedFeeder
        (:meshed_feeder,MESH_CONTRACT)
    elseif c isa WindingTree
        (:winding_tree, WINDING_TREE_CONTRACT)
    elseif c isa RegulatedTree
        (:regulator_tree, REGULATOR_TREE_CONTRACT)
    elseif c isa GenerationTree
        (:generation_tree, GENERATION_TREE_CONTRACT)
    elseif c isa ShuntTree
        (:shunt_tree, SHUNT_TREE_CONTRACT)
    elseif c isa ZIPTree
        (:zip_tree, ZIP_TREE_CONTRACT)
    elseif c isa ConductorTree
        (:conductor_tree, CONDUCTOR_TREE_CONTRACT)
    elseif c isa FourWireTree
        (:four_wire_tree, TREE_CONTRACT)
    else
        (:four_wire_pi, FOUR_WIRE_CONTRACT)
    end
    supported = any(AIMORA.solver_capabilities()) do cap
        # Earlier phase-domain backends shared the balanced study ID.
        cap.id in (FOUR_WIRE_STUDY.id, :power_flow) && cap.representation === :phase_domain &&
            cap.fidelity === fidelity && cap.version == version
    end
    supported || return AIMORA.SolverUnavailableResult(
        :run_power_flow,FOUR_WIRE_STUDY.id,:open_core,"Activate a backend supporting $fidelity $version.")
    prepared = AIMORA.prepare_study(snapshot,FOUR_WIRE_STUDY)
    prepared isa AIMORA.SolverUnavailableResult && return prepared
    return AIMORA.execute_study!(prepared)
end
include("conductor_loading.jl")
include("voltage_unbalance.jl")
