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
