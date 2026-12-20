export SlackShare, SlackPolicy, PVSetpoint, DispatchCase, DispatchResult, dispatched_feeder
const DISPATCH_CONTRACT=v"0.1.0"

struct SlackShare
    id::String
    fraction::Float64
    function SlackShare(id::AbstractString,fraction::Real)
        fraction isa Bool && throw(ArgumentError("Require numeric fraction"))
        new(id,fraction)
    end
end

"""Split a signed change in generation (W) between the grid and named generators.
Grid export into the feeder is positive. Each generator clips to [0,Pmax].
The grid retains a positive participation fraction and unlimited real power.
"""
struct SlackPolicy
    schedule_w::Float64
    grid_fraction::Float64
    shares::Vector{SlackShare}
    function SlackPolicy(schedule::Real,grid::Real,shares::Vector{SlackShare})
        any(x->x isa Bool,(schedule,grid)) && throw(ArgumentError("Require numeric grid settings"))
        new(schedule,grid,shares)
    end
end

"""Target RMS voltage across one generator leg. Positive var raises voltage
in the supported domain. At an unattainable target the corresponding reactive
limit binds. VA and current ratings remain hard feasibility checks."""
struct PVSetpoint
    id::String
    target_v::Float64
    function PVSetpoint(id::AbstractString,target::Real)
        target isa Bool && throw(ArgumentError("Require numeric voltage"))
        new(id,target)
    end
end

"""Distributed active balance at one fixed grid phasor set, with optional
local voltage control by one generator. Other generators hold their var.
Requires feasible electrical trial points and a monotone control response.
"""
struct DispatchCase{T<:Union{GenerationTree,MeshedFeeder{<:GenerationTree}}}
    feeder::T
    policy::SlackPolicy
    control::Union{Nothing,PVSetpoint}
end
generation(c::DispatchCase)=c.feeder isa MeshedFeeder ? c.feeder.feeder : c.feeder
network_case(c::DispatchCase)=network_case(c.feeder)
signature(c::DispatchCase)=AIMORA.PhysicalParameters.digest((
    :dispatch,DISPATCH_CONTRACT,signature(c.feeder),c.policy,c.control))

function validate_case(c::DispatchCase)
    errors=validate_case(c.feeder)
    isempty(errors) || return errors
    p=c.policy
    ids=Set(g.id for g in generation(c).generators)
    if !(isfinite(p.schedule_w) && positive(p.grid_fraction) && !isempty(ids) &&
            length(ids)==length(p.shares) && ids==Set(s.id for s in p.shares) &&
            all(s->nonnegative(s.fraction),p.shares) &&
            abs(p.grid_fraction+sum(s.fraction for s in p.shares)-1)<=8eps())
        push!(errors,Diagnostic(:participation,network_case(c).grid_id,
            "Require finite schedule, positive grid fraction and one nonnegative share per generator summing with grid to one"))
    end
    pv=c.control
    if !isnothing(pv) && !(pv.id in ids && positive(pv.target_v))
        push!(errors,Diagnostic(:voltage_control,pv.id,"Require known generator and positive RMS voltage"))
    end
    errors
end

struct DispatchResult
    signature::String
    status::Symbol
    diagnostics::Vector{Diagnostic}
    change_w::Float64
    control_var::Union{Nothing,Float64}
    mode::Symbol
    point::Union{Nothing,FourWireResult}
    output_digest::String
    function DispatchResult(signature,status,diagnostics,change,control,mode,point)
        fields=Tuple{fieldtypes(DispatchResult)[1:7]...}
        data=convert(fields,(signature,status,diagnostics,change,control,mode,point))
        new(data...,output_identity(data))
    end
end
failure(c::DispatchCase,status,errors)=DispatchResult(signature(c),status,errors,0.,nothing,:unresolved,nothing)
intact(r::DispatchResult)=r.output_digest==output_identity((r.signature,r.status,r.diagnostics,
    r.change_w,r.control_var,r.mode,r.point))

function dispatch_setting(c::DispatchCase,change,q)
    shares=Dict(s.id=>s.fraction for s in c.policy.shares)
    base=generation(c)
    gens=PQGenerator[]
    for g in base.generators
        p=clamp(g.p_w+shares[g.id]*change,0.,g.p_max_w)
        var=!isnothing(c.control) && g.id==c.control.id ? q : g.q_var
        push!(gens,PQGenerator(g.id,g.bus,g.phase,g.return_conductor,p,var,g.p_max_w,
            g.q_min_var,g.q_max_var,g.rating_va,g.current_limit_a))
    end
    tree=GenerationTree(deepcopy(base.feeder),gens)
    c.feeder isa MeshedFeeder ? MeshedFeeder(tree,deepcopy(c.feeder.ties)) : tree
end

function dispatch_grid(c,r)
    id=network_case(c).grid_id*".terminal"
    -sum(real(t.power_va) for t in r.terminals if t.id==id)
end
function dispatch_voltage(g,r)
    v(k)=only(t.voltage_v for t in r.terminals if t.id==g.id*".terminal" && t.conductor==k)
    abs(v(g.phase)-v(g.return_conductor))
end

function current_result(c::DispatchCase,r::DispatchResult)
    r.status===:converged && !isnothing(r.point) && intact(r) && signature(c)==r.signature &&
        isempty(validate_case(c)) && isfinite(r.change_w) || return false
    pv=c.control
    q=r.control_var
    if isnothing(pv)
        isnothing(q) && r.mode===:fixed_q || return false
    else
        isnothing(q) && return false
    end
    current_result(dispatch_setting(c,r.change_w,q),r.point) || return false
    abs(dispatch_grid(c,r.point)-(c.policy.schedule_w+c.policy.grid_fraction*r.change_w))<=1e-6 || return false
    isnothing(pv) && return true
    g=only(g for g in generation(c).generators if g.id==pv.id)
    err=dispatch_voltage(g,r.point)-pv.target_v
    (r.mode===:voltage && abs(err)<=1e-8) ||
        (r.mode===:lower_q && q==g.q_min_var && err>=0) ||
        (r.mode===:upper_q && q==g.q_max_var && err<=0)
end

"""Return a detached fixed case for terminal loading reports."""
function dispatched_feeder(c::DispatchCase,r::DispatchResult)
    current_result(c,r) || throw(ArgumentError("Require a current dispatch result"))
    dispatch_setting(c,r.change_w,r.control_var)
end
