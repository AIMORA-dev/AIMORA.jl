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

# Older backends accept the outer generation, mesh and dispatch contracts but
# cannot construct transformer ports inside the generation case.
needs_winding_generation(c) = false
needs_winding_generation(c::GenerationTree) = c.feeder isa WindingTree
needs_winding_generation(c::Union{MeshedFeeder,DispatchCase}) = needs_winding_generation(c.feeder)

function AIMORA.prepare_study(c::Union{GenerationTree,MeshedFeeder,DispatchCase},study)
    if needs_winding_generation(c) && !any(AIMORA.solver_capabilities()) do cap
            cap.id === FOUR_WIRE_STUDY.id && cap.representation === :phase_domain &&
                cap.fidelity === :winding_generation && cap.version == WINDING_GENERATION_CONTRACT
        end
        return AIMORA.SolverUnavailableResult(:prepare_study,FOUR_WIRE_STUDY.id,:open_core,
            "Activate a backend supporting generation on transformer feeders")
    end
    invoke(AIMORA.prepare_study,Tuple{Any,Any},c,study)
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
