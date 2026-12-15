using ..SimulationRuns: SimulationAdapter

export circuit_simulation, converter_simulation

"""
Prepare a user circuit and its verified continuation adapter. Signatures must
bind the input deck, model data and numerical settings. For hybrid execution
supply a factory that configures a fresh workspace, plus the task and event
program hashes. Native portable snapshot rules apply on every restoration.
"""
function circuit_simulation(prepared::PreparedEMTStudy;
    project_signature_sha256, model_signature_sha256, settings_signature_sha256,
    hybrid_factory=nothing, task_program_signature_sha256=nothing,
    event_program_signature_sha256=nothing)
    workspace = EMTStudyWorkspace(prepared)
    inputs = (; project_signature_sha256, model_signature_sha256, settings_signature_sha256)
    provenance = "AIMORA circuit continuation"
    if hybrid_factory === nothing
        isnothing(task_program_signature_sha256) && isnothing(event_program_signature_sha256) ||
            throw(ArgumentError("task and event programs require a hybrid factory"))
        workspace.ready = false
        workspace.execution_mode = :monolithic
        runtime = workspace.runtime
        context = runtime.context
        if context.step_index == 0
            if runtime.steady_state_initial_sample === nothing
                _advance_prepared_emt_step!(runtime)
            else
                _apply_due_series_rlc_alterations!(context)
                _apply_steady_state_initial_sample!(context, runtime.steady_state_initial_sample,
                    runtime.steady_state_initial_output_values)
                context.step_index = 1
                context.t_s = min(1, context.step_count) * context.dt_s
            end
        end
        advance = function (w)
            _advance_prepared_emt_step!(w.runtime)
            return true
        end
        restore = path -> read_portable_emt_workspace_snapshot(path, prepared; inputs...).workspace
        return _circuit_adapter(workspace, inputs, provenance, advance, restore)
    end
    program = (; inputs..., task_program_signature_sha256, event_program_signature_sha256)
    hybrid = hybrid_factory(workspace)
    hybrid.workspace === workspace || error("hybrid factory returned a different circuit")
    workspace.ready = false
    _emt_hybrid_initialize!(hybrid)
    advance_hybrid = h -> (advance_emt_hybrid_step!(h); true)
    restore_hybrid = path -> read_portable_emt_hybrid_snapshot(path, prepared;
        hybrid_factory, program...).integrator
    return _circuit_adapter(hybrid, program, provenance, advance_hybrid, restore_hybrid)
end

function _circuit_adapter(initial, inputs, provenance, advance, restore)
    capture = state -> capture_portable_emt_snapshot(state; inputs..., provenance)
    model = bytes2hex(_emt_initialization_state_digest(inputs))
    save = (path, state) -> write_portable_emt_snapshot(path, capture(state))
    inspect = function (state)
        descriptor = portable_snapshot_descriptor(capture(state))
        return descriptor.metadata.accepted_step, descriptor.content_sha256
    end
    return (; initial, adapter=SimulationAdapter("emt.portable.v1", model, advance,
        save, restore, inspect))
end

function _converter_checkpoint_state(integrator::ExtendedVSCIntegrator)
    runtime = integrator.runtime
    return (_extended_vsc_runtime_checkpoint(runtime), runtime.parameters,
            runtime.plant_request, runtime.boundary_plan, _extended_vsc_task_states(integrator))
end

function _converter_checkpoint_state(integrator::ThreePhaseVSCIntegrator)
    return (integrator.runtime, _three_phase_vsc_task_states(integrator))
end

function _converter_inspect(integrator)
    integrator.failed && throw(ArgumentError("terminally failed converter"))
    r = integrator.recorder
    n = r.write_index
    n == integrator.accepted_step_index + 1 || error("inconsistent converter trace cursor")
    trace = map(fieldnames(typeof(r))) do name
        values = getfield(r, name)
        values isa AbstractMatrix && return values[:, 1:n]
        values isa AbstractVector && return values[1:n]
        return values
    end
    scheduler = integrator.scheduler
    count(t -> t === integrator.controller_task, scheduler.tasks) == 1 ||
        throw(ArgumentError("detached converter controller"))
    for (index, task) in pairs(integrator.pwm_tasks)
        count(t -> t === task, scheduler.tasks) == 1 ||
            throw(ArgumentError("detached converter PWM task"))
        terminal = integrator isa ExtendedVSCIntegrator ? :leg : :phase
        getfield(task.duty, terminal) == getfield(task.write, terminal) == index ||
            throw(ArgumentError("converter PWM terminal mismatch"))
    end
    witness = (_converter_checkpoint_state(integrator), scheduler, trace, integrator.completed)
    return integrator.accepted_step_index, bytes2hex(_emt_initialization_state_digest(witness))
end

"""Use the native converter checkpoint and the chosen integration method without fallback."""
function converter_simulation(initial::ExtendedVSCIntegrator; certified_filter_flow=false)
    identity(s) = bytes2hex(_emt_initialization_state_digest((
        s.runtime.parameters, s.runtime.plant_request, certified_filter_flow)))
    model = identity(initial)
    inspect = function (state)
        state isa ExtendedVSCIntegrator && identity(state) == model ||
            throw(ArgumentError("extended converter model mismatch"))
        return _converter_inspect(state)
    end
    step = state -> advance_extended_vsc!(state; certified_filter_flow)
    return SimulationAdapter("vsc.extended.v1", model, step, write_extended_vsc_checkpoint,
        read_extended_vsc_checkpoint, inspect)
end

function converter_simulation(initial::Union{ThreePhaseVSCIntegrator,CausalThreePhaseVSCIntegrator})
    identity(s) = bytes2hex(_emt_initialization_state_digest((
        _three_phase_vsc_state(s).runtime.parameters, s isa CausalThreePhaseVSCIntegrator)))
    model = identity(initial)
    inspect = function (state)
        identity(state) == model || throw(ArgumentError("converter model or control route mismatch"))
        return _converter_inspect(_three_phase_vsc_state(state))
    end
    return SimulationAdapter("vsc.three_phase.v1", model, advance_three_phase_vsc!,
        write_three_phase_vsc_checkpoint, read_three_phase_vsc_checkpoint,
        inspect)
end

export battery_simulation

function _battery_inspect(study::BatteryTransient)
    _check_battery_network_history(study)
    route = study.inverter
    index, witness = _converter_inspect(_battery_integrator(route))
    history = route isa ExtendedVSCIntegrator ? nothing : route.history[]
    transfer = route isa _AffineCollocationBatteryInverter ?
        (route.imported_step, route.certificate) : nothing
    state = (witness, history, transfer, study.pack, study.precharge, study.reversal_step,
             study.discharge_request, _battery_network_method(route))
    return index, bytes2hex(_emt_initialization_state_digest(state))
end

"""Use the battery owner's strict producer and network history checks, including at reversal."""
function battery_simulation(initial::BatteryTransient)
    identity(s) = bytes2hex(_emt_initialization_state_digest((s.pack, s.precharge,
        s.reversal_step, s.discharge_request, _battery_integrator(s.inverter).runtime.parameters,
        _battery_network_method(s.inverter))))
    model = identity(initial)
    inspect = function (state)
        identity(state) == model || throw(ArgumentError("battery model or route mismatch"))
        return _battery_inspect(state)
    end
    step = function (study)
        route = _battery_integrator(study.inverter)
        next = Base.checked_add(route.accepted_step_index, 1)
        run_battery_transient!(study; stop_time_s=next * route.runtime.parameters.timestep_s)
        return route.accepted_step_index == next
    end
    return SimulationAdapter("battery.native.v1", model, step,
        write_battery_transient_checkpoint, read_battery_transient_checkpoint, inspect)
end

export machine_simulation

function _machine_inspect(w::_SynchronousMachineDeckWorkspace)
    _validate_emt_checkpoint_workspace(w)
    return w.accepted_step, bytes2hex(_emt_initialization_state_digest(w))
end

"""Continue a detailed Type 59 workspace from a positive accepted step."""
function machine_simulation(initial::_SynchronousMachineDeckWorkspace)
    _validate_emt_checkpoint_workspace(initial)
    deck = deepcopy(initial.parsed)
    step = function (w)
        evaluate_emt_study!(w; through_step=Base.checked_add(w.accepted_step, 1))
        return true
    end
    return SimulationAdapter("machine.detailed.v1", _emt_checkpoint_topology_fingerprint(initial),
        step, write_emt_checkpoint, path -> read_emt_checkpoint(path, deck), _machine_inspect)
end
