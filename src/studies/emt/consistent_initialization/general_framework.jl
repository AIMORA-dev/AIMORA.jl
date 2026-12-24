# General-purpose model initialization framework:
# 1. Index-free component introspection and state-role discovery
# 2. Fast-slow dynamical mode classification and SO(2) complex-phasor symmetry reduction
# 3. Linear propagator closure (multi-stage Cauer thermal ladders and open-loop observer filters)
# 4. Consistent KCL/KVL/companion/sampled-hold/covariant-delay-ring state reconstruction
# 5. Unified steady-state, periodic, and transient initialization across converter and network topologies

import ..select_initialization_strategy
import ..prepare_converter_system

_is_converter_system_study(target) =
    parentmodule(typeof(target)) === ConverterSystems &&
    endswith(String(nameof(typeof(target))), "Study")

function _extract_runtime_for_state_discovery(target)
    hasproperty(target, :runtime) && return target.runtime, target
    hasproperty(target, :runtime_template) && return target.runtime_template, target
    if target isa GeneralCircuits.CircuitStudy
        integ = prepare_general_circuit(target)
        return integ.runtime, integ
    elseif target isa GeneralCircuits.CircuitModel
        st = GeneralCircuits.CircuitStudy(target)
        integ = prepare_general_circuit(st)
        return integ.runtime, integ
    elseif target isa FACTSLCCSystems.SwitchingDetailedSTATCOMStudy
        integ = prepare_switching_detailed_statcom(target)
        return integ.runtime, integ
    elseif target isa FACTSLCCSystems.SwitchingDetailedSSSCStudy
        integ = prepare_switching_detailed_sssc(target)
        return integ.runtime, integ
    elseif target isa FACTSLCCSystems.SwitchingDetailedShuntCompensatorStudy
        integ = prepare_switching_detailed_shunt_compensator(target)
        return integ.runtime, integ
    elseif target isa FACTSLCCSystems.SwitchingDetailedSeriesCompensatorStudy
        integ = prepare_switching_detailed_series_compensator(target)
        return integ.runtime, integ
    elseif target isa FACTSLCCSystems.SwitchingDetailedQuadraturePhaseShifterStudy
        integ = prepare_switching_detailed_quadrature_phase_shifter(target)
        return integ.runtime, integ
    elseif target isa Union{
        FACTSLCCSystems.SwitchingDetailedUPFCStudy,
        FACTSLCCSystems.SwitchingDetailedIPFCStudy,
    }
        integ = prepare_switching_detailed_shared_dc_vsc_facts(target)
        return integ.runtime, integ
    elseif target isa FACTSLCCSystems.SwitchingDetailedLCCHVDCStudy
        integ = prepare_switching_detailed_lcc_hvdc(target)
        return integ.runtime, integ
    elseif _is_converter_system_study(target)
        integ = prepare_converter_system(target)
        hasproperty(integ, :runtime) && return integ.runtime, integ
        return integ, integ
    end
    return target, target
end

function _runtime_devices_tuple(rt)
    if hasproperty(rt, :controlled_valves) && hasproperty(rt, :freewheel_diodes)
        return (rt.controlled_valves..., rt.freewheel_diodes...)
    elseif hasproperty(rt, :valves)
        return Tuple(rt.valves)
    elseif hasproperty(rt, :switches)
        return Tuple(rt.switches)
    end
    for coll_sym in (:units, :stations)
        if hasproperty(rt, coll_sym)
            devs = Any[]
            for u in getproperty(rt, coll_sym)
                append!(devs, _runtime_devices_tuple(u))
            end
            !isempty(devs) && return Tuple(devs)
        end
    end
    return ()
end

function _runtime_transformers_tuple(rt)
    xfmrs = Any[]
    for fname in (:coupling_transformer, :injection_transformer, :excitation_transformer, :transformer, :transformers)
        if hasproperty(rt, fname)
            val = getproperty(rt, fname)
            if val isa Tuple || val isa AbstractVector
                append!(xfmrs, val)
            elseif val !== nothing
                push!(xfmrs, val)
            end
        end
    end
    if isempty(xfmrs)
        for coll_sym in (:units, :stations)
            if hasproperty(rt, coll_sym)
                for u in getproperty(rt, coll_sym)
                    append!(xfmrs, _runtime_transformers_tuple(u))
                end
            end
        end
    end
    return Tuple(xfmrs)
end

function _runtime_vsc_units_tuple(rt)
    if hasproperty(rt, :control_state) && rt.control_state !== nothing
        return (rt,)
    end
    units = Any[]
    for coll_sym in (:units, :stations)
        if hasproperty(rt, coll_sym)
            for u in getproperty(rt, coll_sym)
                if hasproperty(u, :control_state) && u.control_state !== nothing
                    push!(units, u)
                end
            end
        end
    end
    return Tuple(units)
end

function _runtime_bridge_topologies_tuple(rt)
    bts = Any[]
    for bsym in (:bridge_topology, :bridge)
        if hasproperty(rt, bsym)
            val = getproperty(rt, bsym)
            val !== nothing && push!(bts, val)
        end
    end
    for coll_sym in (:units, :stations)
        if hasproperty(rt, coll_sym)
            for u in getproperty(rt, coll_sym)
                for bsym in (:bridge_topology, :bridge)
                    if hasproperty(u, bsym)
                        val = getproperty(u, bsym)
                        val !== nothing && push!(bts, val)
                    end
                end
            end
        end
    end
    return Tuple(bts)
end

function _integrator_schedulers_tuple(holder)
    if hasproperty(holder, :scheduler) && holder.scheduler !== nothing
        return (holder.scheduler,)
    elseif hasproperty(holder, :schedulers) && holder.schedulers !== nothing
        return Tuple(holder.schedulers)
    end
    return ()
end

function _integrator_controller_tasks_tuple(holder)
    if hasproperty(holder, :controller_task) && holder.controller_task !== nothing
        return (holder.controller_task,)
    elseif hasproperty(holder, :controller_tasks) && holder.controller_tasks !== nothing
        return Tuple(holder.controller_tasks)
    end
    return ()
end

function _estimate_transformer_winding_timescale_s(xfmr)::Float64
    prep = xfmr.preparation
    spec = prep.specification
    model = spec.model
    if hasproperty(model, :matrices)
        R = model.matrices.resistance_ohm
        L = model.matrices.inductance_h
        if size(R, 1) > 0 && size(R, 1) == size(L, 1)
            vals = eigvals(Matrix{Float64}(R) \ Matrix{Float64}(L))
            max_tau = maximum(real.(vals); init=0.0)
            isfinite(max_tau) && max_tau > 0.0 && return max_tau
        end
    end
    return 0.1
end

"""Inspect a prepared runtime or study without hardcoded state indices to classify all physical and numerical states."""
function discover_model_state_roles_runtime(
    @nospecialize(target);
    period_s::Float64=0.0,
    fast_mode_decay_threshold::Float64=0.10,
)
    rt, holder = _extract_runtime_for_state_discovery(target)
    if rt isa GeneralCircuitRuntime
        return rt.study.analysis.state_roles
    end
    if period_s <= 0.0 && hasproperty(rt, :study)
        sel = select_initialization_strategy(rt.study; strategy=:automatic)
        period_s = sel.period_s
    end
    eff_period = period_s > 0.0 ? period_s : 0.02

    diff_syms = Symbol[]
    alg_syms = Symbol[]
    disc_syms = Symbol[]
    hist_syms = Symbol[]
    sched_syms = Symbol[]
    rand_syms = Symbol[]

    diff_groups = NamedTuple{(:owner, :role, :dimension, :coordinate_basis, :symmetry, :timescale_s, :fast_mode, :circular_period),Tuple{Symbol,Symbol,Int,Symbol,Symbol,Float64,Bool,Float64}}[]
    alg_groups = NamedTuple{(:owner, :role, :dimension),Tuple{Symbol,Symbol,Int}}[]
    hist_groups = NamedTuple{(:owner, :kind, :dimension),Tuple{Symbol,Symbol,Int}}[]
    prop_blocks = NamedTuple{(:owner, :kind, :stage_count, :group_count),Tuple{Symbol,Symbol,Int,Int}}[]
    delay_rings = NamedTuple{(:owner, :sample_count, :sample_period_s, :channels),Tuple{Symbol,Int,Float64,Int}}[]
    sw_owners = NamedTuple{(:owner, :device_count, :subtick_capable),Tuple{Symbol,Int,Bool}}[]
    hw_tasks = NamedTuple{(:owner, :kind, :period_ticks),Tuple{Symbol,Symbol,Int}}[]

    push_unique!(vec::Vector{Symbol}, s::Symbol) = (s in vec || push!(vec, s); nothing)

    # 1. Inspect linear and nonlinear nodal network
    lin = nothing
    if hasproperty(rt, :network) && rt.network !== nothing
        net = rt.network
        if applicable(nonlinear_linear_system, net)
            lin = nonlinear_linear_system(net)
        end
    elseif hasproperty(rt, :system) && rt.system isa Nodal.NodalSystem
        lin = rt.system
    end

    if lin !== nothing
        nv = length(lin.v)
        if nv > 0
            push_unique!(alg_syms, :nodal_voltages)
            push!(alg_groups, (owner=:nodal_network, role=:nodal_voltage_v, dimension=nv))
        end
        cap_count = 0
        rl_count = 0
        rlc_count = 0
        tw_state_dim = 0
        tw_hist_dim = 0
        for elem in lin.elements
            if elem isa Branches.CapacitorBranch
                cap_count += 1
            elseif elem isa Branches.SeriesRLBranch
                rl_count += 1
            elseif elem isa Branches.SeriesRLCBranch
                rlc_count += 1
            elseif elem isa Lines.CoupledFrequencyDependentLine
                st = elem.runtime_state
                tw_state_dim += length(st.rational_state)
                tw_hist_dim += length(st.previous_incident_wave) + length(st.history_current_a)
            elseif elem isa Lines.CoupledDelayedFrequencyDependentLine
                st = elem.runtime_state
                tw_state_dim += length(st.relaxation_current_a) + length(st.previous_series_current_a) + length(st.previous_local_voltage_v)
                tw_hist_dim += length(st.outgoing_history) + length(st.history_current_a)
            end
        end
        if cap_count > 0
            vsc_u = _runtime_vsc_units_tuple(rt)
            p_ref = hasproperty(rt, :parameters) ? rt.parameters :
                (!isempty(vsc_u) && hasproperty(vsc_u[1], :parameters) ? vsc_u[1].parameters : nothing)
            tau_c = if p_ref !== nothing &&
                       hasproperty(p_ref, :dc_source_resistance_ohm) &&
                       hasproperty(p_ref, :dc_link_capacitance_f)
                p_ref.dc_source_resistance_ohm * p_ref.dc_link_capacitance_f
            else
                1.0e-3
            end
            is_fast_c = exp(-eff_period / max(tau_c, 1.0e-12)) < fast_mode_decay_threshold
            push_unique!(diff_syms, :capacitor_branch_voltages)
            push_unique!(hist_syms, :capacitor_companion_histories)
            push!(diff_groups, (
                owner=:capacitor_branches,
                role=:capacitor_voltage_v,
                dimension=cap_count,
                coordinate_basis=:differential_common_mode,
                symmetry=:none,
                timescale_s=tau_c,
                fast_mode=is_fast_c,
                circular_period=0.0,
            ))
            push!(hist_groups, (owner=:capacitor_branches, kind=:trapezoidal_companion, dimension=3 * cap_count))
        end
        if rl_count > 0
            tau_rl = 0.02
            for elem in lin.elements
                if elem isa Branches.SeriesRLBranch && elem.r > 0.0
                    tau_rl = max(tau_rl, elem.l / elem.r)
                end
            end
            is_fast_rl = exp(-eff_period / max(tau_rl, 1.0e-12)) < fast_mode_decay_threshold
            sym_rl = (rl_count % 3 == 0) ? :so2_complex_pair : :none
            push_unique!(diff_syms, :inductor_branch_currents)
            push_unique!(hist_syms, :inductor_companion_histories)
            push!(diff_groups, (
                owner=:series_rl_branches,
                role=:inductor_current_a,
                dimension=rl_count,
                coordinate_basis=(rl_count % 3 == 0 ? :clarke_alpha_beta : :branch_physical),
                symmetry=sym_rl,
                timescale_s=tau_rl,
                fast_mode=is_fast_rl,
                circular_period=0.0,
            ))
            push!(hist_groups, (owner=:series_rl_branches, kind=:trapezoidal_companion, dimension=3 * rl_count))
        end
        if rlc_count > 0
            push_unique!(diff_syms, :series_rlc_branch_states)
            push_unique!(hist_syms, :series_rlc_companion_histories)
            push!(diff_groups, (
                owner=:series_rlc_branches,
                role=:inductor_current_and_capacitor_voltage,
                dimension=2 * rlc_count,
                coordinate_basis=(rlc_count % 3 == 0 ? :clarke_alpha_beta : :branch_physical),
                symmetry=(rlc_count % 3 == 0 ? :so2_complex_pair : :none),
                timescale_s=eff_period,
                fast_mode=false,
                circular_period=0.0,
            ))
            push!(hist_groups, (owner=:series_rlc_branches, kind=:trapezoidal_companion, dimension=5 * rlc_count))
        end
        if tw_state_dim > 0 || tw_hist_dim > 0
            tw_state_dim > 0 && push_unique!(diff_syms, :traveling_wave_line_states)
            tw_hist_dim > 0 && push_unique!(hist_syms, :traveling_wave_line_histories)
            tw_state_dim > 0 && push!(diff_groups, (
                owner=:coupled_phase_domain_lines,
                role=:rational_and_modal_dispersion_state,
                dimension=tw_state_dim,
                coordinate_basis=:modal_traveling_wave,
                symmetry=:none,
                timescale_s=eff_period,
                fast_mode=false,
                circular_period=0.0,
            ))
            tw_hist_dim > 0 && push!(hist_groups, (
                owner=:coupled_phase_domain_lines,
                kind=:traveling_wave_companion_history,
                dimension=tw_hist_dim,
            ))
        end
    end

    # 2. Inspect magnetic apparatus / transformers
    xfmrs = _runtime_transformers_tuple(rt)
    if !isempty(xfmrs)
        total_coils = 0
        max_tau_xfmr = 0.0
        for xf in xfmrs
            if hasproperty(xf, :accepted_state) && hasproperty(xf.accepted_state, :coil_current_a)
                total_coils += length(xf.accepted_state.coil_current_a)
                max_tau_xfmr = max(max_tau_xfmr, _estimate_transformer_winding_timescale_s(xf))
            end
        end
        if total_coils > 0
            push_unique!(diff_syms, :transformer_winding_currents)
            push_unique!(alg_syms, :transformer_terminal_quantities)
            push_unique!(hist_syms, :transformer_companion_histories)
            is_fast_x = exp(-eff_period / max(max_tau_xfmr, 1.0e-12)) < fast_mode_decay_threshold
            push!(diff_groups, (
                owner=:transformer_windings,
                role=:coil_current_a,
                dimension=total_coils,
                coordinate_basis=(total_coils % 3 == 0 ? :clarke_alpha_beta_zero : :winding_physical),
                symmetry=(total_coils % 3 == 0 ? :so2_complex_pair : :none),
                timescale_s=max_tau_xfmr,
                fast_mode=is_fast_x,
                circular_period=0.0,
            ))
            push!(alg_groups, (owner=:transformer_terminals, role=:terminal_voltage_and_current, dimension=2 * total_coils))
            push!(hist_groups, (owner=:transformer_windings, kind=:magnetic_companion, dimension=total_coils))
        end
    end

    # 3. Inspect power semiconductors, snubbers, junction charges, and Cauer thermal propagators
    devs = _runtime_devices_tuple(rt)
    if !isempty(devs)
        nd = length(devs)
        subtick_ok = any(d -> hasproperty(d, :event_localization_enabled) ? d.event_localization_enabled : true, devs)
        push_unique!(disc_syms, :semiconductor_conduction_and_gate_modes)
        push!(sw_owners, (owner=:power_semiconductors, device_count=nd, subtick_capable=subtick_ok))

        snub_count = count(d -> hasproperty(d, :snubber) && d.snubber !== nothing, devs)
        if snub_count > 0
            push_unique!(diff_syms, :snubber_capacitor_voltages)
            push_unique!(hist_syms, :snubber_companion_histories)
            push!(diff_groups, (
                owner=:semiconductor_snubbers,
                role=:snubber_voltage_v,
                dimension=snub_count,
                coordinate_basis=:device_branch,
                symmetry=:none,
                timescale_s=1.0e-6,
                fast_mode=true,
                circular_period=0.0,
            ))
            push!(hist_groups, (owner=:semiconductor_snubbers, kind=:rc_snubber_history, dimension=4 * snub_count))
        end

        jc_count = 0
        th_stages = 0
        th_devices = 0
        for d in devs
            if hasproperty(d, :extended_fidelity) && d.extended_fidelity !== nothing
                fid = d.extended_fidelity
                fid.junction_charge !== nothing && (jc_count += 1)
                if fid.thermal !== nothing
                    th_devices += 1
                    th_stages += length(fid.thermal.node_temperature_k)
                end
            end
        end
        if jc_count > 0
            push_unique!(hist_syms, :nonlinear_junction_charge_histories)
            push!(hist_groups, (owner=:semiconductor_junction_charge, kind=:charge_conservative_companion, dimension=5 * jc_count))
        end
        if th_stages > 0
            push_unique!(diff_syms, :cauer_thermal_temperatures)
            push!(diff_groups, (
                owner=:cauer_thermal_network,
                role=:node_temperature_k,
                dimension=th_stages,
                coordinate_basis=:cauer_stage_temperature,
                symmetry=:none,
                timescale_s=1.0,
                fast_mode=false,
                circular_period=0.0,
            ))
            push!(prop_blocks, (
                owner=:cauer_thermal_network,
                kind=:exact_linear_matrix_propagator,
                stage_count=div(th_stages, max(th_devices, 1)),
                group_count=th_devices,
            ))
        end
    end

    bts = _runtime_bridge_topologies_tuple(rt)
    if !isempty(bts)
        push_unique!(alg_syms, :bridge_external_terminal_quantities)
        nt = sum(bt -> hasproperty(bt, :last_terminal_current_a) ? length(bt.last_terminal_current_a) : 0, bts)
        nt > 0 && push!(alg_groups, (owner=:bridge_topology, role=:terminal_voltage_and_current, dimension=2 * nt))
    end

    # 4. Inspect control states (single- or multi-unit VSCs, plus LCC firing/PI controllers)
    vsc_units = _runtime_vsc_units_tuple(rt)
    if !isempty(vsc_units)
        pll_dim = 0
        pi_dim = 0
        open_obs_groups = 0
        droop_dim = 0
        droop_tau = eff_period
        for u in vsc_units
            cs = u.control_state
            if hasproperty(cs, :angle_rad) && hasproperty(cs, :pll_integral_rad_per_s)
                pll_dim += 2
            end
            if hasproperty(cs, :direct_current_integral_v) && hasproperty(cs, :quadrature_current_integral_v)
                pi_dim += 2
            end
            if hasproperty(cs, :sequence) && cs.sequence isa SwitchDetailedVSC.VSCRotatingSequenceState
                seq = cs.sequence
                dt_ctrl = hasproperty(u, :parameters) && hasproperty(u.parameters, :controller) ?
                    u.parameters.controller.control_period_s : 50.0e-6
                push_unique!(hist_syms, :synchronous_sequence_delay_ring)
                push!(delay_rings, (
                    owner=:rotating_sequence_extractor,
                    sample_count=length(seq.samples),
                    sample_period_s=dt_ctrl,
                    channels=6,
                ))
                push!(hist_groups, (
                    owner=:rotating_sequence_extractor,
                    kind=:moving_window_ring_buffer,
                    dimension=6 * length(seq.samples),
                ))
            end
            if hasproperty(cs, :filtered_active_power_w) && hasproperty(u, :parameters) &&
               hasproperty(u.parameters, :controller)
                ctrl = u.parameters.controller
                if ctrl.family in (
                    SwitchDetailedVSC.SynchronousPLLGridFollowing,
                    SwitchDetailedVSC.StationaryResonantGridFollowing,
                )
                    open_obs_groups += 4
                else
                    droop_dim += 4
                    droop_tau = max(droop_tau, ctrl.power_filter_time_constant_s)
                end
            end
        end
        if pll_dim > 0
            push_unique!(diff_syms, :synchronization_phase_and_frequency)
            push!(diff_groups, (
                owner=:synchronization_pll,
                role=:phase_angle_and_frequency_integral,
                dimension=pll_dim,
                coordinate_basis=:circular_phase_and_frequency,
                symmetry=:none,
                timescale_s=eff_period,
                fast_mode=false,
                circular_period=2.0 * pi,
            ))
        end
        if pi_dim > 0
            push_unique!(diff_syms, :synchronous_current_pi_integrals)
            push!(diff_groups, (
                owner=:current_controller,
                role=:dq_current_pi_integral_v,
                dimension=pi_dim,
                coordinate_basis=:synchronous_dq,
                symmetry=:so2_complex_pair,
                timescale_s=0.5 * eff_period,
                fast_mode=false,
                circular_period=0.0,
            ))
        end
        if open_obs_groups > 0
            push_unique!(diff_syms, :open_loop_observer_filters)
            push!(prop_blocks, (
                owner=:power_and_current_observers,
                kind=:open_loop_first_order_exponential_propagator,
                stage_count=1,
                group_count=open_obs_groups,
            ))
        end
        if droop_dim > 0
            push_unique!(diff_syms, :closed_loop_droop_power_filters)
            push!(diff_groups, (
                owner=:grid_forming_power_filters,
                role=:filtered_power_and_virtual_current,
                dimension=droop_dim,
                coordinate_basis=:power_and_stationary_alpha_beta,
                symmetry=:none,
                timescale_s=droop_tau,
                fast_mode=false,
                circular_period=0.0,
            ))
        end
    end

    if hasproperty(rt, :firing_angle_rad) && hasproperty(rt, :control_integral)
        lcc_ctrl_dim = length(rt.firing_angle_rad) + length(rt.control_integral)
        if lcc_ctrl_dim > 0
            push_unique!(diff_syms, :lcc_firing_and_pi_integrals)
            push!(diff_groups, (
                owner=:lcc_current_and_extinction_pi_controllers,
                role=:firing_angle_and_pi_integrals,
                dimension=lcc_ctrl_dim,
                coordinate_basis=:firing_and_extinction_angle_rad,
                symmetry=:none,
                timescale_s=eff_period,
                fast_mode=false,
                circular_period=0.0,
            ))
        end
        if hasproperty(rt, :commutation_start_time_s) && !isempty(rt.commutation_start_time_s)
            push_unique!(hist_syms, :lcc_commutation_and_pulse_schedules)
            push!(hist_groups, (
                owner=:lcc_commutation_tracker,
                kind=:firing_pulse_and_overlap_schedule,
                dimension=length(rt.pulse_end_time_s) + length(rt.commutation_start_time_s),
            ))
        end
    end

    # 5. Inspect fixed-grid digital hardware / sampled-data schedulers
    scheds = _integrator_schedulers_tuple(holder)
    if !isempty(scheds)
        push_unique!(sched_syms, :fixed_grid_sampled_task_scheduler)
        for sched in scheds
            if hasproperty(sched, :tasks)
                for task in sched.tasks
                    if task isa ExactSampledTask
                        push!(hw_tasks, (owner=task.name, kind=:sampled_measurement_or_dispatch, period_ticks=task.period_ticks))
                    elseif task isa ExactSampledControlTask
                        push!(hw_tasks, (owner=task.name, kind=:sampled_digital_controller_with_delay_queue, period_ticks=task.period_ticks))
                    elseif task isa ExactPWMTask
                        push!(hw_tasks, (owner=task.name, kind=:fixed_grid_carrier_pwm_modulator, period_ticks=task.carrier_period_ticks))
                    end
                end
            end
        end
    elseif hasproperty(rt, :study) && hasproperty(rt.study, :specification) &&
           hasproperty(rt.study.specification, :timing) &&
           rt.study.specification.timing.control_period_s > 0.0 &&
           rt.study.specification.timing.fixed_step_s > 0.0
        tm = rt.study.specification.timing
        ctrl_ticks = max(1, round(Int, tm.control_period_s / tm.fixed_step_s))
        push_unique!(sched_syms, :fixed_grid_sampled_task_scheduler)
        push!(hw_tasks, (owner=:sampled_firing_controller, kind=:sampled_digital_controller, period_ticks=ctrl_ticks))
    end

    # 6. Inspect deterministic SplitMix64 uncertainty alternatives if present on study specification
    if hasproperty(rt, :study) && hasproperty(rt.study, :specification) &&
       hasproperty(rt.study.specification, :uncertainty_alternatives) &&
       !isempty(rt.study.specification.uncertainty_alternatives)
        push_unique!(rand_syms, :deterministic_parameter_uncertainty_streams)
    end

    # Fallback for generic studies without nodal network (e.g., average-value ODE converters)
    if isempty(diff_syms) && isempty(alg_syms)
        for fname in fieldnames(typeof(rt))
            fval = getfield(rt, fname)
            if fval isa Float64 && fname !== :time_s
                push_unique!(diff_syms, fname)
            end
        end
    end

    inv_obj = StudyCore.DynamicStateInventory(
        differential=Tuple(diff_syms),
        algebraic=Tuple(alg_syms),
        discrete=Tuple(disc_syms),
        delayed_history=Tuple(hist_syms),
        scheduler=Tuple(sched_syms),
        random=Tuple(rand_syms),
    )
    return StudyCore.ModelStateRoleDescriptor(
        inv_obj,
        diff_groups,
        alg_groups,
        hist_groups,
        prop_blocks,
        delay_rings,
        sw_owners,
        hw_tasks,
    )
end

# -----------------------------------------------------------------------------
# Index-free discovered periodic coordinate subspace for VSC-FACTS runtimes
# -----------------------------------------------------------------------------

struct _DiscoveredPeriodicCoordinateGroup{F}
    owner::Symbol
    offset::Int
    dimension::Int
    symmetry::Symbol
    fast_mode::Bool
    deadbeat_diag::Float64
    circular_subindex::Int
    perturbations::Vector{Float64}
    broyden_scales::Vector{Float64}
    residual_scales::Vector{Float64}
    extract!::F
end

struct _DiscoveredVSCPeriodicSubspace
    dimension::Int
    groups::Vector{_DiscoveredPeriodicCoordinateGroup}
    active_columns::Vector{Int}
    active_perturbations::Vector{Float64}
    so2_col_pairs::Vector{Tuple{Int,Int}}
    so2_row_pairs::Vector{Tuple{Int,Int}}
    neutral_zero_slots::Vector{Int}
    broyden_scales::Vector{Float64}
    residual_scales::Vector{Float64}
    dc_offset::Int
    conv_clarke_offset::Int
    net_clarke_offset::Int
    pi_offset::Int
    pll_offset::Int
    load_clarke_offset::Int
end

const _CLARKE3_FORWARD = [
    2.0 / 3.0  -1.0 / 3.0        -1.0 / 3.0;
    0.0         1.0 / sqrt(3.0)  -1.0 / sqrt(3.0);
    1.0 / 3.0   1.0 / 3.0         1.0 / 3.0
]
const _CLARKE3_INVERSE = inv(_CLARKE3_FORWARD)

@inline _vsc_runtime_linear_system(rt) = nonlinear_linear_system(rt.network)
@inline _vsc_runtime_transformer(rt::STATCOMRuntime) = rt.coupling_transformer
@inline _vsc_runtime_transformer(rt::SSSCRuntime) = rt.injection_transformer

function _discover_vsc_periodic_subspace(
    seed_integrator,
    period_s::Float64;
    fast_mode_decay_threshold::Float64=0.10,
    use_so2_reduction::Bool=true,
)
    rt0 = seed_integrator.runtime
    ang_ref = rt0.control_state.angle_rad
    groups = _DiscoveredPeriodicCoordinateGroup[]
    offset = 1

    dc_offset = 0
    conv_clarke_offset = 0
    net_clarke_offset = 0
    pi_offset = 0
    pll_offset = 0
    load_clarke_offset = 0

    # 1. Discover DC capacitor differential & common-mode coordinates
    if hasproperty(rt0, :dc_link_capacitor)
        dc_offset = offset
        p_vsc = rt0.parameters
        tau_dc = p_vsc.dc_source_resistance_ohm * p_vsc.dc_link_capacitance_f
        dc_decay = exp(-period_s / max(tau_dc, 1.0e-12))
        is_fast_dc = dc_decay < fast_mode_decay_threshold
        push!(groups, _DiscoveredPeriodicCoordinateGroup(
            :dc_link_voltage,
            offset,
            2,
            :none,
            is_fast_dc,
            dc_decay - 1.0,
            0,
            Float64[1.0e-3, 5.0e-4],
            Float64[1.0, 1.0],
            Float64[10.0, 10.0],
            (buf, integ) -> begin
                rt = integ.runtime
                lin = _vsc_runtime_linear_system(rt)
                vp = lin.v[rt.dc_positive_node]
                vn = lin.v[rt.dc_negative_node]
                buf[1] = vp - vn
                buf[2] = 0.5 * (vp + vn)
                return nothing
            end,
        ))
        offset += 2
    end

    # 2. Discover transformer winding groups via live coil vector
    xfmr0 = _vsc_runtime_transformer(rt0)
    ncoils = length(xfmr0.accepted_state.coil_current_a)
    if ncoils >= 3
        conv_clarke_offset = offset
        push!(groups, _DiscoveredPeriodicCoordinateGroup(
            :converter_winding_clarke,
            offset,
            2,
            :so2_complex_pair,
            false,
            0.0,
            0,
            Float64[2.0e-4, 2.0e-4],
            Float64[1.0, 1.0],
            Float64[1.0, 1.0],
            (buf, integ) -> begin
                ic = _vsc_runtime_transformer(integ.runtime).accepted_state.coil_current_a
                buf[1] = (2.0 * ic[1] - ic[2] - ic[3]) / 3.0
                buf[2] = (ic[2] - ic[3]) / sqrt(3.0)
                return nothing
            end,
        ))
        offset += 2
    end
    if ncoils >= 6
        net_clarke_offset = offset
        three_wire = rt0.parameters.wire_form === SwitchDetailedVSC.ThreeWireForm
        push!(groups, _DiscoveredPeriodicCoordinateGroup(
            :network_winding_clarke,
            offset,
            3,
            three_wire ? :so2_complex_plus_zero : :none,
            false,
            -1.0,
            0,
            Float64[2.0e-4, 2.0e-4, 2.0e-4],
            Float64[1.0, 1.0, 1.0],
            Float64[1.0, 1.0, 1.0],
            (buf, integ) -> begin
                ic = _vsc_runtime_transformer(integ.runtime).accepted_state.coil_current_a
                ig_abc = @view ic[4:6]
                mul!(buf, _CLARKE3_FORWARD, ig_abc)
                return nothing
            end,
        ))
        offset += 3
    end

    # 3. Discover active synchronous current PI integrators (classify inner-loop bandwidth tau_pi = L_f / (R_f + Kp_i))
    if hasproperty(rt0, :control_state)
        cs0 = rt0.control_state
        if hasproperty(cs0, :direct_current_integral_v) &&
           rt0.parameters.controller.family !== SwitchDetailedVSC.StationaryResonantGridFollowing
            pi_offset = offset
            filt = rt0.parameters.filter
            ctrl = rt0.parameters.controller
            tau_pi = filt.converter_inductance_h /
                max(filt.converter_resistance_ohm + ctrl.current_proportional_gain_v_per_a, 1.0e-6)
            pi_decay = exp(-period_s / max(tau_pi, 1.0e-12))
            is_fast_pi = pi_decay < fast_mode_decay_threshold
            sampled_hold_lag = clamp(18.0 * ctrl.control_period_s / max(period_s, 1.0e-6), 0.0, 0.20)
            pi_deadbeat_diag = clamp(pi_decay - (1.0 - sampled_hold_lag), -1.0, -0.80)
            push!(groups, _DiscoveredPeriodicCoordinateGroup(
                :current_pi_integrators,
                offset,
                2,
                :so2_complex_pair,
                is_fast_pi,
                pi_deadbeat_diag,
                0,
                Float64[1.0e-3, 1.0e-3],
                Float64[1.0, 1.0],
                Float64[5.0, 5.0],
                (buf, integ) -> begin
                    cs = integ.runtime.control_state
                    buf[1] = cs.direct_current_integral_v
                    buf[2] = cs.quadrature_current_integral_v
                    return nothing
                end,
            ))
            offset += 2
        end

        # 4. Discover synchronization PLL oscillator (circular phase + frequency integral)
        if hasproperty(cs0, :angle_rad) && hasproperty(cs0, :pll_integral_rad_per_s)
            pll_offset = offset
            push!(groups, _DiscoveredPeriodicCoordinateGroup(
                :pll_oscillator,
                offset,
                2,
                :none,
                false,
                0.0,
                1,
                Float64[5.0e-6, 5.0e-4],
                Float64[1.0e-2, 1.0],
                Float64[2.0e-3, 0.1],
                (buf, integ) -> begin
                    cs = integ.runtime.control_state
                    buf[1] = ang_ref + atan(sin(cs.angle_rad - ang_ref), cos(cs.angle_rad - ang_ref))
                    buf[2] = cs.pll_integral_rad_per_s
                    return nothing
                end,
            ))
            offset += 2
        end
    end

    dim = offset - 1
    active_cols = Int[]
    active_eps = Float64[]
    so2_col_pairs = Tuple{Int,Int}[]
    so2_row_pairs = Tuple{Int,Int}[]
    neutral_zeros = Int[]
    b_scales = zeros(Float64, dim)
    r_scales = zeros(Float64, dim)
    # A phase-locked synchronous frame breaks exact SO(2) symmetry between d/alpha (active power / DC link)
    # and q/beta (reactive power / PLL phase), so compute both alpha and beta columns unless tight-budget SO(2) is requested.
    allow_so2_copy = use_so2_reduction || (pll_offset == 0)

    for g in groups
        rng = g.offset:(g.offset + g.dimension - 1)
        b_scales[rng] .= g.broyden_scales
        r_scales[rng] .= g.residual_scales
        if g.symmetry in (:so2_complex_pair, :so2_complex_plus_zero)
            push!(so2_row_pairs, (g.offset, g.offset + 1))
        end
        if g.symmetry === :so2_complex_plus_zero
            push!(neutral_zeros, g.offset + 2)
        end
        if g.fast_mode
            continue
        elseif g.symmetry in (:so2_complex_pair, :so2_complex_plus_zero)
            if allow_so2_copy
                push!(active_cols, g.offset)
                push!(active_eps, g.perturbations[1])
                push!(so2_col_pairs, (g.offset, g.offset + 1))
            else
                push!(active_cols, g.offset, g.offset + 1)
                push!(active_eps, g.perturbations[1], g.perturbations[2])
            end
        else
            for k in 1:g.dimension
                push!(active_cols, g.offset + k - 1)
                push!(active_eps, g.perturbations[k])
            end
        end
    end

    return _DiscoveredVSCPeriodicSubspace(
        dim,
        groups,
        active_cols,
        active_eps,
        so2_col_pairs,
        so2_row_pairs,
        neutral_zeros,
        b_scales,
        r_scales,
        dc_offset,
        conv_clarke_offset,
        net_clarke_offset,
        pi_offset,
        pll_offset,
        load_clarke_offset,
    )
end

function _pack_discovered_subspace(sub::_DiscoveredVSCPeriodicSubspace, integ)
    xc = zeros(Float64, sub.dimension)
    for g in sub.groups
        g.extract!(@view(xc[g.offset:(g.offset + g.dimension - 1)]), integ)
    end
    return xc
end

function _initialize_discovered_subspace_jacobian(sub::_DiscoveredVSCPeriodicSubspace)
    Jc = zeros(Float64, sub.dimension, sub.dimension)
    for g in sub.groups
        if g.fast_mode
            for k in 0:(g.dimension - 1)
                Jc[g.offset + k, g.offset + k] = g.deadbeat_diag
            end
        elseif g.symmetry === :so2_complex_plus_zero
            Jc[g.offset + 2, g.offset + 2] = g.deadbeat_diag
        end
    end
    return Jc
end

function _fill_discovered_so2_columns!(
    Jc::Matrix{Float64},
    sub::_DiscoveredVSCPeriodicSubspace,
)
    for (ca, cb) in sub.so2_col_pairs
        Jc[:, cb] .= 0.0
        for (ra, rb) in sub.so2_row_pairs
            Jc[ra, cb] = -Jc[rb, ca]
            Jc[rb, cb] =  Jc[ra, ca]
        end
    end
    return Jc
end

function _rotate_vsc_sequence_ring!(seq::SwitchDetailedVSC.VSCRotatingSequenceState, dAng::Float64)
    abs(dAng) == 0.0 && return seq
    c = cos(dAng)
    s = sin(dAng)
    S = eltype(seq.samples)
    @inbounds for i in eachindex(seq.samples)
        sm = seq.samples[i]
        pd =  c * sm.positive_direct_v     + s * sm.positive_quadrature_v
        pq = -s * sm.positive_direct_v     + c * sm.positive_quadrature_v
        nd =  c * sm.negative_direct_v     - s * sm.negative_quadrature_v
        nq =  s * sm.negative_direct_v     + c * sm.negative_quadrature_v
        zd =  c * sm.zero_direct_v         + s * sm.zero_quadrature_v
        zq = -s * sm.zero_direct_v         + c * sm.zero_quadrature_v
        seq.samples[i] = S(pd, pq, nd, nq, zd, zq)
    end
    SwitchDetailedVSC._synchronize_vsc_sequence_sums!(seq)
    return seq
end

function _shift_vsc_sequence_ring_covariant!(
    rt,
    dAng0::Float64,
    dSlope_rad_per_s::Float64,
    dv_bus_abc::NTuple{3,Float64},
    ang_ref_bus::Float64,
)
    seq = rt.control_state.sequence
    N = length(seq.samples)
    dt_ctrl = rt.parameters.controller.control_period_s
    omega0 = 2.0 * pi * rt.parameters.frequency_hz
    dv_dq = SwitchDetailedVSC.park_transform(
        SwitchDetailedVSC.clarke_transform(dv_bus_abc),
        ang_ref_bus,
    )
    S = eltype(seq.samples)
    @inbounds for offset in 0:(N - 1)
        idx = mod1(seq.next_sample_index + offset, N)
        tau = -(N - offset) * dt_ctrl
        theta_m = ang_ref_bus + omega0 * tau
        dv_stat_m = SwitchDetailedVSC.inverse_park_transform(dv_dq, theta_m)
        dv_neg_m = SwitchDetailedVSC.park_transform(dv_stat_m, -theta_m)
        dAng = dAng0 + dSlope_rad_per_s * tau
        c = cos(dAng)
        s = sin(dAng)
        sm = seq.samples[idx]
        pd0 = sm.positive_direct_v     + dv_dq.direct
        pq0 = sm.positive_quadrature_v + dv_dq.quadrature
        nd0 = sm.negative_direct_v     + dv_neg_m.direct
        nq0 = sm.negative_quadrature_v + dv_neg_m.quadrature
        pd =  c * pd0 + s * pq0
        pq = -s * pd0 + c * pq0
        nd =  c * nd0 - s * nq0
        nq =  s * nd0 + c * nq0
        zd =  c * sm.zero_direct_v     + s * sm.zero_quadrature_v
        zq = -s * sm.zero_direct_v     + c * sm.zero_quadrature_v
        seq.samples[idx] = S(pd, pq, nd, nq, zd, zq)
    end
    SwitchDetailedVSC._synchronize_vsc_sequence_sums!(seq)
    return seq
end

function _shift_vsc_held_command(
    cmd,
    rt,
    dId::Float64,
    dIq::Float64,
    dAng::Float64,
    dPllInt::Float64,
    dVdc::Float64,
    di_meas_abc::NTuple{3,Float64},
    vdc_base::Float64,
)
    v_abc_old = (
        cmd.pole_voltage_reference_v[1],
        cmd.pole_voltage_reference_v[2],
        cmd.pole_voltage_reference_v[3],
    )
    v_dq0_old = SwitchDetailedVSC.park_transform(
        SwitchDetailedVSC.clarke_transform(v_abc_old),
        cmd.angle_rad,
    )
    di_dq = SwitchDetailedVSC.park_transform(
        SwitchDetailedVSC.clarke_transform(di_meas_abc),
        cmd.angle_rad,
    )
    R_f = rt.parameters.filter.converter_resistance_ohm
    L_f = rt.parameters.filter.converter_inductance_h
    Kp_i = rt.parameters.controller.current_proportional_gain_v_per_a
    omega_cmd = 2.0 * pi * cmd.frequency_hz
    dv_d = dId + (R_f - Kp_i) * di_dq.direct - omega_cmd * L_f * di_dq.quadrature
    dv_q = dIq + (R_f - Kp_i) * di_dq.quadrature + omega_cmd * L_f * di_dq.direct

    new_ang = mod(cmd.angle_rad + dAng, 2.0 * pi)
    v_dq0_new = SwitchDetailedVSC.SynchronousReferenceFrame(
        v_dq0_old.direct + dv_d,
        v_dq0_old.quadrature + dv_q,
        v_dq0_old.zero,
    )
    new_vref3 = SwitchDetailedVSC.inverse_clarke_transform(
        SwitchDetailedVSC.inverse_park_transform(v_dq0_new, new_ang),
    )
    p_vsc = rt.parameters
    vref4_0 = cmd.pole_voltage_reference_v[4]
    duties_old_hm = SwitchDetailedVSC.extended_vsc_modulation_duties(
        v_abc_old, vref4_0, max(1.0, vdc_base), p_vsc.wire_form;
        minimum_duty=p_vsc.minimum_duty, maximum_duty=p_vsc.maximum_duty,
    )
    duties_new_hm = SwitchDetailedVSC.extended_vsc_modulation_duties(
        new_vref3, vref4_0, max(1.0, vdc_base + dVdc), p_vsc.wire_form;
        minimum_duty=p_vsc.minimum_duty, maximum_duty=p_vsc.maximum_duty,
    )
    new_duties = (
        clamp(cmd.duties[1] + (duties_new_hm[1] - duties_old_hm[1]), p_vsc.minimum_duty, p_vsc.maximum_duty),
        clamp(cmd.duties[2] + (duties_new_hm[2] - duties_old_hm[2]), p_vsc.minimum_duty, p_vsc.maximum_duty),
        clamp(cmd.duties[3] + (duties_new_hm[3] - duties_old_hm[3]), p_vsc.minimum_duty, p_vsc.maximum_duty),
        p_vsc.wire_form === SwitchDetailedVSC.ThreeWireForm ? 0.5 :
            clamp(cmd.duties[4] + (duties_new_hm[4] - duties_old_hm[4]), p_vsc.minimum_duty, p_vsc.maximum_duty),
    )
    new_vref4 = (new_vref3..., vref4_0)
    new_freq_hz = cmd.frequency_hz + dPllInt / (2.0 * pi)
    return typeof(cmd)(
        cmd.controller_family, cmd.wire_form, new_duties, new_vref4,
        cmd.phase_current_reference_a, new_ang, new_freq_hz,
        cmd.active_power_w, cmd.reactive_power_var, cmd.positive_sequence_voltage_v,
        cmd.negative_sequence_voltage_v, cmd.zero_sequence_voltage_v,
        cmd.sequence_extractor_settled, cmd.limited, cmd.mode, cmd.request_disposition,
    )
end

function _apply_network_terminal_voltage_and_branch_shift!(
    rt::STATCOMRuntime,
    dv_node::Vector{Float64},
    di_term::Vector{Float64},
    di_coil::Vector{Float64},
)
    tstate = rt.coupling_transformer.accepted_state
    prev_net_v = rt.coupling_transformer.event_state.previous_network_voltage_v
    r_bus_eq = inv(inv(rt.study.source_resistance_ohm) + inv(rt.study.background_load_resistance_ohm))
    dv_bus_tuple = ntuple(3) do p
        dv_bus = -r_bus_eq * di_term[3 + p]
        dv_node[rt.bus_nodes[p]] = dv_bus
        length(tstate.terminal_voltage_v) >= 3 + p && (tstate.terminal_voltage_v[3 + p] += dv_bus)
        length(prev_net_v) >= 3 + p && (prev_net_v[3 + p] += dv_bus)
        dv_bus
    end
    di_meas_abc = (-di_term[4], -di_term[5], -di_term[6])
    return dv_bus_tuple, di_meas_abc
end

function _apply_network_terminal_voltage_and_branch_shift!(
    rt::SSSCRuntime,
    dv_node::Vector{Float64},
    di_term::Vector{Float64},
    di_coil::Vector{Float64},
)
    tstate = rt.injection_transformer.accepted_state
    prev_net_v = rt.injection_transformer.event_state.previous_network_voltage_v
    r_src = rt.study.source_resistance_ohm
    dv_send_tuple = ntuple(3) do p
        dv_s = -r_src * di_term[3 + p]
        dv_node[rt.sending_nodes[p]] = dv_s
        length(tstate.terminal_voltage_v) >= 3 + p && (tstate.terminal_voltage_v[3 + p] += dv_s)
        length(prev_net_v) >= 3 + p && (prev_net_v[3 + p] += dv_s)
        # Receiving nodes feed inductive load_branches:
        dl = -di_term[6 + p]
        lb = rt.load_branches[p]
        lb.i_last += dl
        lb.i_prev += dl
        dv_r = lb.r * dl
        dv_node[rt.receiving_nodes[p]] = dv_r
        lb.v_prev += dv_r
        length(tstate.terminal_voltage_v) >= 6 + p && (tstate.terminal_voltage_v[6 + p] += dv_r)
        length(prev_net_v) >= 6 + p && (prev_net_v[6 + p] += dv_r)
        dv_s
    end
    di_meas_abc = (-di_term[7], -di_term[8], -di_term[9])
    return dv_send_tuple, di_meas_abc
end

@inline _vsc_measured_voltage_nodes(rt::STATCOMRuntime) = rt.bus_nodes
@inline _vsc_measured_voltage_nodes(rt::SSSCRuntime) = rt.sending_nodes

function _observer_lpf_series_convolution_gains(rt)
    filt = rt.parameters.filter
    ctrl = rt.parameters.controller
    r_tot = filt.converter_resistance_ohm +
        (hasproperty(rt.study, :source_resistance_ohm) ? rt.study.source_resistance_ohm : 0.0)
    l_tot = filt.converter_inductance_h
    xfmr = _vsc_runtime_transformer(rt)
    model = xfmr.preparation.specification.model
    if hasproperty(model, :matrices)
        R = model.matrices.resistance_ohm
        L = model.matrices.inductance_h
        if size(R, 1) >= 4 && size(L, 1) >= 4
            r_tot += R[1, 1] + R[4, 4]
            l_tot += (L[1, 1] - abs(L[1, 4])) + (L[4, 4] - abs(L[1, 4]))
        elseif size(R, 1) >= 1 && size(L, 1) >= 1
            r_tot += R[1, 1]
            l_tot += L[1, 1]
        end
    end
    tau_series = l_tot / max(r_tot, 1.0e-6)
    tau_p = ctrl.power_filter_time_constant_s
    tau_vi = ctrl.virtual_current_filter_time_constant_s
    gamma_p = clamp(tau_p / max(tau_series - tau_p, tau_p), 0.0, 1.0)
    gamma_vi = clamp(tau_vi / max(tau_series - tau_vi, tau_vi), 0.0, 1.0)
    return gamma_p, gamma_vi
end

"""Reconstruct a KCL-, KVL-, companion-, sampled-hold-, and sequence-ring-consistent state from discovered subspace coordinates."""
function _reconstruct_consistent_vsc_periodic_state!(
    cand,
    sub::_DiscoveredVSCPeriodicSubspace,
    xc_new::Vector{Float64},
    xc_base::Vector{Float64},
    dt::Float64;
    traj_dAng_over_T::Float64=0.0,
)
    dxc = xc_new .- xc_base
    rt = cand.runtime
    lin = _vsc_runtime_linear_system(rt)
    xfmr = _vsc_runtime_transformer(rt)
    tstate = xfmr.accepted_state
    cs = rt.control_state

    open_lpf = _statcom_observer_lpf_is_open_loop(rt)
    if open_lpf
        m_old = _extended_vsc_measurement(rt, rt.time_s)
        p_old = SwitchDetailedVSC.instantaneous_three_phase_power(
            m_old.phase_voltage_v, m_old.grid_current_a, cs.angle_rad,
        )
        c_old = SwitchDetailedVSC.clarke_transform(m_old.grid_current_a)
    end

    dVdc = sub.dc_offset > 0 ? dxc[sub.dc_offset]     : 0.0
    dVcm = sub.dc_offset > 0 ? dxc[sub.dc_offset + 1] : 0.0
    dv_pos = dVcm + 0.5 * dVdc
    dv_neg = dVcm - 0.5 * dVdc

    di_alpha = sub.conv_clarke_offset > 0 ? dxc[sub.conv_clarke_offset]     : 0.0
    di_beta  = sub.conv_clarke_offset > 0 ? dxc[sub.conv_clarke_offset + 1] : 0.0
    s3_2 = 0.5 * sqrt(3.0)
    di_conv = (
        di_alpha,
        -0.5 * di_alpha + s3_2 * di_beta,
        -0.5 * di_alpha - s3_2 * di_beta,
    )

    di_net_abc = if sub.net_clarke_offset > 0
        _CLARKE3_INVERSE * (@view dxc[sub.net_clarke_offset:(sub.net_clarke_offset + 2)])
    else
        zeros(Float64, 3)
    end
    di_coil = Float64[di_conv[1], di_conv[2], di_conv[3], di_net_abc[1], di_net_abc[2], di_net_abc[3]]
    spec = xfmr.preparation.specification
    M = spec.connection.incidence
    di_term = M * di_coil

    dv_node = zeros(Float64, length(lin.v))
    dv_node[rt.dc_positive_node] = dv_pos
    dv_node[rt.dc_negative_node] = dv_neg
    di_bridge_pos = 0.0
    for p in 1:3
        upper_closed = rt.controlled_valves[2p - 1].closed || rt.freewheel_diodes[2p - 1].closed
        dv_pole = upper_closed ? dv_pos : dv_neg
        dv_node[rt.pole_nodes[p]] = dv_pole
        upper_closed && (di_bridge_pos += di_conv[p])
        leg = rt.bridge_legs[p]
        leg.last_dc_positive_voltage_v += dv_pos
        leg.last_ac_terminal_voltage_v += dv_pole
        leg.last_dc_negative_voltage_v += dv_neg
    end

    dv_meas_bus, di_meas_abc = _apply_network_terminal_voltage_and_branch_shift!(
        rt, dv_node, di_term, di_coil,
    )

    lin.v .+= dv_node
    rt.dc_link_capacitor.v_prev = lin.v[rt.dc_positive_node] - lin.v[rt.dc_negative_node]
    di_dc_src = -dVdc / rt.parameters.dc_source_resistance_ohm
    di_cap = di_dc_src - di_bridge_pos
    rt.dc_link_capacitor.i_last += di_cap
    rt.dc_link_capacitor.i_prev += di_cap

    for valve in _runtime_devices_tuple(rt)
        dv_ab = (valve.a == 0 ? 0.0 : dv_node[valve.a]) - (valve.b == 0 ? 0.0 : dv_node[valve.b])
        abs(dv_ab) == 0.0 && continue
        valve.last_voltage += dv_ab
        if valve.snubber !== nothing
            valve.snubber.capacitor_voltage_v += dv_ab
            valve.snubber.last_branch_voltage_v += dv_ab
        end
        if valve.extended_fidelity !== nothing
            fid = valve.extended_fidelity
            fid.previous_terminal_voltage_v += dv_ab
            if fid.junction_charge !== nothing
                jc = fid.junction_charge
                dq = jc.last_capacitance_f * dv_ab
                jc.previous_voltage_v += dv_ab
                jc.previous_charge_c += dq
                jc.last_charge_c += dq
            end
        end
    end

    for p in 1:3
        df = di_conv[p]
        b = rt.filter_branches[p]
        b.i_last += df
        b.i_prev += df
        b.v_prev += b.r * df
    end
    tstate.coil_current_a .+= di_coil
    model = spec.model
    if hasproperty(model, :matrices)
        tstate.coil_voltage_v .+= model.matrices.resistance_ohm * di_coil
    end
    if length(tstate.terminal_current_a) == size(M, 1)
        tstate.terminal_current_a .+= di_term
    end
    _statcom_reset_transformer_energy_accounting!(xfmr)

    dId = sub.pi_offset > 0 ? dxc[sub.pi_offset]     : 0.0
    dIq = sub.pi_offset > 0 ? dxc[sub.pi_offset + 1] : 0.0
    if sub.pi_offset > 0
        cs.direct_current_integral_v     = xc_new[sub.pi_offset]
        cs.quadrature_current_integral_v = xc_new[sub.pi_offset + 1]
    end

    dAng    = sub.pll_offset > 0 ? dxc[sub.pll_offset]     : 0.0
    dPllInt = sub.pll_offset > 0 ? dxc[sub.pll_offset + 1] : 0.0
    if sub.pll_offset > 0
        cs.angle_rad = mod(xc_new[sub.pll_offset], 2.0 * pi)
        cs.pll_integral_rad_per_s = xc_new[sub.pll_offset + 1]
        cs.frequency_rad_per_s += dPllInt
    end

    any_shift = abs(dId) > 0.0 || abs(dIq) > 0.0 || abs(dAng) > 0.0 ||
        abs(dPllInt) > 0.0 || abs(dVdc) > 0.0 || any(!iszero, di_meas_abc)
    if any_shift
        hm = rt.held_measurement
        vdc_hm = hm.dc_link_voltage_v
        vnodes = _vsc_measured_voltage_nodes(rt)
        new_hm_bus = (
            hm.phase_voltage_v[1] + dv_node[vnodes[1]],
            hm.phase_voltage_v[2] + dv_node[vnodes[2]],
            hm.phase_voltage_v[3] + dv_node[vnodes[3]],
        )
        new_hm_conv_i = (
            hm.converter_current_a[1] + di_conv[1],
            hm.converter_current_a[2] + di_conv[2],
            hm.converter_current_a[3] + di_conv[3],
        )
        new_hm_grid_i = (
            hm.grid_current_a[1] + di_meas_abc[1],
            hm.grid_current_a[2] + di_meas_abc[2],
            hm.grid_current_a[3] + di_meas_abc[3],
        )
        rt.held_measurement = typeof(hm)(
            new_hm_bus, new_hm_conv_i, new_hm_grid_i,
            hm.filter_voltage_v, hm.neutral_current_a, max(1.0, vdc_hm + dVdc),
            hm.time_s,
        )
        new_hc = _shift_vsc_held_command(
            rt.held_command, rt, dId, dIq, dAng, dPllInt, dVdc, di_meas_abc, vdc_hm,
        )
        rt.held_command = new_hc
        cand.controller_task.held_output = new_hc
        cs.held_duties = new_hc.duties
        cs.held_pole_voltage_reference_v = new_hc.pole_voltage_reference_v
        for i in eachindex(cand.controller_task.pending)
            pend = cand.controller_task.pending[i]
            new_pv = _shift_vsc_held_command(
                pend.value, rt, dId, dIq, dAng, dPllInt, dVdc, di_meas_abc, vdc_hm,
            )
            cand.controller_task.pending[i] = typeof(pend)(pend.release_tick, pend.sample_tick, new_pv)
        end
    end

    dSlope = -traj_dAng_over_T
    if abs(dAng) > 0.0 || abs(dSlope) > 0.0 || any(!iszero, dv_meas_bus)
        _shift_vsc_sequence_ring_covariant!(rt, dAng, dSlope, dv_meas_bus, cs.angle_rad)
    end

    # Synchronize conducting valve KCL channel currents before refreshing bridge external terminals:
    for p in 1:3
        df = di_conv[p]
        abs(df) == 0.0 && continue
        uc = rt.controlled_valves[2p - 1]
        lc = rt.controlled_valves[2p]
        ud = rt.freewheel_diodes[2p - 1]
        ld = rt.freewheel_diodes[2p]
        cond_valve, sign_df = if uc.closed
            (uc, +1.0)
        elseif ud.closed
            (ud, -1.0)
        elseif lc.closed
            (lc, -1.0)
        elseif ld.closed
            (ld, +1.0)
        else
            (nothing, 0.0)
        end
        if cond_valve !== nothing
            d_i_sw = sign_df * df
            cond_valve.last_current += d_i_sw
            cond_valve.last_forward_current_a += d_i_sw
        end
    end
    Branches.refresh_accepted_dependents!(rt.bridge_topology, lin.v, dt)
    if open_lpf
        gamma_p, gamma_vi = _observer_lpf_series_convolution_gains(rt)
        m_new = _extended_vsc_measurement(rt, rt.time_s)
        p_new = SwitchDetailedVSC.instantaneous_three_phase_power(
            m_new.phase_voltage_v, m_new.grid_current_a, cs.angle_rad,
        )
        c_new = SwitchDetailedVSC.clarke_transform(m_new.grid_current_a)
        cs.filtered_active_power_w     += gamma_p * (p_new.active_w - p_old.active_w)
        cs.filtered_reactive_power_var += gamma_p * (p_new.reactive_var - p_old.reactive_var)
        cs.previous_current_alpha_a    += gamma_vi * (c_new.alpha - c_old.alpha)
        cs.previous_current_beta_a     += gamma_vi * (c_new.beta - c_old.beta)
    end
    return cand
end

function _update_powell_damped_broyden!(
    Jc::Matrix{Float64},
    dxc::Vector{Float64},
    dfc::Vector{Float64},
    scales::Vector{Float64},
    prev_step_norm::Float64,
)
    dxs = dxc ./ scales
    step_norm = norm(dxs)
    denom = dot(dxs, dxs)
    denom <= 1.0e-18 && return (false, step_norm)
    if prev_step_norm > 0.0 && step_norm < 0.045 * prev_step_norm
        return (false, step_norm)
    end
    u = Jc \ dfc
    us = u ./ scales
    gamma_p = dot(dxs, us) / denom
    (gamma_p <= 0.04 || gamma_p > 6.0) && return (false, step_norm)
    theta = gamma_p < 0.25 ? (0.75 / (1.0 - gamma_p)) : 1.0
    res = theta .* (dfc .- Jc * dxc)
    @inbounds for col in eachindex(scales)
        Jc[:, col] .+= res .* (dxs[col] / (denom * scales[col]))
    end
    return (true, step_norm)
end

function _close_vsc_linear_propagators!(
    out_cl,
    cand_in,
    out_raw,
    T_seed,
    props_period,
    group_of_device,
    period_s::Float64,
    policy::FACTSLCCSystems.FACTSLCCPeriodicInitializationPolicy,
)
    if policy.thermal_anderson_acceleration
        T_in = _statcom_pack_thermal(cand_in.runtime)
        T_out = _statcom_pack_thermal(out_raw.runtime)
        T_star = _statcom_cauer_exact_closure(T_in, T_out, props_period, group_of_device)
        T_clamped = clamp.(_statcom_flatten_thermal(T_star), 290.0, 450.0)
        _statcom_unpack_thermal!(out_cl.runtime, _statcom_unflatten_thermal(T_clamped, T_seed))
    end
    if _statcom_observer_lpf_is_open_loop(out_cl.runtime)
        _statcom_set_observer_lpf4!(out_cl, _statcom_observer_lpf_fixed_point4(cand_in, out_raw, period_s))
        _statcom_sync_non_causal_held_diagnostics!(out_cl, out_raw)
    end
    return out_cl
end

function _statcom_first_step_probe_discontinuity(
    st_a::STATCOMIntegrator,
    st_b::STATCOMIntegrator,
)
    pa = deepcopy(st_a)
    pb = deepcopy(st_b)
    res_a = advance_switching_detailed_statcom!(pa, 1)
    res_a === pa || return Inf
    res_b = advance_switching_detailed_statcom!(pb, 1)
    res_b === pb || return Inf
    xa = _statcom_pack_elec_ctrl_vector(pa)
    xb = _statcom_pack_elec_ctrl_vector(pb)
    Ta = _statcom_flatten_thermal(_statcom_pack_thermal(pa.runtime))
    Tb = _statcom_flatten_thermal(_statcom_pack_thermal(pb.runtime))
    return max(
        maximum(abs.((xb .- xa) ./ max.(abs.(xa), 1.0e-3))),
        maximum(abs.((Tb .- Ta) ./ max.(abs.(Ta), 1.0))),
    )
end

"""Solve a switching-detailed VSC periodic equilibrium using index-free discovered subspace coordinates,
exact coupled subspace Jacobian construction, linear propagator closure, and Powell-damped quasi-Newton acceleration."""
function _statcom_eval_exact_pwm_period_with_mode(
    start_integrator::STATCOMIntegrator,
    period_ticks::Int,
    period_s::Float64,
    carrier_ticks::Int,
)
    integ = deepcopy(start_integrator)
    rt = integ.runtime
    pwm_ticks = Tuple{Int,Int,Int}[]
    max_kcl_a = 0.0
    devs = _runtime_devices_tuple(rt)
    mode_hash = UInt64(0xcbf29ce484222325)
    fnv_prime = UInt64(0x100000001b3)
    prev_vmask = typemax(UInt64)
    for step_index in 1:period_ticks
        advance_switching_detailed_statcom!(integ, 1)
        max_kcl_a = max(max_kcl_a, rt.last_kcl_residual_a)
        if mod(step_index - 1, carrier_ticks) == 0
            push!(pwm_ticks, ntuple(
                leg -> round(Int, integ.pwm_tasks[leg].last_quantized_duty * carrier_ticks),
                3,
            ))
        end
        vmask = UInt64(0)
        bit = UInt64(1)
        @inbounds for d in devs
            if hasproperty(d, :closed)
                d.closed && (vmask |= bit)
                bit <<= 1
                d.reverse_diode_conducting && (vmask |= bit)
                bit <<= 1
            end
        end
        if vmask != prev_vmask
            mode_hash = xor(mode_hash, vmask) * fnv_prime
            prev_vmask = vmask
        end
    end
    total_solves = rt.network.solve_count
    _statcom_normalize_periodic_integrator!(integ, period_s)
    return integ, pwm_ticks, max_kcl_a, (total_solves=total_solves, traj_hash=mode_hash)
end

function _solve_general_vsc_subspace_periodic_orbit(
    study::FACTSLCCSystems.SwitchingDetailedSTATCOMStudy,
    policy::FACTSLCCSystems.FACTSLCCPeriodicInitializationPolicy,
    period_s::Float64,
    period_ticks::Int,
    carrier_ticks::Int,
)
    dt = study.specification.timing.fixed_step_s
    clean_study = _statcom_build_clean_periodic_study(study, period_s)
    seed = prepare_switching_detailed_statcom(
        clean_study;
        periodic_operating_point=true,
        subtick_pwm_enabled=true,
    )
    seed isa parentmodule(@__MODULE__).SolverUnavailableResult && return seed
    ang_indices, _ = _statcom_elec_ctrl_angle_And_slow_indices(seed)
    thermal_group_params, group_of_device = _statcom_thermal_groups(seed.runtime)
    props_period = [_cauer_stage_propagator(C, R, dt)^period_ticks for (C, R) in thermal_group_params]
    T_seed = _statcom_pack_thermal(seed.runtime)

    max_maps = max(12, min(24, 2 * policy.maximum_iterations))
    sub = _discover_vsc_periodic_subspace(seed, period_s; use_so2_reduction=true)
    maps_used = 0
    max_kcl_a = 0.0

    # Map 1: initial warmup period + linear propagator closure
    out1, ticks1, kcl1 = _statcom_eval_exact_pwm_period(seed, period_ticks, period_s, carrier_ticks)
    maps_used += 1
    max_kcl_a = max(max_kcl_a, kcl1)
    z1 = deepcopy(out1)
    _close_vsc_linear_propagators!(z1, seed, out1, T_seed, props_period, group_of_device, period_s, policy)

    # Check immediate convergence if seed was already stationary
    mc1, mr1, ma1 = _statcom_full_periodic_merit(seed, out1, ang_indices, policy)
    best_start = deepcopy(seed)
    best_stop = deepcopy(out1)
    best_flips = 0
    best_abs_residual = ma1
    best_scaled_residual = mr1 * policy.relative_state_tolerance
    best_ratio = mr1
    best_iteration = 1
    converged_state = deepcopy(z1)

    if mc1 && mr1 <= 1.0
        state_dim = length(_statcom_pack_elec_ctrl_vector(seed)) +
            length(_statcom_pack_sequence_vec(seed.runtime.control_state.sequence)) +
            length(_statcom_flatten_thermal(T_seed))
        return (
            converged=true,
            iterations_used=1,
            maps_used=maps_used,
            period_s=period_s,
            period_ticks=period_ticks,
            carrier_ticks=carrier_ticks,
            max_kcl_a=max_kcl_a,
            last_abs_residual=ma1,
            last_scaled_residual=best_scaled_residual,
            last_flips=0,
            converged_state=converged_state,
            best_start=best_start,
            best_stop=best_stop,
            best_flips=0,
            best_abs_residual=ma1,
            best_scaled_residual=best_scaled_residual,
            best_iteration=1,
            pinned_pi_integrals_v=(
                z1.runtime.control_state.direct_current_integral_v,
                z1.runtime.control_state.quadrature_current_integral_v,
            ),
            state_dim=state_dim,
        )
    end

    # Map 2: delay-ring settle + SO(2) projection onto synchronous PLL v_q^+ = 0 manifold
    out2, ticks2, kcl2 = _statcom_eval_exact_pwm_period(z1, period_ticks, period_s, carrier_ticks)
    maps_used += 1
    max_kcl_a = max(max_kcl_a, kcl2)
    z_base = deepcopy(out2)
    _close_vsc_linear_propagators!(z_base, z1, out2, T_seed, props_period, group_of_device, period_s, policy)
    if hasproperty(z_base.runtime.control_state, :sequence)
        sq2 = z_base.runtime.control_state.sequence
        d_align = atan(sq2.positive_quadrature_sum_v, sq2.positive_direct_sum_v)
        _rotate_vsc_sequence_ring!(sq2, d_align)
    end

    # Map 3: basepoint evaluation
    out_b, ticks_b, kcl_b = _statcom_eval_exact_pwm_period(z_base, period_ticks, period_s, carrier_ticks)
    maps_used += 1
    max_kcl_a = max(max_kcl_a, kcl_b)
    out_b_cl = deepcopy(out_b)
    _close_vsc_linear_propagators!(out_b_cl, z_base, out_b, T_seed, props_period, group_of_device, period_s, policy)
    xc_base = _pack_discovered_subspace(sub, z_base)
    xc_out_b = _pack_discovered_subspace(sub, out_b_cl)
    fc_base = xc_out_b .- xc_base

    mc_b, mr_b, ma_b = _statcom_full_periodic_merit(z_base, out_b, ang_indices, policy)
    flips_b = sum(sum(ticks2[c][l] != ticks_b[c][l] for l in 1:3) for c in eachindex(ticks_b))
    best_start = deepcopy(z_base)
    best_stop = deepcopy(out_b)
    best_flips = flips_b
    best_ratio = mr_b
    best_abs_residual = ma_b
    best_scaled_residual = mr_b * policy.relative_state_tolerance
    converged_state = deepcopy(out_b_cl)

    # Active SO(2)-reduced subspace Jacobian construction (columns are independent perturbations from z_base)
    Jc = _initialize_discovered_subspace_jacobian(sub)
    n_jac_cols = min(length(sub.active_columns), max(0, max_maps - maps_used))
    if n_jac_cols > 0
        col_kcls = zeros(Float64, n_jac_cols)
        if Threads.nthreads() > 1
            Threads.@threads for idx in 1:n_jac_cols
                col = sub.active_columns[idx]
                eps_k = sub.active_perturbations[idx]
                xc_p = copy(xc_base)
                xc_p[col] += eps_k
                zp = deepcopy(z_base)
                _reconstruct_consistent_vsc_periodic_state!(zp, sub, xc_p, xc_base, dt)
                outp, _, kcl_p = _statcom_eval_exact_pwm_period(zp, period_ticks, period_s, carrier_ticks)
                col_kcls[idx] = kcl_p
                outp_cl = deepcopy(outp)
                _close_vsc_linear_propagators!(outp_cl, zp, outp, T_seed, props_period, group_of_device, period_s, policy)
                fc_p = _pack_discovered_subspace(sub, outp_cl) .- xc_p
                Jc[:, col] .= (fc_p .- fc_base) ./ eps_k
            end
        else
            for idx in 1:n_jac_cols
                col = sub.active_columns[idx]
                eps_k = sub.active_perturbations[idx]
                xc_p = copy(xc_base)
                xc_p[col] += eps_k
                zp = deepcopy(z_base)
                _reconstruct_consistent_vsc_periodic_state!(zp, sub, xc_p, xc_base, dt)
                outp, _, kcl_p = _statcom_eval_exact_pwm_period(zp, period_ticks, period_s, carrier_ticks)
                col_kcls[idx] = kcl_p
                outp_cl = deepcopy(outp)
                _close_vsc_linear_propagators!(outp_cl, zp, outp, T_seed, props_period, group_of_device, period_s, policy)
                fc_p = _pack_discovered_subspace(sub, outp_cl) .- xc_p
                Jc[:, col] .= (fc_p .- fc_base) ./ eps_k
            end
        end
        maps_used += n_jac_cols
        max_kcl_a = max(max_kcl_a, maximum(col_kcls))
    end
    _fill_discovered_so2_columns!(Jc, sub)

    # Initial Newton jump from basepoint
    dxc0 = -(Jc \ fc_base)
    for zslot in sub.neutral_zero_slots
        abs(fc_base[zslot]) < 1.0e-9 && (dxc0[zslot] = 0.0)
    end
    ang_slope0 = sub.pll_offset > 0 ? (fc_base[sub.pll_offset] / period_s) : 0.0
    z_cur = deepcopy(out_b_cl)
    _reconstruct_consistent_vsc_periodic_state!(
        z_cur, sub, xc_base .+ dxc0, xc_out_b, dt; traj_dAng_over_T=ang_slope0,
    )

    xc_prev = copy(xc_base)
    fc_prev = copy(fc_base)
    have_prev = true
    prev_step_norm = 0.0
    last_was_pure_flush = false

    aa_G = STATCOMIntegrator[]
    aa_R = Vector{Float64}[]
    in_aa_polish = false
    aa_best_inf = Inf
    aa_best_mr = Inf
    aa_best_cand = nothing
    aa_best_G = nothing
    aa_best_r = Float64[]
    aa_ref_mode_sig = nothing
    aa_damped_retry = 0
    prev_mode_sig = nothing
    aa_window = 10

    converged = false
    iterations_used = 1
    last_abs_residual = ma_b
    last_scaled_residual = best_scaled_residual
    last_flips = flips_b

    coil_rng = sub.conv_clarke_offset > 0 && sub.net_clarke_offset > 0 ?
        (sub.conv_clarke_offset:(sub.net_clarke_offset + 1)) : (1:min(4, sub.dimension))

    while maps_used < max_maps
        cand = deepcopy(z_cur)
        eval_res = if !last_was_pure_flush
            try
                _statcom_eval_exact_pwm_period_with_mode(
                    cand, period_ticks, period_s, carrier_ticks,
                )
            catch err
                if err isa DomainError || err isa NonlinearSolveFailure
                    empty!(aa_G); empty!(aa_R)
                    aa_damped_retry += 1
                    fallback = (aa_best_cand !== nothing && aa_best_G !== nothing && aa_damped_retry == 1) ?
                        _general_blend_same_mode_integrators(
                            STATCOMIntegrator[aa_best_cand, aa_best_G],
                            Float64[0.5, 0.5],
                            cand.runtime.time_s,
                        ) :
                        deepcopy(best_stop)
                    cand = deepcopy(fallback)
                    last_was_pure_flush = true
                    _statcom_eval_exact_pwm_period_with_mode(
                        cand, period_ticks, period_s, carrier_ticks,
                    )
                else
                    rethrow(err)
                end
            end
        else
            _statcom_eval_exact_pwm_period_with_mode(
                cand, period_ticks, period_s, carrier_ticks,
            )
        end
        out, ticks_out, kcl_it, mode_sig = eval_res
        maps_used += 1
        max_kcl_a = max(max_kcl_a, kcl_it)
        flips = sum(sum(ticks_b[c][l] != ticks_out[c][l] for l in 1:3) for c in eachindex(ticks_out))
        ticks_b = ticks_out
        prev_flips = last_flips
        last_flips = flips

        mc, mr, ma = _statcom_full_periodic_merit(cand, out, ang_indices, policy)
        out_cl = deepcopy(out)
        _close_vsc_linear_propagators!(out_cl, cand, out, T_seed, props_period, group_of_device, period_s, policy)

        step1_disc = (mc && flips == 0 && mr <= 25.0) ? _statcom_first_step_probe_discontinuity(cand, out) : Inf
        step1_tol = policy.first_step_scaled_discontinuity_tolerance
        step1_ok = step1_disc <= (maps_used >= max_maps ? 1.0 : 0.5) * step1_tol

        last_abs_residual = ma
        last_scaled_residual = mr * policy.relative_state_tolerance
        converged_state = (mc && flips == 0 && mr <= 1.0 && step1_ok) ? deepcopy(out) : deepcopy(out_cl)

        better = ((mc && flips == 0) && !(best_flips == 0)) ||
            (((mc && flips == 0) == (best_flips == 0)) && mr < best_ratio)
        if better
            best_start = deepcopy(cand)
            best_stop = deepcopy(out)
            best_flips = flips
            best_ratio = mr
            best_abs_residual = ma
            best_scaled_residual = last_scaled_residual
            best_iteration = iterations_used
        end

        if mc && flips == 0 && mr <= 1.0 && step1_ok
            converged = true
            break
        end

        maps_used >= max_maps && break

        xc_in = _pack_discovered_subspace(sub, cand)
        xc_out = _pack_discovered_subspace(sub, out_cl)
        fc_cur = xc_out .- xc_in
        fc_s = fc_cur ./ sub.residual_scales
        fc_ps = fc_prev ./ sub.residual_scales

        same_mode = mc && flips == 0 && _general_same_discrete_mode(cand, out)
        mode_locked = prev_mode_sig !== nothing && mode_sig == prev_mode_sig && prev_flips == 0 && flips == 0
        prev_mode_sig = mode_sig
        alternating_broyden = have_prev && flips == 0 && !last_was_pure_flush &&
            norm(fc_s) > 0.0 && norm(fc_ps) > 0.0 &&
            dot(fc_s, fc_ps) < -0.6 * norm(fc_s) * norm(fc_ps)
        stagnating_broyden = have_prev && flips == 0 && !last_was_pure_flush &&
            norm(fc_ps) > 0.0 && norm(fc_s) >= 0.75 * norm(fc_ps)

        if in_aa_polish && !same_mode
            if aa_best_cand !== nothing && aa_best_G !== nothing && aa_damped_retry < 2
                empty!(aa_G)
                empty!(aa_R)
                push!(aa_G, deepcopy(aa_best_G))
                push!(aa_R, copy(aa_best_r))
                aa_damped_retry += 1
                z_cur = aa_damped_retry == 1 ?
                    _general_blend_same_mode_integrators(
                        STATCOMIntegrator[aa_best_cand, aa_best_G],
                        Float64[0.5, 0.5],
                        cand.runtime.time_s,
                    ) :
                    deepcopy(aa_best_G)
                last_was_pure_flush = false
                xc_prev = copy(xc_in)
                fc_prev = copy(fc_cur)
                have_prev = true
                continue
            else
                empty!(aa_G)
                empty!(aa_R)
                in_aa_polish = false
                aa_best_inf = Inf
                aa_best_mr = Inf
                aa_best_cand = nothing
                aa_best_G = nothing
                empty!(aa_best_r)
                aa_ref_mode_sig = nothing
                aa_damped_retry = 0
            end
        elseif !in_aa_polish && same_mode && (
            mode_locked ||
            alternating_broyden ||
            (mr <= 5.0e4 && stagnating_broyden) ||
            (mr <= 3.0 && step1_disc > step1_tol) ||
            (mr <= 1.5) ||
            (maps_used >= max_maps - 9 && mr <= 5000.0)
        )
            if have_prev && flips == 0 && !last_was_pure_flush && mode_locked
                _, cur_sn = _update_powell_damped_broyden!(
                    Jc, xc_in .- xc_prev, fc_cur .- fc_prev, sub.broyden_scales, prev_step_norm,
                )
                prev_step_norm = cur_sn
            end
            in_aa_polish = true
            empty!(aa_G)
            empty!(aa_R)
            aa_best_inf = Inf
            aa_best_mr = Inf
            aa_best_cand = nothing
            aa_best_G = nothing
            empty!(aa_best_r)
            aa_ref_mode_sig = mode_sig
            aa_damped_retry = 0
        end

        if in_aa_polish
            # Stationary Newton-Preconditioned Type-II Anderson Acceleration:
            # G_tilde(x) = R(out_cl(x), x_c - J_c^{-1} f_c(x)), excluding zero-feedback
            # open-loop observer rows so AA focuses its degrees of freedom on coupled states.
            traj_changed = aa_ref_mode_sig !== nothing && mode_sig != aa_ref_mode_sig
            improved_mr = mr < aa_best_mr
            dxc_p = -(Jc \ fc_cur)
            for zslot in sub.neutral_zero_slots
                abs(fc_cur[zslot]) < 1.0e-9 && (dxc_p[zslot] = 0.0)
            end
            max_coil_dp = maximum(abs, @view dxc_p[coil_rng])
            if max_coil_dp > 5.0
                dxc_p .*= (5.0 / max_coil_dp)
            end
            ang_slope_p = sub.pll_offset > 0 ? (fc_cur[sub.pll_offset] / period_s) : 0.0
            g_precond = deepcopy(out_cl)
            _reconstruct_consistent_vsc_periodic_state!(
                g_precond, sub, xc_in .+ dxc_p, xc_out, dt; traj_dAng_over_T=ang_slope_p,
            )
            r_full = _general_scaled_periodic_residual(
                cand,
                g_precond;
                atol=policy.absolute_state_tolerance,
                rtol=policy.relative_state_tolerance,
                exclude_open_loop_observers=true,
            )
            r_inf = isempty(r_full) ? 0.0 : norm(r_full, Inf)
            harmful_spike = !improved_mr && length(aa_R) >= 2 && isfinite(aa_best_inf) &&
                (aa_damped_retry == 0 || traj_changed) && (
                r_inf > 50.0 * max(aa_best_inf, 1.0e-12) ||
                (traj_changed && r_inf > 1.25 * max(aa_best_inf, 1.0e-12))
            )
            if (mr <= 0.02 || r_inf <= 0.001) && !step1_ok && !last_was_pure_flush
                # Coupled states are deep inside periodic tolerance; perform one pure manifold
                # flush so passive timestamps and first-step discontinuity reflect the exact orbit.
                z_cur = deepcopy(out)
                last_was_pure_flush = true
            elseif harmful_spike && aa_best_cand !== nothing && aa_best_G !== nothing && aa_damped_retry < 3
                # Reject spiked/mode-crossed iterate; restart AA from best clean state with geometric damping.
                empty!(aa_G)
                empty!(aa_R)
                push!(aa_G, deepcopy(aa_best_G))
                push!(aa_R, copy(aa_best_r))
                aa_damped_retry += 1
                beta_damp = 0.5^aa_damped_retry
                z_cur = _general_blend_same_mode_integrators(
                    STATCOMIntegrator[aa_best_cand, aa_best_G],
                    Float64[1.0 - beta_damp, beta_damp],
                    cand.runtime.time_s,
                )
                last_was_pure_flush = false
            else
                if traj_changed
                    # Beneficial interior switching-mode transition: discard pre-crossing secants.
                    empty!(aa_G)
                    empty!(aa_R)
                    aa_ref_mode_sig = mode_sig
                    aa_best_inf = r_inf
                    aa_damped_retry = 0
                end
                push!(aa_G, deepcopy(g_precond))
                push!(aa_R, r_full)
                if length(aa_G) > aa_window + 1
                    popfirst!(aa_G)
                    popfirst!(aa_R)
                end
                if improved_mr || r_inf <= aa_best_inf
                    aa_best_mr = min(aa_best_mr, mr)
                    aa_best_inf = min(aa_best_inf, r_inf)
                    aa_best_cand = deepcopy(cand)
                    aa_best_G = deepcopy(g_precond)
                    aa_best_r = copy(r_full)
                    aa_damped_retry = 0
                end
                if length(aa_R) == 1
                    z_cur = alternating_broyden ?
                        _general_blend_same_mode_integrators(
                            STATCOMIntegrator[cand, g_precond],
                            Float64[0.5, 0.5],
                            cand.runtime.time_s,
                        ) :
                        deepcopy(g_precond)
                    last_was_pure_flush = false
                else
                    alpha = _solve_anderson_weights(aa_R, 1.0e-12, 50.0)
                    z_cur = _general_blend_same_mode_integrators(aa_G, alpha, cand.runtime.time_s)
                    last_was_pure_flush = false
                    iterations_used = min(policy.maximum_iterations, iterations_used + 1)
                end
            end
            xc_prev = copy(xc_in)
            fc_prev = copy(fc_cur)
            have_prev = true
            continue
        end

        if have_prev && flips == 0 && !last_was_pure_flush && mode_locked
            _, cur_sn = _update_powell_damped_broyden!(
                Jc, xc_in .- xc_prev, fc_cur .- fc_prev, sub.broyden_scales, prev_step_norm,
            )
            prev_step_norm = cur_sn
        elseif !last_was_pure_flush
            prev_step_norm = norm((xc_in .- xc_prev) ./ sub.broyden_scales)
        end

        if have_prev && !last_was_pure_flush && norm(fc_s) > 0.0 && norm(fc_ps) > 0.0 && (
            (flips > 0 && dot(fc_s, fc_ps) < -0.2 * norm(fc_s) * norm(fc_ps)) ||
            (flips == 0 && dot(fc_s, fc_ps) < -0.6 * norm(fc_s) * norm(fc_ps))
        )
            df_s = fc_s .- fc_ps
            beta_sec = clamp(-dot(fc_ps, df_s) / max(dot(df_s, df_s), 1.0e-30), 0.2, 0.8)
            dxc = (beta_sec - 1.0) .* (xc_in .- xc_prev)
            ang_slope = sub.pll_offset > 0 ? (fc_cur[sub.pll_offset] / period_s) : 0.0
            z_next = deepcopy(out_cl)
            _reconstruct_consistent_vsc_periodic_state!(
                z_next, sub, xc_in .+ dxc, xc_out, dt; traj_dAng_over_T=ang_slope,
            )
            z_cur = z_next
            last_was_pure_flush = false
            iterations_used = min(policy.maximum_iterations, iterations_used + 1)
        elseif have_prev && flips > 0 && norm(fc_s) >= 0.95 * norm(fc_ps)
            # Nonsmooth backtracking when a discrete PWM boundary crossing fails to reduce residual.
            dxc = -0.5 .* (xc_in .- xc_prev)
            ang_slope = sub.pll_offset > 0 ? (fc_cur[sub.pll_offset] / period_s) : 0.0
            z_next = deepcopy(out_cl)
            _reconstruct_consistent_vsc_periodic_state!(
                z_next, sub, xc_in .+ dxc, xc_out, dt; traj_dAng_over_T=ang_slope,
            )
            z_cur = z_next
            last_was_pure_flush = false
            iterations_used = min(policy.maximum_iterations, iterations_used + 1)
        else
            dxc = -(Jc \ fc_cur)
            for zslot in sub.neutral_zero_slots
                abs(fc_cur[zslot]) < 1.0e-9 && (dxc[zslot] = 0.0)
            end
            max_coil_dxc = maximum(abs, @view dxc[coil_rng])
            if max_coil_dxc > 5.0
                dxc .*= (5.0 / max_coil_dxc)
            end

            non_obs_score = (mc && flips == 0) ? _statcom_non_observer_native_score(cand, out) : Inf
            obs_th_score = (mc && flips == 0) ? _statcom_observer_thermal_native_score(cand, out) : Inf
            want_pure_flush = !last_was_pure_flush && flips == 0 && mc &&
                step1_disc <= step1_tol && (
                (non_obs_score <= 0.85 && obs_th_score > 0.85) ||
                (maps_used == max_maps - 1 && non_obs_score <= 1.05 && obs_th_score > non_obs_score)
            )
            if want_pure_flush
                z_cur = deepcopy(out_cl)
                last_was_pure_flush = true
            else
                ang_slope = sub.pll_offset > 0 ? (fc_cur[sub.pll_offset] / period_s) : 0.0
                z_next = deepcopy(out_cl)
                _reconstruct_consistent_vsc_periodic_state!(
                    z_next, sub, xc_in .+ dxc, xc_out, dt; traj_dAng_over_T=ang_slope,
                )
                z_cur = z_next
                last_was_pure_flush = false
                iterations_used = min(policy.maximum_iterations, iterations_used + 1)
            end
        end

        xc_prev = copy(xc_in)
        fc_prev = copy(fc_cur)
        have_prev = true
    end

    state_dim = length(_statcom_pack_elec_ctrl_vector(seed)) +
        length(_statcom_pack_sequence_vec(seed.runtime.control_state.sequence)) +
        length(_statcom_flatten_thermal(T_seed))
    u_star = (
        converged_state.runtime.control_state.direct_current_integral_v,
        converged_state.runtime.control_state.quadrature_current_integral_v,
    )
    return (
        converged=converged,
        iterations_used=iterations_used,
        maps_used=maps_used,
        period_s=period_s,
        period_ticks=period_ticks,
        carrier_ticks=carrier_ticks,
        max_kcl_a=max_kcl_a,
        last_abs_residual=last_abs_residual,
        last_scaled_residual=last_scaled_residual,
        last_flips=last_flips,
        converged_state=converged_state,
        best_start=best_start,
        best_stop=best_stop,
        best_flips=best_flips,
        best_abs_residual=best_abs_residual,
        best_scaled_residual=best_scaled_residual,
        best_iteration=best_iteration,
        pinned_pi_integrals_v=u_star,
        state_dim=state_dim,
    )
end

# -----------------------------------------------------------------------------
# General Nodal / Cauer / Anderson Periodic Equilibrium Engine Across Topologies
# (SSSC, UPFC, IPFC, Thyristor Shunt TCR/TSC/SVC, Series TCSC, QPS, LCC-HVDC)
# -----------------------------------------------------------------------------

function _general_runtime_pack_state_vector_with_angle(@nospecialize(integrator))
    rt = integrator.runtime
    lin = nonlinear_linear_system(rt.network)
    x = Float64[]
    append!(x, lin.v)
    if hasproperty(rt.network, :accepted_state) &&
       hasproperty(rt.network.accepted_state, :constraint_current_a) &&
       !isempty(rt.network.accepted_state.constraint_current_a)
        append!(x, rt.network.accepted_state.constraint_current_a)
    end
    for elem in lin.elements
        if elem isa Branches.CapacitorBranch
            push!(x, elem.i_prev, elem.v_prev, elem.i_last)
        elseif elem isa Branches.SeriesRLBranch
            push!(x, elem.i_prev, elem.v_prev, elem.i_last)
        elseif elem isa Branches.SeriesRLCBranch
            push!(x, elem.i_prev, elem.inductor_voltage_prev, elem.capacitor_voltage_prev, elem.v_prev, elem.i_last)
        elseif elem isa Branches.CoupledSeriesRLBranch
            append!(x, elem.previous_current)
            append!(x, elem.previous_voltage)
            append!(x, elem.last_current)
        elseif elem isa Lines.CoupledFrequencyDependentLine
            st = elem.runtime_state
            append!(x, st.rational_state)
            append!(x, st.previous_incident_wave)
            append!(x, st.incident_wave)
            append!(x, st.outgoing_wave)
            append!(x, st.terminal_voltage_v)
            append!(x, st.terminal_current_a)
            append!(x, st.history_current_a)
            append!(x, elem.voltage_workspace_v)
        elseif elem isa Lines.CoupledDelayedFrequencyDependentLine
            st = elem.runtime_state
            append!(x, vec(st.outgoing_history))
            append!(x, vec(st.previous_local_voltage_v))
            append!(x, vec(st.previous_series_current_a))
            append!(x, vec(st.relaxation_current_a))
            append!(x, st.terminal_voltage_v)
            append!(x, st.terminal_current_a)
            append!(x, st.history_current_a)
            append!(x, elem.voltage_workspace_v)
        end
    end
    for xf in _runtime_transformers_tuple(rt)
        if hasproperty(xf, :accepted_state)
            xs = xf.accepted_state
            append!(x, xs.coil_current_a)
            append!(x, xs.capacitor_current_a)
            append!(x, xs.coil_voltage_v)
            append!(x, xs.winding_loss_state)
            append!(x, xs.winding_loss_voltage_v)
            append!(x, xs.terminal_voltage_v)
            append!(x, xs.terminal_current_a)
        end
        if hasproperty(xf, :event_state)
            append!(x, xf.event_state.previous_network_voltage_v)
        end
    end
    for valve in _runtime_devices_tuple(rt)
        if valve.snubber !== nothing
            push!(x, valve.snubber.capacitor_voltage_v, valve.snubber.previous_current_a,
                  valve.snubber.last_current_a, valve.snubber.last_branch_voltage_v)
        end
        if valve.extended_fidelity !== nothing && valve.extended_fidelity.junction_charge !== nothing
            jc = valve.extended_fidelity.junction_charge
            push!(x, jc.previous_voltage_v, jc.previous_charge_c, jc.last_charge_c)
        end
    end
    angle_indices = Int[]
    for u in _runtime_vsc_units_tuple(rt)
        cs = u.control_state
        if hasproperty(cs, :angle_rad)
            push!(x, atan(sin(cs.angle_rad), cos(cs.angle_rad)))
            push!(angle_indices, length(x))
            push!(x, cs.frequency_rad_per_s, cs.pll_integral_rad_per_s)
            push!(x, cs.direct_current_integral_v, cs.quadrature_current_integral_v, cs.zero_current_integral_v)
            push!(x, cs.filtered_active_power_w, cs.filtered_reactive_power_var)
            push!(x, cs.previous_current_alpha_a, cs.previous_current_beta_a)
        end
    end
    if hasproperty(rt, :firing_angle_rad) && hasproperty(rt, :control_integral)
        append!(x, vec(rt.firing_angle_rad))
        append!(x, vec(rt.control_integral))
    end
    if hasproperty(rt, :control_states)
        for st in rt.control_states
            for k in eachindex(st.continuous_state)
                if k <= length(st.circular_mask) && st.circular_mask[k]
                    push!(x, atan(sin(st.continuous_state[k]), cos(st.continuous_state[k])))
                    push!(angle_indices, length(x))
                else
                    push!(x, st.continuous_state[k])
                end
            end
        end
    end
    return x, angle_indices
end

_general_runtime_pack_state_vector(@nospecialize(integrator)) = first(_general_runtime_pack_state_vector_with_angle(integrator))

function _general_circuit_dominant_state_owner(@nospecialize(integrator), target_idx::Int)::Symbol
    rt = integrator.runtime
    lin = nonlinear_linear_system(rt.network)
    cur = length(lin.v)
    target_idx <= cur && return :nodal_network
    if hasproperty(rt.network, :accepted_state) &&
       hasproperty(rt.network.accepted_state, :constraint_current_a)
        nc = length(rt.network.accepted_state.constraint_current_a)
        if nc > 0
            cur += nc
            target_idx <= cur && return :ideal_voltage_constraints
        end
    end
    for elem in lin.elements
        if elem isa Branches.CapacitorBranch
            cur += 3
            target_idx <= cur && return :capacitor_branches
        elseif elem isa Branches.SeriesRLBranch
            cur += 3
            target_idx <= cur && return :inductive_branches
        elseif elem isa Branches.SeriesRLCBranch
            cur += 5
            target_idx <= cur && return :series_rlc_branches
        elseif elem isa Branches.CoupledSeriesRLBranch
            cur += 3 * length(elem.last_current)
            target_idx <= cur && return :inductive_branches
        end
    end
    for valve in _runtime_devices_tuple(rt)
        if valve.snubber !== nothing
            cur += 4
            target_idx <= cur && return :semiconductor_snubbers
        end
        if valve.extended_fidelity !== nothing && valve.extended_fidelity.junction_charge !== nothing
            cur += 3
            target_idx <= cur && return :semiconductor_junction_charge
        end
    end
    return :control_system_blocks
end

function _general_close_open_loop_circuit_lpfs!(@nospecialize(cand_in), @nospecialize(out_raw), period_s::Float64)
    rt_in = cand_in.runtime
    rt_out = out_raw.runtime
    (rt_in isa GeneralCircuitRuntime && rt_out isa GeneralCircuitRuntime) || return false
    controls = rt_out.study.circuit.controls
    consumed_signals = Set{Symbol}()
    for blk in controls
        if blk isa GeneralCircuits.SummingJunctionBlock
            for (ksig, _) in blk.inputs
                push!(consumed_signals, ksig)
            end
        elseif blk isa GeneralCircuits.FirstOrderFilterBlock
            push!(consumed_signals, blk.input_signal)
        elseif blk isa GeneralCircuits.PIControllerBlock
            push!(consumed_signals, blk.reference_signal, blk.measurement_signal)
            blk.feedforward_signal !== nothing && push!(consumed_signals, blk.feedforward_signal)
        elseif blk isa GeneralCircuits.SinglePhasePLLBlock
            push!(consumed_signals, blk.voltage_signal)
        elseif blk isa GeneralCircuits.CarrierPWMModulatorBlock
            push!(consumed_signals, blk.modulation_signal)
        elseif blk isa GeneralCircuits.ThyristorPhaseTriggerBlock
            blk.firing_angle_signal !== nothing && push!(consumed_signals, blk.firing_angle_signal)
        elseif blk isa GeneralCircuits.HysteresisComparatorBlock
            push!(consumed_signals, blk.input_signal)
        elseif blk isa GeneralCircuits.CustomEquationControlBlock
            for s in blk.input_signals
                push!(consumed_signals, s)
            end
        end
    end
    changed = false
    for (bidx, blk) in enumerate(controls)
        if blk isa GeneralCircuits.FirstOrderFilterBlock && !(blk.output_signal in consumed_signals)
            alpha_T = if blk.sample_period_s > 0.0
                n_s = max(1, round(Int, period_s / blk.sample_period_s))
                exp(-blk.sample_period_s / blk.time_constant_s)^n_s
            else
                exp(-period_s / blk.time_constant_s)
            end
            if alpha_T < 1.0 - 1.0e-9
                y0 = rt_in.control_states[bidx].continuous_state[1]
                y1 = rt_out.control_states[bidx].continuous_state[1]
                y_star = y0 + (y1 - y0) / (1.0 - alpha_T)
                rt_out.control_states[bidx].continuous_state[1] = y_star
                rt_out.control_states[bidx].held_outputs[1] = y_star
                rt_out.signal_bus[blk.output_signal] = y_star
                changed = true
            end
        end
    end
    return changed
end

function _general_runtime_unpack_state_vector!(
    @nospecialize(integrator),
    x::Vector{Float64};
    exact_affine_blend::Bool=false,
)
    rt = integrator.runtime
    lin = nonlinear_linear_system(rt.network)
    lin_old = copy(lin.v)
    idx = 1
    nv = length(lin.v)
    copyto!(lin.v, 1, x, idx, nv)
    idx += nv
    if hasproperty(rt.network, :accepted_state) &&
       hasproperty(rt.network.accepted_state, :constraint_current_a) &&
       !isempty(rt.network.accepted_state.constraint_current_a)
        nc_mna = length(rt.network.accepted_state.constraint_current_a)
        copyto!(rt.network.accepted_state.constraint_current_a, 1, x, idx, nc_mna)
        idx += nc_mna
    end
    for elem in lin.elements
        if elem isa Branches.CapacitorBranch
            elem.i_prev, elem.v_prev, elem.i_last = x[idx], x[idx + 1], x[idx + 2]
            idx += 3
        elseif elem isa Branches.SeriesRLBranch
            elem.i_prev, elem.v_prev, elem.i_last = x[idx], x[idx + 1], x[idx + 2]
            idx += 3
        elseif elem isa Branches.SeriesRLCBranch
            elem.i_prev = x[idx]
            elem.inductor_voltage_prev = x[idx + 1]
            elem.capacitor_voltage_prev = x[idx + 2]
            elem.v_prev = x[idx + 3]
            elem.i_last = x[idx + 4]
            idx += 5
        elseif elem isa Branches.CoupledSeriesRLBranch
            for arr in (elem.previous_current, elem.previous_voltage, elem.last_current)
                n = length(arr)
                n > 0 && copyto!(arr, 1, x, idx, n)
                idx += n
            end
        elseif elem isa Lines.CoupledFrequencyDependentLine
            st = elem.runtime_state
            for arr in (st.rational_state, st.previous_incident_wave, st.incident_wave,
                        st.outgoing_wave, st.terminal_voltage_v, st.terminal_current_a,
                        st.history_current_a, elem.voltage_workspace_v)
                n = length(arr)
                n > 0 && copyto!(arr, 1, x, idx, n)
                idx += n
            end
            CoupledLineRuntime._runtime_history_output!(st)
            pwr = dot(st.terminal_voltage_v, st.terminal_current_a)
            st.previous_terminal_power_w = pwr
            st.terminal_power_w = pwr
            st.cumulative_supplied_energy_j = 0.0
            st.minimum_cumulative_supplied_energy_j = 0.0
            st.initialization_kind = :periodic_equilibrium
        elseif elem isa Lines.CoupledDelayedFrequencyDependentLine
            st = elem.runtime_state
            for arr in (st.outgoing_history, st.previous_local_voltage_v, st.previous_series_current_a,
                        st.relaxation_current_a, st.terminal_voltage_v, st.terminal_current_a,
                        st.history_current_a, elem.voltage_workspace_v)
                n = length(arr)
                n > 0 && copyto!(arr, 1, x, idx, n)
                idx += n
            end
            st.dissipated_energy_j = 0.0
            st.terminal_work_j = st.in_flight_energy_j + st.relaxation_energy_j
        end
    end
    for xf in _runtime_transformers_tuple(rt)
        if hasproperty(xf, :accepted_state)
            xs = xf.accepted_state
            for arr in (xs.coil_current_a, xs.capacitor_current_a, xs.coil_voltage_v,
                        xs.winding_loss_state, xs.winding_loss_voltage_v,
                        xs.terminal_voltage_v, xs.terminal_current_a)
                n = length(arr)
                n > 0 && copyto!(arr, 1, x, idx, n)
                idx += n
            end
        end
        if hasproperty(xf, :event_state)
            arr = xf.event_state.previous_network_voltage_v
            n = length(arr)
            n > 0 && copyto!(arr, 1, x, idx, n)
            idx += n
        end
        hasproperty(xf, :accepted_state) && _statcom_reset_transformer_energy_accounting!(xf)
    end
    for valve in _runtime_devices_tuple(rt)
        if valve.snubber !== nothing
            valve.snubber.capacitor_voltage_v = x[idx]
            valve.snubber.previous_current_a = x[idx + 1]
            valve.snubber.last_current_a = x[idx + 2]
            valve.snubber.last_branch_voltage_v = x[idx + 3]
            idx += 4
        end
        if valve.extended_fidelity !== nothing && valve.extended_fidelity.junction_charge !== nothing
            jc = valve.extended_fidelity.junction_charge
            jc.previous_voltage_v = x[idx]
            jc.previous_charge_c = x[idx + 1]
            jc.last_charge_c = x[idx + 2]
            idx += 3
        end
    end
    for u in _runtime_vsc_units_tuple(rt)
        cs = u.control_state
        if hasproperty(cs, :angle_rad)
            cs.angle_rad = mod(x[idx], 2.0 * pi)
            cs.frequency_rad_per_s = x[idx + 1]
            cs.pll_integral_rad_per_s = x[idx + 2]
            cs.direct_current_integral_v = x[idx + 3]
            cs.quadrature_current_integral_v = x[idx + 4]
            cs.zero_current_integral_v = x[idx + 5]
            cs.filtered_active_power_w = x[idx + 6]
            cs.filtered_reactive_power_var = x[idx + 7]
            cs.previous_current_alpha_a = x[idx + 8]
            cs.previous_current_beta_a = x[idx + 9]
            idx += 10
        end
        if hasproperty(u, :pole_nodes) && hasproperty(u, :dc_positive_node) &&
           hasproperty(u, :dc_negative_node) && hasproperty(u, :controlled_valves) &&
           hasproperty(u, :freewheel_diodes)
            dv_pos = lin.v[u.dc_positive_node] - lin_old[u.dc_positive_node]
            dv_neg = lin.v[u.dc_negative_node] - lin_old[u.dc_negative_node]
            for p in 1:length(u.pole_nodes)
                if !exact_affine_blend
                    upper_closed = u.controlled_valves[2p - 1].closed || u.freewheel_diodes[2p - 1].closed
                    lower_closed = u.controlled_valves[2p].closed || u.freewheel_diodes[2p].closed
                    if upper_closed && !lower_closed
                        lin.v[u.pole_nodes[p]] = lin_old[u.pole_nodes[p]] + dv_pos
                    elseif lower_closed && !upper_closed
                        lin.v[u.pole_nodes[p]] = lin_old[u.pole_nodes[p]] + dv_neg
                    end
                end
                if hasproperty(u, :bridge_legs) && p <= length(u.bridge_legs)
                    leg = u.bridge_legs[p]
                    leg.last_dc_positive_voltage_v = lin.v[u.dc_positive_node]
                    leg.last_ac_terminal_voltage_v = lin.v[u.pole_nodes[p]]
                    leg.last_dc_negative_voltage_v = lin.v[u.dc_negative_node]
                end
            end
            if !exact_affine_blend
                for valve in (u.controlled_valves..., u.freewheel_diodes...)
                    v_ab = (valve.a == 0 ? 0.0 : lin.v[valve.a]) - (valve.b == 0 ? 0.0 : lin.v[valve.b])
                    dv_ab = v_ab - valve.last_voltage
                    abs(dv_ab) == 0.0 && continue
                    valve.last_voltage = v_ab
                    if valve.snubber !== nothing
                        valve.snubber.capacitor_voltage_v += dv_ab
                        valve.snubber.last_branch_voltage_v = v_ab
                    end
                    if valve.extended_fidelity !== nothing
                        fid = valve.extended_fidelity
                        fid.previous_terminal_voltage_v = v_ab
                        if fid.junction_charge !== nothing
                            jc = fid.junction_charge
                            dv_jc = v_ab - jc.previous_voltage_v
                            if abs(dv_jc) > 0.0
                                dq = jc.last_capacitance_f * dv_jc
                                jc.previous_voltage_v = v_ab
                                jc.previous_charge_c += dq
                                jc.last_charge_c += dq
                            end
                        end
                    end
                end
            end
        end
    end
    if hasproperty(rt, :firing_angle_rad) && hasproperty(rt, :control_integral)
        nf = length(rt.firing_angle_rad)
        nf > 0 && copyto!(rt.firing_angle_rad, 1, x, idx, nf)
        idx += nf
        nc = length(rt.control_integral)
        nc > 0 && copyto!(rt.control_integral, 1, x, idx, nc)
        idx += nc
    end
    if hasproperty(rt, :control_states)
        for st in rt.control_states
            for k in eachindex(st.continuous_state)
                if k <= length(st.circular_mask) && st.circular_mask[k]
                    st.continuous_state[k] = mod(x[idx], 2.0 * pi)
                else
                    st.continuous_state[k] = x[idx]
                end
                idx += 1
            end
        end
    end
    if rt isa GeneralCircuitRuntime
        for valve in rt.valves
            valve.last_voltage = Branches.branch_voltage(lin.v, valve.a, valve.b)
        end
        _refresh_circuit_probes!(rt, rt.time_s)
        _evaluate_circuit_controls!(rt, rt.time_s, 0.0; initialize_only=true)
        rt.initial_stored_energy_j = _circuit_stored_energy_j(rt)
        rt.previous_source_power_w = _circuit_source_power_w(rt, rt.time_s)
        rt.previous_dissipated_power_w = _circuit_dissipated_power_w(rt, rt.time_s)
    end
    dt = hasproperty(rt, :study) && hasproperty(rt.study, :specification) &&
        hasproperty(rt.study.specification, :timing) ?
        rt.study.specification.timing.fixed_step_s :
        (hasproperty(rt, :study) && hasproperty(rt.study, :timestep_s) ? Float64(rt.study.timestep_s) : 50.0e-6)
    for bt in _runtime_bridge_topologies_tuple(rt)
        Branches.refresh_accepted_dependents!(bt, lin.v, dt)
    end
    return integrator
end

function _pack_all_vsc_sequences(@nospecialize(rt))
    out = Float64[]
    for u in _runtime_vsc_units_tuple(rt)
        if hasproperty(u.control_state, :sequence)
            append!(out, _statcom_pack_sequence_vec(u.control_state.sequence))
        end
    end
    return out
end

function _unpack_all_vsc_sequences!(@nospecialize(rt), seq_vec::Vector{Float64})
    isempty(seq_vec) && return rt
    offset = 1
    for u in _runtime_vsc_units_tuple(rt)
        if hasproperty(u.control_state, :sequence)
            seq = u.control_state.sequence
            n = 6 * length(seq.samples)
            _statcom_unpack_sequence_vec!(seq, seq_vec[offset:(offset + n - 1)])
            offset += n
        end
    end
    return rt
end

function _general_close_all_vsc_observer_lpfs!(@nospecialize(cand_in), @nospecialize(out_raw), period_s::Float64)
    units_in = _runtime_vsc_units_tuple(cand_in.runtime)
    units_out = _runtime_vsc_units_tuple(out_raw.runtime)
    changed = false
    for (uin, uout) in zip(units_in, units_out)
        hasproperty(uout, :parameters) && hasproperty(uout.parameters, :controller) || continue
        ctrl = uout.parameters.controller
        if ctrl.family in (
            SwitchDetailedVSC.SynchronousPLLGridFollowing,
            SwitchDetailedVSC.StationaryResonantGridFollowing,
        )
            cs0 = uin.control_state
            cs1 = uout.control_state
            n_ctrl = max(1, round(Int, period_s / ctrl.control_period_s))
            ap = exp(-ctrl.control_period_s / ctrl.power_filter_time_constant_s)^n_ctrl
            avi = exp(-ctrl.control_period_s / ctrl.virtual_current_filter_time_constant_s)^n_ctrl
            cs1.filtered_active_power_w = cs0.filtered_active_power_w +
                (cs1.filtered_active_power_w - cs0.filtered_active_power_w) / (1.0 - ap)
            cs1.filtered_reactive_power_var = cs0.filtered_reactive_power_var +
                (cs1.filtered_reactive_power_var - cs0.filtered_reactive_power_var) / (1.0 - ap)
            cs1.previous_current_alpha_a = cs0.previous_current_alpha_a +
                (cs1.previous_current_alpha_a - cs0.previous_current_alpha_a) / (1.0 - avi)
            cs1.previous_current_beta_a = cs0.previous_current_beta_a +
                (cs1.previous_current_beta_a - cs0.previous_current_beta_a) / (1.0 - avi)
            changed = true
        end
    end
    return changed
end

function _general_runtime_pack_thermal(@nospecialize(rt))
    devs = _runtime_devices_tuple(rt)
    return [copy(d.extended_fidelity.thermal.node_temperature_k)
            for d in devs if d.extended_fidelity !== nothing && d.extended_fidelity.thermal !== nothing]
end

function _general_runtime_unpack_thermal!(@nospecialize(rt), temps::Vector{Vector{Float64}})
    k = 0
    for d in _runtime_devices_tuple(rt)
        if d.extended_fidelity !== nothing && d.extended_fidelity.thermal !== nothing
            k += 1
            th = d.extended_fidelity.thermal
            copyto!(th.node_temperature_k, temps[k])
            th.last_stored_energy_j = Nonlinear.power_semiconductor_thermal_stored_energy(th)
            th.last_ambient_heat_flow_w =
                (th.node_temperature_k[end] - th.ambient_temperature_k) / th.resistance_k_per_w[end]
        end
    end
    return rt
end

function _general_runtime_thermal_propagators(@nospecialize(rt), dt::Float64, period_ticks::Int)
    groups = Tuple{Vector{Float64},Vector{Float64}}[]
    group_of_dev = Int[]
    for d in _runtime_devices_tuple(rt)
        if d.extended_fidelity !== nothing && d.extended_fidelity.thermal !== nothing
            th = d.extended_fidelity.thermal
            key = (collect(Float64, th.capacitance_j_per_k), collect(Float64, th.resistance_k_per_w))
            gidx = findfirst(==(key), groups)
            if gidx === nothing
                push!(groups, key)
                gidx = length(groups)
            end
            push!(group_of_dev, gidx)
        end
    end
    props = [_cauer_stage_propagator(C, R, dt)^period_ticks for (C, R) in groups]
    return props, group_of_dev
end

function _general_normalize_periodic_integrator!(@nospecialize(integrator), period_s::Float64, start_time_s::Float64)
    rt = integrator.runtime
    rt.time_s = start_time_s
    hasproperty(rt, :source_energy_j) && (rt.source_energy_j = 0.0)
    hasproperty(rt, :external_energy_j) && (rt.external_energy_j = 0.0)
    hasproperty(rt, :dissipated_energy_j) && (rt.dissipated_energy_j = 0.0)
    hasproperty(rt, :linear_companion_energy_residual_j) && (rt.linear_companion_energy_residual_j = 0.0)
    rt.last_kcl_residual_a = 0.0
    hasproperty(rt, :maximum_relative_charge_residual) && (rt.maximum_relative_charge_residual = 0.0)
    hasproperty(rt, :maximum_relative_flux_residual) && (rt.maximum_relative_flux_residual = 0.0)
    hasproperty(rt, :events) && empty!(rt.events)
    if hasproperty(rt, :boundary_occurrences)
        empty!(rt.boundary_occurrences)
        hasproperty(rt, :next_boundary_index) && (rt.next_boundary_index = 1)
        hasproperty(rt, :next_command_index) && (rt.next_command_index = 1)
        hasproperty(rt, :dispatch_count) && (rt.dispatch_count = 0)
        hasproperty(rt, :measurement_count) && (rt.measurement_count = 0)
    end
    for u in _runtime_vsc_units_tuple(rt)
        u === rt && continue
        if hasproperty(u, :boundary_occurrences)
            empty!(u.boundary_occurrences)
            hasproperty(u, :next_boundary_index) && (u.next_boundary_index = 1)
            hasproperty(u, :next_command_index) && (u.next_command_index = 1)
            hasproperty(u, :dispatch_count) && (u.dispatch_count = 0)
            hasproperty(u, :measurement_count) && (u.measurement_count = 0)
        end
    end
    lin = nonlinear_linear_system(rt.network)
    for elem in lin.elements
        if elem isa Lines.CoupledFrequencyDependentLine
            st = elem.runtime_state
            pwr = dot(st.terminal_voltage_v, st.terminal_current_a)
            st.previous_terminal_power_w = pwr
            st.terminal_power_w = pwr
            st.cumulative_supplied_energy_j = 0.0
            st.minimum_cumulative_supplied_energy_j = 0.0
            st.maximum_kcl_residual_a = 0.0
            st.accepted_time_s = start_time_s
            st.accepted_step_count = 0
            st.accepted_substep_count = 0
            st.accepted_substep_duration_s = 0.0
            st.initialization_kind = :periodic_equilibrium
        elseif elem isa Lines.CoupledDelayedFrequencyDependentLine
            st = elem.runtime_state
            old_tick = st.accepted_step_count
            H = st.preparation.history_length
            if mod(old_tick, H) != 0
                old_hist = copy(st.outgoing_history)
                for k in 1:H
                    st.outgoing_history[:, :, k] .= @view old_hist[:, :, mod1(old_tick + k, H)]
                end
            end
            st.accepted_step_count = 0
            st.accepted_time_s = start_time_s
            st.dissipated_energy_j = 0.0
            st.terminal_work_j = st.in_flight_energy_j + st.relaxation_energy_j
            st.maximum_kcl_residual_a = 0.0
        end
    end
    for valve in _runtime_devices_tuple(rt)
        drv = valve.gate_driver
        if drv !== nothing
            dh = max(period_s, drv.turn_on_delay_s, drv.turn_off_delay_s, drv.dead_time_s, drv.minimum_pulse_width_s)
            drv.pending_transition_time_s = _statcom_shift_time(drv.pending_transition_time_s, period_s)
            drv.last_command_time_s = _statcom_canonical_past_time(_statcom_shift_time(drv.last_command_time_s, period_s), start_time_s, dh)
            drv.last_turn_on_time_s = _statcom_canonical_past_time(_statcom_shift_time(drv.last_turn_on_time_s, period_s), start_time_s, dh)
            drv.last_turn_off_time_s = _statcom_canonical_past_time(_statcom_shift_time(drv.last_turn_off_time_s, period_s), start_time_s, dh)
            drv.command_count = 0
            drv.transition_count = 0
            drv.filtered_pulse_count = 0
        end
        valve.last_evaluation_time_s = start_time_s
        valve.last_transition_time_s = _statcom_canonical_past_time(_statcom_shift_time(valve.last_transition_time_s, period_s), start_time_s, period_s)
        valve.semiconductor_dissipated_energy_j = 0.0
        valve.topology_transition_count = 0
        valve.snubber === nothing || (valve.snubber.dissipated_energy_j = 0.0)
        if valve.extended_fidelity !== nothing
            fid = valve.extended_fidelity
            fid.candidate_time_s = _statcom_shift_time(fid.candidate_time_s, period_s)
            fid.candidate_prepared = false
            fid.pending_event_current_a = 0.0
            fid.pending_event_blocking_voltage_v = 0.0
            fid.companion_energy_residual_j = 0.0
            fid.accepted_topology_transition_count = 0
            if fid.recovered_charge !== nothing
                rc = fid.recovered_charge
                rc.recovery_start_time_s = _statcom_canonical_past_time(_statcom_shift_time(rc.recovery_start_time_s, period_s), start_time_s, period_s)
                rc.last_recovery_zero_time_s = _statcom_canonical_past_time(_statcom_shift_time(rc.last_recovery_zero_time_s, period_s), start_time_s, period_s)
                rc.cumulative_recovered_charge_c = 0.0
                rc.recovery_zero_event_count = 0
                if rc.stored_charge_c > 0.0
                    fid.candidate_recovery_charge_c = rc.stored_charge_c
                    rc.episode = rc.recovery_active ?
                        Nonlinear._power_semiconductor_recovery_episode(:active, rc.recovery_start_time_s, start_time_s) :
                        nothing
                else
                    fid.candidate_recovery_charge_c = 0.0
                    rc.episode = nothing
                end
            end
            if fid.turn_off_tail !== nothing
                fid.turn_off_tail.turn_off_time_s = _statcom_canonical_past_time(_statcom_shift_time(fid.turn_off_tail.turn_off_time_s, period_s), start_time_s, period_s)
                fid.turn_off_tail.last_cutoff_time_s = _statcom_canonical_past_time(_statcom_shift_time(fid.turn_off_tail.last_cutoff_time_s, period_s), start_time_s, period_s)
                fid.turn_off_tail.cutoff_event_count = 0
            end
            if fid.switching_energy !== nothing
                fid.switching_energy.cumulative_turn_on_energy_j = 0.0
                fid.switching_energy.cumulative_turn_off_energy_j = 0.0
                fid.switching_energy.cumulative_reverse_recovery_energy_j = 0.0
                fid.switching_energy.last_event_transition_count = 0
                fid.switching_energy.last_reverse_recovery_start_time_s = _statcom_canonical_past_time(
                    _statcom_shift_time(fid.switching_energy.last_reverse_recovery_start_time_s, period_s),
                    start_time_s,
                    period_s,
                )
            end
            if fid.thermal !== nothing
                fid.thermal.cumulative_input_energy_j = 0.0
                fid.thermal.cumulative_ambient_energy_j = 0.0
            end
        end
    end
    for bt in _runtime_bridge_topologies_tuple(rt)
        hasproperty(bt, :transition_count) && (bt.transition_count = 0)
        hasproperty(bt, :refusal_count) && (bt.refusal_count = 0)
        hasproperty(bt, :dissipated_energy_j) && (bt.dissipated_energy_j = 0.0)
    end
    for xf in _runtime_transformers_tuple(rt)
        if hasproperty(xf, :accepted_state)
            xf.accepted_state.accepted_time_s = start_time_s
            xf.accepted_state.accepted_step_count = 0
            hasproperty(xf, :prepared) && (xf.prepared = false)
            hasproperty(xf, :prepared_from_step) && (xf.prepared_from_step = 0)
            _statcom_reset_transformer_energy_accounting!(xf)
        end
    end
    if hasproperty(rt, :pulse_end_time_s) && hasproperty(rt, :commutation_start_time_s)
        for i in eachindex(rt.pulse_end_time_s)
            shifted_p = _statcom_shift_time(rt.pulse_end_time_s[i], period_s)
            rt.pulse_end_time_s[i] = shifted_p < start_time_s ?
                _statcom_canonical_past_time(shifted_p, start_time_s, period_s) : shifted_p
        end
        for i in eachindex(rt.commutation_start_time_s)
            shifted_c = _statcom_shift_time(rt.commutation_start_time_s[i], period_s)
            rt.commutation_start_time_s[i] = rt.commutation_active[i] ?
                shifted_c : _statcom_canonical_past_time(shifted_c, start_time_s, period_s)
        end
        if hasproperty(rt, :commutation_failure) && !any(rt.commutation_active) &&
           hasproperty(rt, :study) && hasproperty(rt.study, :extinction_margin_rad) &&
           all(>=(rt.study.extinction_margin_rad), @view(rt.extinction_angle_rad[2, :]))
            fill!(rt.commutation_failure, false)
        end
    end
    vsc_units = _runtime_vsc_units_tuple(rt)
    scheds = _integrator_schedulers_tuple(integrator)
    for u in vsc_units
        u.control_state.angle_rad = mod(u.control_state.angle_rad, 2.0 * pi)
        u.control_state.sample_count = 0
        hasproperty(u.control_state, :saturation_count) && (u.control_state.saturation_count = 0)
        hasproperty(u.control_state, :pll_loss_count) && (u.control_state.pll_loss_count = 0)
        hasproperty(u.control_state, :refusal_count) && (u.control_state.refusal_count = 0)
        if hasproperty(u.control_state, :sequence)
            SwitchDetailedVSC._synchronize_vsc_sequence_sums!(u.control_state.sequence)
        end
        if hasproperty(u, :held_measurement)
            hm = u.held_measurement
            u.held_measurement = typeof(hm)(
                hm.phase_voltage_v, hm.converter_current_a, hm.grid_current_a,
                hm.filter_voltage_v, hm.neutral_current_a, hm.dc_link_voltage_v, hm.time_s - period_s,
            )
        end
        if hasproperty(u, :held_command)
            hc = u.held_command
            u.held_command = typeof(hc)(
                hc.controller_family, hc.wire_form, hc.duties, hc.pole_voltage_reference_v,
                hc.phase_current_reference_a, mod(hc.angle_rad, 2.0 * pi), hc.frequency_hz,
                hc.active_power_w, hc.reactive_power_var, hc.positive_sequence_voltage_v,
                hc.negative_sequence_voltage_v, hc.zero_sequence_voltage_v,
                hc.sequence_extractor_settled, hc.limited, hc.mode, hc.request_disposition,
            )
        end
        if hasproperty(u, :bridge_legs) && u.bridge_legs !== nothing
            for leg in u.bridge_legs
                leg.last_command_time_s = _statcom_canonical_past_time(
                    _statcom_shift_time(leg.last_command_time_s, period_s),
                    start_time_s,
                    max(period_s, leg.commutation_dead_time_s),
                )
                leg.command_count = 0
                leg.shoot_through_rejection_count = 0
                leg.block_count = 0
                leg.restart_count = 0
            end
        end
        if hasproperty(u, :protection) && u.protection !== nothing && hasproperty(u, :parameters) &&
           hasproperty(u.parameters, :protection)
            ph = max(period_s, u.parameters.protection.trip_delay_s, u.parameters.protection.restart_delay_s)
            u.protection.violation_start_s = _statcom_canonical_past_time(
                _statcom_shift_time(u.protection.violation_start_s, period_s),
                start_time_s,
                ph,
            )
            u.protection.healthy_start_s = _statcom_canonical_past_time(
                _statcom_shift_time(u.protection.healthy_start_s, period_s),
                start_time_s,
                ph,
            )
            u.protection.trip_count = 0
            u.protection.restart_count = 0
        end
        if hasproperty(u, :subtick_pwm_fall_time_s)
            for lidx in eachindex(u.subtick_pwm_fall_time_s)
                u.subtick_pwm_fall_time_s[lidx] = _statcom_shift_time(u.subtick_pwm_fall_time_s[lidx], period_s)
            end
        end
    end
    for (sidx, sched) in enumerate(scheds)
        ticks = round(Int, period_s / sched.tick_s)
        u_match = sidx <= length(vsc_units) ? vsc_units[sidx] : nothing
        for task in sched.tasks
            if task isa ExactSampledTask
                task.next_tick -= ticks
                task.last_execution_tick = task.last_execution_tick == typemin(Int) ? typemin(Int) : task.last_execution_tick - ticks
                task.execution_count = 0
            elseif task isa ExactSampledControlTask
                task.next_tick -= ticks
                task.last_sample_tick = task.last_sample_tick == typemin(Int) ? typemin(Int) : task.last_sample_tick - ticks
                task.last_write_tick = task.last_write_tick == typemin(Int) ? typemin(Int) : task.last_write_tick - ticks
                task.sample_count = 0
                task.write_count = 0
                if u_match !== nothing && hasproperty(u_match, :held_command)
                    task.held_output = u_match.held_command
                end
                for i in eachindex(task.pending)
                    p = task.pending[i]
                    pv = p.value
                    pv2 = typeof(pv)(
                        pv.controller_family, pv.wire_form, pv.duties, pv.pole_voltage_reference_v,
                        pv.phase_current_reference_a, mod(pv.angle_rad, 2.0 * pi), pv.frequency_hz,
                        pv.active_power_w, pv.reactive_power_var, pv.positive_sequence_voltage_v,
                        pv.negative_sequence_voltage_v, pv.zero_sequence_voltage_v,
                        pv.sequence_extractor_settled, pv.limited, pv.mode, pv.request_disposition,
                    )
                    task.pending[i] = typeof(p)(p.release_tick - ticks, p.sample_tick - ticks, p.sample_index, pv2)
                end
            elseif task isa ExactPWMTask
                task.next_carrier_tick -= ticks
                task.next_edge_tick = task.next_edge_tick == typemax(Int) ? typemax(Int) : task.next_edge_tick - ticks
                task.last_edge_tick = task.last_edge_tick == typemin(Int) ? typemin(Int) : task.last_edge_tick - ticks
                task.cycle_count = 0
                task.edge_count = 0
                empty!(task.occurrences)
            end
        end
        empty!(sched.occurrences)
    end
    if hasproperty(rt, :control_states) && hasproperty(rt, :study) && hasproperty(rt.study, :timestep_s)
        pticks_ctrl = round(Int, period_s / Float64(rt.study.timestep_s))
        for st in rt.control_states
            if st.sample_period_s > 0.0
                st.next_sample_tick = max(0, st.next_sample_tick - pticks_ctrl)
            end
            for k in eachindex(st.continuous_state)
                if k <= length(st.circular_mask) && st.circular_mask[k]
                    st.continuous_state[k] = mod(st.continuous_state[k], 2.0 * pi)
                end
            end
        end
    end
    if rt isa GeneralCircuitRuntime
        rt.switching_event_count = 0
        rt.initial_stored_energy_j = _circuit_stored_energy_j(rt)
        rt.previous_source_power_w = _circuit_source_power_w(rt, start_time_s)
        rt.previous_dissipated_power_w = _circuit_dissipated_power_w(rt, start_time_s)
    end
    integrator.transaction = TimestepTransaction(rt)
    rt.network.transaction = TimestepTransaction(rt.network.accepted_state)
    nn_mod = parentmodule(typeof(rt.network))
    isdefined(nn_mod, :_invalidate_system_scratch!) && nn_mod._invalidate_system_scratch!(rt.network)
    rt.network.solve_count = 0
    integrator.accepted_step_index = 0
    integrator.completed = false
    integrator.failed = false
    integrator.last_failure = nothing
    integrator.recorder.write_index = 1
    return integrator
end

function _facts_state_records_from_descriptor(desc::StudyCore.ModelStateRoleDescriptor)
    records = FACTSLCCSystems.FACTSLCCInitializationStateRecord[]
    for g in desc.differential_groups
        g.dimension > 0 && push!(records, FACTSLCCSystems.FACTSLCCInitializationStateRecord(
            g.owner, :differential, g.dimension, :periodic_orbit_solve,
        ))
    end
    for g in desc.algebraic_groups
        g.dimension > 0 && push!(records, FACTSLCCSystems.FACTSLCCInitializationStateRecord(
            g.owner, :algebraic, g.dimension, :consistent_nodal_reconstruction,
        ))
    end
    for g in desc.history_groups
        g.dimension > 0 && push!(records, FACTSLCCSystems.FACTSLCCInitializationStateRecord(
            g.owner, :delayed_history, g.dimension, :periodic_companion_and_delay_closure,
        ))
    end
    for sw in desc.discrete_switching_owners
        sw.device_count > 0 && push!(records, FACTSLCCSystems.FACTSLCCInitializationStateRecord(
            sw.owner, :discrete, sw.device_count, :mode_closed_switching_schedule,
        ))
    end
    if !isempty(desc.hardware_fixed_grid_tasks)
        push!(records, FACTSLCCSystems.FACTSLCCInitializationStateRecord(
            :fixed_grid_hardware_scheduler, :scheduler, length(desc.hardware_fixed_grid_tasks), :exact_integer_tick_preservation,
        ))
    end
    return records
end

function _solve_anderson_weights(
    R_hist::Vector{Vector{Float64}},
    reg_rel::Float64=1.0e-10,
    max_gamma_l1::Float64=10.0,
)
    p = length(R_hist)
    p == 1 && return Float64[1.0]
    m = p - 1
    r_last = R_hist[end]
    dR = hcat([R_hist[j + 1] .- R_hist[j] for j in 1:m]...)
    cscales = Float64[max(norm(@view(dR[:, j])), 1.0e-30) for j in 1:m]
    dRn = similar(dR)
    for j in 1:m
        dRn[:, j] .= @view(dR[:, j]) ./ cscales[j]
    end
    F = svd(dRn)
    smax = isempty(F.S) ? 0.0 : F.S[1]
    reg = reg_rel * max(smax, 1.0)
    gamma_n = zeros(Float64, m)
    for j in eachindex(F.S)
        s = F.S[j]
        if s > 1.0e-12 * smax
            w = s / (s^2 + reg^2)
            gamma_n .+= (dot(F.U[:, j], r_last) * w) .* F.Vt[j, :]
        end
    end
    gamma = gamma_n ./ cscales
    if sum(abs, gamma) > max_gamma_l1
        gamma .*= (max_gamma_l1 / sum(abs, gamma))
    end
    alpha = zeros(Float64, p)
    alpha[p] = 1.0
    for j in 1:m
        alpha[j + 1] -= gamma[j]
        alpha[j]     += gamma[j]
    end
    return alpha
end

function _project_all_vsc_plls_to_synchronous_manifold!(@nospecialize(integrator))
    units = _runtime_vsc_units_tuple(integrator.runtime)
    ctasks = _integrator_controller_tasks_tuple(integrator)
    for (uidx, u) in enumerate(units)
        hasproperty(u, :parameters) && hasproperty(u.parameters, :controller) || continue
        ctrl = u.parameters.controller
        ctrl.family in (
            SwitchDetailedVSC.SynchronousPLLGridFollowing,
            SwitchDetailedVSC.StationaryResonantGridFollowing,
        ) || continue
        cs = u.control_state
        hasproperty(cs, :sequence) || continue
        sq = cs.sequence
        mag = hypot(sq.positive_direct_sum_v, sq.positive_quadrature_sum_v)
        if sq.retained_sample_count == length(sq.samples) && mag > 1.0
            d_align = atan(sq.positive_quadrature_sum_v, sq.positive_direct_sum_v)
            _rotate_vsc_sequence_ring!(sq, d_align)
            c_al = cos(d_align)
            s_al = sin(d_align)
            id_old = cs.direct_current_integral_v
            iq_old = cs.quadrature_current_integral_v
            cs.direct_current_integral_v = c_al * id_old + s_al * iq_old
            cs.quadrature_current_integral_v = -s_al * id_old + c_al * iq_old
            cs.angle_rad = mod(cs.angle_rad + d_align, 2.0 * pi)
            cs.pll_integral_rad_per_s = 0.0
            cs.frequency_rad_per_s = 2.0 * pi * u.parameters.frequency_hz
            cs.pll_locked = true
            f_nom = u.parameters.frequency_hz
            if hasproperty(u, :held_command)
                hc = u.held_command
                new_hc = typeof(hc)(
                    hc.controller_family, hc.wire_form, hc.duties, hc.pole_voltage_reference_v,
                    hc.phase_current_reference_a, mod(hc.angle_rad + d_align, 2.0 * pi), f_nom,
                    hc.active_power_w, hc.reactive_power_var, hc.positive_sequence_voltage_v,
                    hc.negative_sequence_voltage_v, hc.zero_sequence_voltage_v,
                    hc.sequence_extractor_settled, hc.limited, hc.mode, hc.request_disposition,
                )
                u.held_command = new_hc
                cs.held_duties = new_hc.duties
                cs.held_pole_voltage_reference_v = new_hc.pole_voltage_reference_v
                if uidx <= length(ctasks)
                    ct = ctasks[uidx]
                    ct.held_output = new_hc
                    for i in eachindex(ct.pending)
                        pend = ct.pending[i]
                        pv = pend.value
                        new_pv = typeof(pv)(
                            pv.controller_family, pv.wire_form, pv.duties, pv.pole_voltage_reference_v,
                            pv.phase_current_reference_a, mod(pv.angle_rad + d_align, 2.0 * pi), f_nom,
                            pv.active_power_w, pv.reactive_power_var, pv.positive_sequence_voltage_v,
                            pv.negative_sequence_voltage_v, pv.zero_sequence_voltage_v,
                            pv.sequence_extractor_settled, pv.limited, pv.mode, pv.request_disposition,
                        )
                        ct.pending[i] = typeof(pend)(pend.release_tick, pend.sample_tick, pend.sample_index, new_pv)
                    end
                end
            end
        end
    end
    return integrator
end

function _general_pack_differential_subspace_with_observers(@nospecialize(integrator))
    rt = integrator.runtime
    lin = nonlinear_linear_system(rt.network)
    x = Float64[]
    scales = Float64[]
    angle_indices = Int[]
    obs_lpf_indices = Int[]
    xf_i_base = maximum(
        (
            (hasproperty(xf, :preparation) && hasproperty(xf.preparation, :specification)) ?
            (0.5 * xf.preparation.specification.rated_power_va /
             (sqrt(3.0) * max(xf.preparation.specification.rated_voltage_v, 1.0))) : 5.0
            for xf in _runtime_transformers_tuple(rt)
        );
        init=5.0,
    )
    rl_i_scale = max(
        5.0,
        xf_i_base,
        maximum((abs(e.i_last) for e in lin.elements if e isa Branches.SeriesRLBranch); init=5.0),
    )
    for elem in lin.elements
        if elem isa Branches.CapacitorBranch
            push!(x, elem.v_prev)
            push!(scales, max(10.0, abs(elem.v_prev)))
        elseif elem isa Branches.SeriesRLBranch
            push!(x, elem.i_last)
            push!(scales, rl_i_scale)
        elseif elem isa Branches.SeriesRLCBranch
            push!(x, elem.i_last, elem.capacitor_voltage_prev)
            push!(scales, rl_i_scale, max(10.0, abs(elem.capacitor_voltage_prev)))
        elseif elem isa Lines.CoupledFrequencyDependentLine
            st = elem.runtime_state
            for arr in (st.rational_state, st.previous_incident_wave, st.incident_wave, st.outgoing_wave)
                s_arr = max(1.0, maximum(abs, arr; init=1.0))
                append!(x, arr)
                append!(scales, fill(s_arr, length(arr)))
            end
        elseif elem isa Lines.CoupledDelayedFrequencyDependentLine
            st = elem.runtime_state
            for arr in (vec(st.outgoing_history), vec(st.relaxation_current_a))
                s_arr = max(1.0, maximum(abs, arr; init=1.0))
                append!(x, arr)
                append!(scales, fill(s_arr, length(arr)))
            end
        end
    end
    for xf in _runtime_transformers_tuple(rt)
        if hasproperty(xf, :accepted_state)
            xs = xf.accepted_state
            xf_rated_i = (hasproperty(xf, :preparation) && hasproperty(xf.preparation, :specification)) ?
                (0.5 * xf.preparation.specification.rated_power_va /
                 (sqrt(3.0) * max(xf.preparation.specification.rated_voltage_v, 1.0))) : 5.0
            sc_i = max(5.0, xf_rated_i, maximum(abs, xs.coil_current_a; init=5.0))
            append!(x, xs.coil_current_a)
            append!(scales, fill(sc_i, length(xs.coil_current_a)))
            if !isempty(xs.winding_loss_state)
                sc_w = max(1.0, maximum(abs, xs.winding_loss_state; init=1.0))
                append!(x, xs.winding_loss_state)
                append!(scales, fill(sc_w, length(xs.winding_loss_state)))
            end
        end
    end
    for u in _runtime_vsc_units_tuple(rt)
        cs = u.control_state
        if hasproperty(cs, :angle_rad)
            p_sc = hasproperty(u, :parameters) && hasproperty(u.parameters, :rated_power_va) ?
                max(500.0, u.parameters.rated_power_va) : 5000.0
            v_sc = hasproperty(u, :parameters) && hasproperty(u.parameters, :dc_source_voltage_v) ?
                max(50.0, u.parameters.dc_source_voltage_v) : 400.0
            i_sc = hasproperty(u, :parameters) && hasproperty(u.parameters, :current_limit_a) ?
                max(5.0, 0.25 * u.parameters.current_limit_a) : 25.0
            w_sc = hasproperty(u, :parameters) && hasproperty(u.parameters, :frequency_hz) ?
                max(10.0, 2.0 * pi * u.parameters.frequency_hz) : 314.1592653589793
            push!(x, atan(sin(cs.angle_rad), cos(cs.angle_rad)))
            push!(angle_indices, length(x))
            push!(scales, 1.0)
            push!(x, cs.frequency_rad_per_s, cs.pll_integral_rad_per_s)
            push!(scales, w_sc, max(10.0, 0.05 * w_sc))
            push!(x, cs.direct_current_integral_v, cs.quadrature_current_integral_v, cs.zero_current_integral_v)
            push!(scales, v_sc, v_sc, v_sc)
            if hasproperty(cs, :direct_voltage_integral_a) && hasproperty(cs, :quadrature_voltage_integral_a)
                push!(x, cs.direct_voltage_integral_a, cs.quadrature_voltage_integral_a)
                push!(scales, i_sc, i_sc)
            end
            push!(x, cs.filtered_active_power_w, cs.filtered_reactive_power_var)
            push!(scales, p_sc, p_sc)
            push!(x, cs.previous_current_alpha_a, cs.previous_current_beta_a)
            push!(scales, i_sc, i_sc)
            if hasproperty(u, :parameters) && hasproperty(u.parameters, :controller) &&
               u.parameters.controller.family in (
                   SwitchDetailedVSC.SynchronousPLLGridFollowing,
                   SwitchDetailedVSC.StationaryResonantGridFollowing,
               )
                append!(obs_lpf_indices, (length(x) - 3):length(x))
            end
        elseif hasproperty(cs, :direct_integral_as)
            push!(x, cs.direct_integral_as, cs.quadrature_integral_as)
            push!(scales, 1.0, 1.0)
        end
    end
    if hasproperty(rt, :firing_angle_rad) && hasproperty(rt, :control_integral)
        append!(x, vec(rt.firing_angle_rad))
        append!(scales, fill(1.0, length(rt.firing_angle_rad)))
        append!(x, vec(rt.control_integral))
        append!(scales, fill(1.0, length(rt.control_integral)))
    end
    return x, scales, angle_indices, obs_lpf_indices
end

function _general_pack_differential_subspace(@nospecialize(integrator))
    x, scales, angle_indices, _ = _general_pack_differential_subspace_with_observers(integrator)
    return x, scales, angle_indices
end

function _general_apply_differential_delta!(@nospecialize(integrator), dx_diff::Vector{Float64})
    all(iszero, dx_diff) && return integrator
    rt = integrator.runtime
    lin = nonlinear_linear_system(rt.network)
    units = _runtime_vsc_units_tuple(rt)
    ctasks = _integrator_controller_tasks_tuple(integrator)
    lin_v_before = copy(lin.v)
    shifted_dc_pairs = Set{Tuple{Int,Int}}()
    unit_dVdc = zeros(Float64, length(units))
    idx = 1

    for elem in lin.elements
        if elem isa Branches.CapacitorBranch
            dvc = dx_diff[idx]
            idx += 1
            if abs(dvc) > 0.0
                matched_dc = false
                for (uidx, u) in enumerate(units)
                    if hasproperty(u, :dc_positive_node) && hasproperty(u, :dc_negative_node)
                        pos_n, neg_n = u.dc_positive_node, u.dc_negative_node
                        sgn = (elem.a == pos_n && elem.b == neg_n) ? 1.0 :
                              ((elem.b == pos_n && elem.a == neg_n) ? -1.0 : 0.0)
                        if sgn != 0.0
                            matched_dc = true
                            dv_dc = sgn * dvc
                            unit_dVdc[uidx] = dv_dc
                            dv_pos, dv_neg = if neg_n == 0
                                (dv_dc, 0.0)
                            elseif pos_n == 0
                                (0.0, -dv_dc)
                            else
                                (0.5 * dv_dc, -0.5 * dv_dc)
                            end
                            if !((pos_n, neg_n) in shifted_dc_pairs)
                                push!(shifted_dc_pairs, (pos_n, neg_n))
                                pos_n > 0 && (lin.v[pos_n] += dv_pos)
                                neg_n > 0 && (lin.v[neg_n] += dv_neg)
                            end
                            if hasproperty(u, :pole_nodes) && hasproperty(u, :controlled_valves) &&
                               hasproperty(u, :freewheel_diodes)
                                for p in 1:length(u.pole_nodes)
                                    upper_closed = u.controlled_valves[2p - 1].closed || u.freewheel_diodes[2p - 1].closed
                                    lower_closed = u.controlled_valves[2p].closed || u.freewheel_diodes[2p].closed
                                    dv_pole = upper_closed && !lower_closed ? dv_pos :
                                              (lower_closed && !upper_closed ? dv_neg : 0.0)
                                    pn = u.pole_nodes[p]
                                    lin.v[pn] += dv_pole
                                    if hasproperty(u, :bridge_legs) && p <= length(u.bridge_legs)
                                        leg = u.bridge_legs[p]
                                        leg.last_dc_positive_voltage_v = pos_n > 0 ? lin.v[pos_n] : 0.0
                                        leg.last_ac_terminal_voltage_v = lin.v[pn]
                                        leg.last_dc_negative_voltage_v = neg_n > 0 ? lin.v[neg_n] : 0.0
                                    end
                                end
                            end
                        end
                    end
                end
                if matched_dc
                    elem.v_prev = Branches.branch_voltage(lin.v, elem.a, elem.b)
                    elem.i_prev = elem.i_last
                end
            end
        elseif elem isa Branches.SeriesRLBranch
            di = dx_diff[idx]
            idx += 1
            if abs(di) > 0.0
                elem.i_last += di
                elem.i_prev = elem.i_last
            end
            dv_term = Branches.branch_voltage(lin.v, elem.a, elem.b) -
                      Branches.branch_voltage(lin_v_before, elem.a, elem.b)
            abs(dv_term) > 0.0 && (elem.v_prev += dv_term)
        elseif elem isa Branches.SeriesRLCBranch
            di = dx_diff[idx]
            dvc = dx_diff[idx + 1]
            idx += 2
            if abs(di) > 0.0
                elem.i_last += di
                elem.i_prev = elem.i_last
            end
            if abs(dvc) > 0.0
                elem.capacitor_voltage_prev += dvc
            end
            dv_term = Branches.branch_voltage(lin.v, elem.a, elem.b) -
                      Branches.branch_voltage(lin_v_before, elem.a, elem.b)
            abs(dv_term) > 0.0 && (elem.v_prev += dv_term)
        elseif elem isa Lines.CoupledFrequencyDependentLine
            st = elem.runtime_state
            idx += length(st.rational_state) + length(st.previous_incident_wave) +
                   length(st.incident_wave) + length(st.outgoing_wave)
        elseif elem isa Lines.CoupledDelayedFrequencyDependentLine
            st = elem.runtime_state
            idx += length(st.outgoing_history) + length(st.relaxation_current_a)
        end
    end

    for xf in _runtime_transformers_tuple(rt)
        if hasproperty(xf, :accepted_state)
            xs = xf.accepted_state
            nc = length(xs.coil_current_a)
            nw = length(xs.winding_loss_state)
            di_coil = nc > 0 ? (@view dx_diff[idx:(idx + nc - 1)]) : (@view dx_diff[1:0])
            dw = nw > 0 ? (@view dx_diff[(idx + nc):(idx + nc + nw - 1)]) : (@view dx_diff[1:0])
            if any(!iszero, di_coil) || any(!iszero, dw)
                nc > 0 && (xs.coil_current_a .+= di_coil)
                if nw > 0
                    xs.winding_loss_state .+= dw
                    if hasproperty(xs, :winding_loss_voltage_v) && hasproperty(xf, :preparation)
                        mdl = xf.preparation.specification.model
                        if hasproperty(mdl, :winding_loss_output_matrix_ohm_per_s) &&
                           hasproperty(mdl, :winding_loss_direct_ohm)
                            xs.winding_loss_voltage_v .=
                                mdl.winding_loss_output_matrix_ohm_per_s * xs.winding_loss_state .+
                                mdl.winding_loss_direct_ohm * xs.coil_current_a
                        end
                    end
                end
                if nc > 0 && hasproperty(xf, :preparation)
                    M = xf.preparation.specification.connection.incidence
                    if length(xs.terminal_current_a) == size(M, 1)
                        xs.terminal_current_a .+= M * di_coil
                    end
                end
                _statcom_reset_transformer_energy_accounting!(xf)
            end
            idx += nc + nw
        end
    end

    for valve in _runtime_devices_tuple(rt)
        valve isa TransformerApparatus.TransformerApparatusRuntime && continue
        v_ab = (valve.a == 0 ? 0.0 : lin.v[valve.a]) - (valve.b == 0 ? 0.0 : lin.v[valve.b])
        dv_ab = v_ab - valve.last_voltage
        abs(dv_ab) == 0.0 && continue
        valve.last_voltage = v_ab
        if valve.snubber !== nothing
            valve.snubber.capacitor_voltage_v += dv_ab
            valve.snubber.last_branch_voltage_v = v_ab
        end
        if valve.extended_fidelity !== nothing
            fid = valve.extended_fidelity
            fid.previous_terminal_voltage_v = v_ab
            if fid.junction_charge !== nothing
                jc = fid.junction_charge
                dq = jc.last_capacitance_f * dv_ab
                jc.previous_voltage_v = v_ab
                jc.previous_charge_c += dq
                jc.last_charge_c += dq
            end
        end
    end

    for (uidx, u) in enumerate(units)
        cs = u.control_state
        if hasproperty(cs, :angle_rad)
            has_vi = hasproperty(cs, :direct_voltage_integral_a) && hasproperty(cs, :quadrature_voltage_integral_a)
            if has_vi
                dAng, dFreq, dPll, dId, dIq, dI0, dVd, dVq, dP, dQ, dIa, dIb = @view dx_diff[idx:(idx + 11)]
                idx += 12
                cs.direct_voltage_integral_a += dVd
                cs.quadrature_voltage_integral_a += dVq
            else
                dAng, dFreq, dPll, dId, dIq, dI0, dP, dQ, dIa, dIb = @view dx_diff[idx:(idx + 9)]
                idx += 10
            end
            cs.angle_rad = mod(cs.angle_rad + dAng, 2.0 * pi)
            cs.frequency_rad_per_s += dFreq
            cs.pll_integral_rad_per_s += dPll
            cs.direct_current_integral_v += dId
            cs.quadrature_current_integral_v += dIq
            cs.zero_current_integral_v += dI0
            cs.filtered_active_power_w += dP
            cs.filtered_reactive_power_var += dQ
            cs.previous_current_alpha_a += dIa
            cs.previous_current_beta_a += dIb
            if hasproperty(cs, :sequence) && abs(dAng) > 0.0
                _rotate_vsc_sequence_ring!(cs.sequence, dAng)
            end
            dVdc_u = unit_dVdc[uidx]
            if hasproperty(u, :held_command) && hasproperty(u, :held_measurement) &&
               (abs(dId) > 0.0 || abs(dIq) > 0.0 || abs(dAng) > 0.0 || abs(dPll) > 0.0 || abs(dVdc_u) > 0.0)
                vdc_hm = u.held_measurement.dc_link_voltage_v
                new_hc = _shift_vsc_held_command(
                    u.held_command, u, dId, dIq, dAng, dPll, dVdc_u, (0.0, 0.0, 0.0), vdc_hm,
                )
                u.held_command = new_hc
                cs.held_duties = new_hc.duties
                cs.held_pole_voltage_reference_v = new_hc.pole_voltage_reference_v
                if uidx <= length(ctasks)
                    ct = ctasks[uidx]
                    ct.held_output = new_hc
                    for i in eachindex(ct.pending)
                        pend = ct.pending[i]
                        new_pv = _shift_vsc_held_command(
                            pend.value, u, dId, dIq, dAng, dPll, dVdc_u, (0.0, 0.0, 0.0), vdc_hm,
                        )
                        ct.pending[i] = typeof(pend)(pend.release_tick, pend.sample_tick, pend.sample_index, new_pv)
                    end
                end
            end
        elseif hasproperty(cs, :direct_integral_as)
            cs.direct_integral_as += dx_diff[idx]
            cs.quadrature_integral_as += dx_diff[idx + 1]
            idx += 2
        end
    end

    if hasproperty(rt, :firing_angle_rad) && hasproperty(rt, :control_integral)
        for k in eachindex(rt.firing_angle_rad)
            rt.firing_angle_rad[k] += dx_diff[idx]
            idx += 1
        end
        for k in eachindex(rt.control_integral)
            rt.control_integral[k] += dx_diff[idx]
            idx += 1
        end
    end

    dt = hasproperty(rt, :study) && hasproperty(rt.study, :specification) &&
        hasproperty(rt.study.specification, :timing) ?
        rt.study.specification.timing.fixed_step_s :
        (hasproperty(rt, :study) && hasproperty(rt.study, :timestep_s) ? Float64(rt.study.timestep_s) : 50.0e-6)
    for bt in _runtime_bridge_topologies_tuple(rt)
        Branches.refresh_accepted_dependents!(bt, lin.v, dt)
    end
    return integrator
end

function _general_enable_subtick_pwm_at_period_boundary!(
    @nospecialize(integrator),
    start_time_s::Float64,
)
    units = _runtime_vsc_units_tuple(integrator.runtime)
    scheds = _integrator_schedulers_tuple(integrator)
    merge_tol = 1.0e-12
    any_enabled = false
    for (uidx, u) in enumerate(units)
        if hasproperty(u, :subtick_pwm_enabled) && !u.subtick_pwm_enabled
            u.subtick_pwm_enabled = true
            any_enabled = true
            hasproperty(u, :subtick_pwm_fall_time_s) && fill!(u.subtick_pwm_fall_time_s, Inf)
            if uidx <= length(scheds)
                sched = scheds[uidx]
                leg_k = 0
                for t in sched.tasks
                    if t isa ExactPWMTask
                        leg_k += 1
                        d_req = t.last_requested_duty
                        t.last_quantized_duty = d_req
                        t.next_edge_tick = typemax(Int)
                        if hasproperty(u, :subtick_pwm_fall_time_s) &&
                           leg_k <= length(u.subtick_pwm_fall_time_s) &&
                           t.gate_high && 0.0 < d_req < 1.0
                            carrier_period_s = t.carrier_period_ticks * sched.tick_s
                            raw_fall_s = start_time_s + d_req * carrier_period_s
                            nearest_grid_s = sched.origin_s +
                                round(Int, (raw_fall_s - sched.origin_s) / sched.tick_s) * sched.tick_s
                            snapped_fall_s = abs(raw_fall_s - nearest_grid_s) <= merge_tol ?
                                nearest_grid_s : raw_fall_s
                            if snapped_fall_s > start_time_s + merge_tol &&
                               snapped_fall_s < start_time_s + carrier_period_s - merge_tol
                                u.subtick_pwm_fall_time_s[leg_k] = snapped_fall_s
                            end
                        end
                    end
                end
            end
        end
    end
    if any_enabled && length(units) >= 2 && isdefined(@__MODULE__, :_merge_multi_unit_subtick_pwm_edges!)
        _merge_multi_unit_subtick_pwm_edges!(units, merge_tol)
    end
    return integrator
end

function _general_detect_circulating_zero_sequence_groups(@nospecialize(rt))
    units = _runtime_vsc_units_tuple(rt)
    length(units) >= 2 || return Vector{Int}[]
    by_dc = Dict{Tuple{Int,Int},Vector{Int}}()
    for (uidx, u) in enumerate(units)
        hasproperty(u, :parameters) && hasproperty(u.parameters, :wire_form) || continue
        u.parameters.wire_form === SwitchDetailedVSC.ThreeWireForm || continue
        hasproperty(u, :dc_positive_node) && hasproperty(u, :dc_negative_node) || continue
        hasproperty(u, :filter_branches) && length(u.filter_branches) == 3 || continue
        hasproperty(u, :transformer) && u.transformer !== nothing || continue
        xf = u.transformer
        hasproperty(xf, :accepted_state) && hasproperty(xf, :preparation) || continue
        M = xf.preparation.specification.connection.incidence
        (size(M, 1) >= 3 && size(M, 2) >= 3) || continue
        # Grounded or common-return primary winding admits zero-sequence current flow:
        norm(vec(sum(@view(M[1:3, 1:3]); dims=1))) > 1.0e-9 || continue
        dc_key = (Int(u.dc_positive_node), Int(u.dc_negative_node))
        push!(get!(by_dc, dc_key, Int[]), uidx)
    end
    groups = [g for g in values(by_dc) if length(g) >= 2]
    sort!(groups; by=first)
    return groups
end

function _general_measure_group_zero_sequence(@nospecialize(integrator), group_indices::Vector{Int})
    units = _runtime_vsc_units_tuple(integrator.runtime)
    m = length(group_indices)
    i0 = zeros(Float64, m)
    ipk_min = Inf
    i_scale_grp = 5.0
    for (k, uidx) in enumerate(group_indices)
        u = units[uidx]
        fbs = u.filter_branches
        i1, i2, i3 = fbs[1].i_last, fbs[2].i_last, fbs[3].i_last
        i0_u = (i1 + i2 + i3) / 3.0
        i0[k] = i0_u
        ipk_u = sqrt((2.0 / 3.0) * ((i1 - i0_u)^2 + (i2 - i0_u)^2 + (i3 - i0_u)^2))
        ipk_min = min(ipk_min, ipk_u)
        xf_i_base = (hasproperty(u, :transformer) && u.transformer !== nothing &&
                     hasproperty(u.transformer, :preparation) &&
                     hasproperty(u.transformer.preparation, :specification)) ?
            (0.5 * u.transformer.preparation.specification.rated_power_va /
             (sqrt(3.0) * max(u.transformer.preparation.specification.rated_voltage_v, 1.0))) : 5.0
        i_scale_grp = max(i_scale_grp, xf_i_base, abs(i1), abs(i2), abs(i3))
    end
    ipk_knee = isfinite(ipk_min) ? max(2.5, ipk_min) : 5.0
    i0_mean = sum(i0) / m
    i0 .-= i0_mean
    return i0, ipk_knee, i_scale_grp
end

function _general_apply_circulating_zero_sequence_shift!(
    @nospecialize(integrator),
    group_indices::Vector{Int},
    di0_raw::Vector{Float64},
)
    m = length(group_indices)
    m >= 2 || return integrator
    di0 = di0_raw .- (sum(di0_raw) / m)
    maximum(abs, di0; init=0.0) <= 1.0e-12 && return integrator
    units = _runtime_vsc_units_tuple(integrator.runtime)
    for (k, uidx) in enumerate(group_indices)
        d = di0[k]
        abs(d) <= 1.0e-15 && continue
        u = units[uidx]
        d_pri = fill(d, 3)
        for p in 1:3
            u.filter_branches[p].i_last += d
            u.filter_branches[p].i_prev += d
            u.transformer.accepted_state.coil_current_a[p] += d
        end
        spec = u.transformer.preparation.specification
        M = spec.connection.incidence
        nc = length(u.transformer.accepted_state.coil_current_a)
        d_coil = zeros(Float64, nc)
        d_coil[1:3] .= d_pri
        if nc == 6 && size(M, 2) == 6 &&
           norm(vec(sum(@view(M[:, 4:6]); dims=1))) > 1.0e-9 &&
           hasproperty(spec, :model) && hasproperty(spec.model, :matrices) &&
           hasproperty(spec.model.matrices, :inductance_h)
            L_mat = spec.model.matrices.inductance_h
            if size(L_mat) == (6, 6)
                d_sec = -((@view L_mat[4:6, 4:6]) \ ((@view L_mat[4:6, 1:3]) * d_pri))
                u.transformer.accepted_state.coil_current_a[4:6] .+= d_sec
                d_coil[4:6] .= d_sec
            end
        end
        if length(u.transformer.accepted_state.terminal_current_a) == size(M, 1) && size(M, 2) == nc
            u.transformer.accepted_state.terminal_current_a .+= M * d_coil
        end
        _statcom_reset_transformer_energy_accounting!(u.transformer)
        if hasproperty(u, :held_measurement)
            hm = u.held_measurement
            ci_new = ntuple(p -> hm.converter_current_a[p] + d, 3)
            u.held_measurement = typeof(hm)(
                hm.phase_voltage_v, ci_new, hm.grid_current_a,
                hm.filter_voltage_v, hm.neutral_current_a, hm.dc_link_voltage_v, hm.time_s,
            )
        end
    end
    return integrator
end

function _general_same_discrete_mode(@nospecialize(integ_a), @nospecialize(integ_b))::Bool
    rta = integ_a.runtime
    rtb = integ_b.runtime
    da = _runtime_devices_tuple(rta)
    db = _runtime_devices_tuple(rtb)
    length(da) == length(db) || return false
    for i in eachindex(da)
        va = da[i]
        vb = db[i]
        va isa TransformerApparatus.TransformerApparatusRuntime && continue
        hasproperty(va, :closed) && va.closed != vb.closed && return false
        if hasproperty(va, :gate_driver) && va.gate_driver !== nothing && vb.gate_driver !== nothing
            va.gate_driver.applied_on != vb.gate_driver.applied_on && return false
        end
        if hasproperty(va, :extended_fidelity) && va.extended_fidelity !== nothing && vb.extended_fidelity !== nothing
            fa = va.extended_fidelity
            fb = vb.extended_fidelity
            if fa.recovered_charge !== nothing && fb.recovered_charge !== nothing
                fa.recovered_charge.recovery_active != fb.recovered_charge.recovery_active && return false
            end
            if fa.turn_off_tail !== nothing && fb.turn_off_tail !== nothing
                fa.turn_off_tail.active != fb.turn_off_tail.active && return false
            end
        end
    end
    ua = _runtime_vsc_units_tuple(rta)
    ub = _runtime_vsc_units_tuple(rtb)
    length(ua) == length(ub) || return false
    for i in eachindex(ua)
        if hasproperty(ua[i], :held_command) && hasproperty(ub[i], :held_command)
            hca = ua[i].held_command
            hcb = ub[i].held_command
            hca.mode == hcb.mode || return false
            hca.limited == hcb.limited || return false
        end
    end
    if hasproperty(rta, :commutation_active) && hasproperty(rtb, :commutation_active)
        rta.commutation_active == rtb.commutation_active || return false
    end
    return true
end

function _general_scaled_periodic_residual(
    @nospecialize(cand_in),
    @nospecialize(out_ref);
    atol::Float64=1.0e-6,
    rtol::Float64=1.0e-8,
    exclude_open_loop_observers::Bool=false,
)::Vector{Float64}
    x_in, ang_idx = _general_runtime_pack_state_vector_with_angle(cand_in)
    x_out, _ = _general_runtime_pack_state_vector_with_angle(out_ref)
    r = Float64[]
    ang_set = isempty(ang_idx) ? nothing : Set(ang_idx)

    # Identify open-loop observer slots (filtered P/Q and previous virtual-impedance currents)
    # when the controller is grid-following so AA focuses its degrees of freedom on coupled states.
    open_obs_set = nothing
    if exclude_open_loop_observers
        u_obs = _runtime_vsc_units_tuple(cand_in.runtime)
        if !isempty(u_obs)
            # In _general_runtime_pack_state_vector_with_angle, each VSC unit appends 10 scalars:
            # angle, freq, pll_int, id_int, iq_int, i0_int, filt_P, filt_Q, prev_ia, prev_ib
            # right after the angle index ang_idx[k] for that unit.
            vsc_unit_idx = 0
            obs_indices = Int[]
            for u in u_obs
                hasproperty(u.control_state, :angle_rad) || continue
                vsc_unit_idx += 1
                vsc_unit_idx <= length(ang_idx) || break
                if hasproperty(u, :parameters) && hasproperty(u.parameters, :controller) &&
                   u.parameters.controller.family === SwitchDetailedVSC.SynchronousPLLGridFollowing
                    base_a = ang_idx[vsc_unit_idx]
                    push!(obs_indices, base_a + 6, base_a + 7, base_a + 8, base_a + 9)
                end
            end
            !isempty(obs_indices) && (open_obs_set = Set(obs_indices))
        end
    end

    # Block 1: electrical / transformer / semiconductor / controller differential-algebraic vector
    nx = length(x_in)
    wx = nx > 0 ? inv(sqrt(Float64(nx))) : 1.0
    for k in eachindex(x_in)
        if open_obs_set !== nothing && (k in open_obs_set)
            push!(r, 0.0)
            continue
        end
        is_ang = ang_set !== nothing && (k in ang_set)
        d = is_ang ? rem(x_out[k] - x_in[k], 2.0 * pi, RoundNearest) : (x_out[k] - x_in[k])
        allow = is_ang ? (atol + rtol) : (atol + rtol * max(abs(x_in[k]), abs(x_out[k]), 1.0))
        push!(r, wx * (d / allow))
    end

    # Block 2: delay-ring / sequence-extractor histories (block-balanced so large rings do not drown physical states)
    seq_in = _pack_all_vsc_sequences(cand_in.runtime)
    seq_out = _pack_all_vsc_sequences(out_ref.runtime)
    nseq = length(seq_in)
    if nseq > 0
        wseq = inv(sqrt(Float64(nseq)))
        for k in eachindex(seq_in)
            allow = atol + rtol * max(abs(seq_in[k]), abs(seq_out[k]), 1.0)
            push!(r, wseq * ((seq_out[k] - seq_in[k]) / allow))
        end
    end

    # Block 3: auxiliary controller integrators, resonant states, held commands, and latched PWM task duties
    ctrl_r = Float64[]
    u_in = _runtime_vsc_units_tuple(cand_in.runtime)
    u_out = _runtime_vsc_units_tuple(out_ref.runtime)
    for i in eachindex(u_in)
        csa = u_in[i].control_state
        csb = u_out[i].control_state
        is_open_obs = exclude_open_loop_observers &&
            hasproperty(u_in[i], :parameters) && hasproperty(u_in[i].parameters, :controller) &&
            u_in[i].parameters.controller.family === SwitchDetailedVSC.SynchronousPLLGridFollowing
        if hasproperty(csa, :direct_voltage_integral_a)
            for (va, vb) in (
                (csa.direct_voltage_integral_a, csb.direct_voltage_integral_a),
                (csa.quadrature_voltage_integral_a, csb.quadrature_voltage_integral_a),
            )
                push!(ctrl_r, (vb - va) / (atol + rtol * max(abs(va), abs(vb), 1.0)))
            end
        end
        if hasproperty(csa, :resonant_alpha)
            for (ga, gb) in (
                (csa.resonant_alpha, csb.resonant_alpha),
                (csa.resonant_beta, csb.resonant_beta),
                (csa.resonant_zero, csb.resonant_zero),
            )
                for j in eachindex(ga)
                    for (va, vb) in (
                        (ga[j].derivative_state, gb[j].derivative_state),
                        (ga[j].integral_state, gb[j].integral_state),
                    )
                        push!(ctrl_r, (vb - va) / (atol + rtol * max(abs(va), abs(vb), 1.0)))
                    end
                end
            end
        end
        if hasproperty(u_in[i], :held_command) && hasproperty(u_out[i], :held_command)
            hca = u_in[i].held_command
            hcb = u_out[i].held_command
            push!(ctrl_r, rem(hcb.angle_rad - hca.angle_rad, 2.0 * pi, RoundNearest) / (atol + rtol))
            for (is_obs_field, va, vb) in (
                (false, hca.frequency_hz, hcb.frequency_hz),
                (true, hca.active_power_w, hcb.active_power_w),
                (true, hca.reactive_power_var, hcb.reactive_power_var),
                (false, hca.positive_sequence_voltage_v, hcb.positive_sequence_voltage_v),
                (false, hca.negative_sequence_voltage_v, hcb.negative_sequence_voltage_v),
                (false, hca.zero_sequence_voltage_v, hcb.zero_sequence_voltage_v),
            )
                push!(ctrl_r, (is_open_obs && is_obs_field) ? 0.0 : (vb - va) / (atol + rtol * max(abs(va), abs(vb), 1.0)))
            end
            for j in 1:3
                va, vb = hca.phase_current_reference_a[j], hcb.phase_current_reference_a[j]
                push!(ctrl_r, (vb - va) / (atol + rtol * max(abs(va), abs(vb), 1.0)))
            end
            for j in 1:4
                for (va, vb) in (
                    (hca.duties[j], hcb.duties[j]),
                    (hca.pole_voltage_reference_v[j], hcb.pole_voltage_reference_v[j]),
                )
                    push!(ctrl_r, (vb - va) / (atol + rtol * max(abs(va), abs(vb), 1.0)))
                end
            end
        end
    end
    scheds_a = _integrator_schedulers_tuple(cand_in)
    scheds_b = _integrator_schedulers_tuple(out_ref)
    for ui in eachindex(scheds_a, scheds_b)
        for (ta, tb) in zip(scheds_a[ui].tasks, scheds_b[ui].tasks)
            if ta isa ExactPWMTask && tb isa ExactPWMTask
                for (va, vb) in (
                    (ta.last_requested_duty, tb.last_requested_duty),
                    (ta.last_quantized_duty, tb.last_quantized_duty),
                )
                    push!(ctrl_r, (vb - va) / (atol + rtol * max(abs(va), abs(vb), 1.0)))
                end
            end
        end
    end
    if !isempty(ctrl_r)
        wctrl = inv(sqrt(Float64(length(ctrl_r))))
        for v in ctrl_r
            push!(r, wctrl * v)
        end
    end

    # Block 4: multi-stage Cauer thermal states
    T_in = _general_runtime_pack_thermal(cand_in.runtime)
    T_out = _general_runtime_pack_thermal(out_ref.runtime)
    if !isempty(T_in)
        Tf_in = _statcom_flatten_thermal(T_in)
        Tf_out = _statcom_flatten_thermal(T_out)
        wth = inv(sqrt(Float64(length(Tf_in))))
        for k in eachindex(Tf_in)
            allow = atol + rtol * max(abs(Tf_in[k]), abs(Tf_out[k]), 1.0)
            push!(r, wth * ((Tf_out[k] - Tf_in[k]) / allow))
        end
    end
    return r
end

function _general_blend_same_mode_integrators(
    snaps::Vector,
    alpha::Vector{Float64},
    start_time_s::Float64=0.0,
)
    p = length(snaps)
    cand = deepcopy(snaps[end])
    p == 1 && return cand

    xs = [_general_runtime_pack_state_vector_with_angle(s)[1] for s in snaps]
    _, ang_full = _general_runtime_pack_state_vector_with_angle(cand)
    x_blend = zeros(Float64, length(xs[end]))
    for i in 1:p
        xi = copy(xs[i])
        for a in ang_full
            ref_a = xs[end][a]
            xi[a] = ref_a + rem(xi[a] - ref_a, 2.0 * pi, RoundNearest)
        end
        x_blend .+= alpha[i] .* xi
    end
    _general_runtime_unpack_state_vector!(cand, x_blend; exact_affine_blend=true)

    seqs = [_pack_all_vsc_sequences(s.runtime) for s in snaps]
    if !isempty(seqs[end])
        seq_blend = sum(alpha[i] .* seqs[i] for i in 1:p)
        _unpack_all_vsc_sequences!(cand.runtime, seq_blend)
    end

    Ts = [_general_runtime_pack_thermal(s.runtime) for s in snaps]
    if !isempty(Ts[end])
        T_flat = sum(alpha[i] .* _statcom_flatten_thermal(Ts[i]) for i in 1:p)
        _general_runtime_unpack_thermal!(cand.runtime, _statcom_unflatten_thermal(T_flat, Ts[end]))
    end

    blend_time(getter) = begin
        all(i -> isfinite(getter(i)), 1:p) || return getter(p)
        return sum(alpha[i] * getter(i) for i in 1:p)
    end

    devs_all = [_runtime_devices_tuple(s.runtime) for s in snaps]
    devs_c = _runtime_devices_tuple(cand.runtime)
    for d_idx in eachindex(devs_c)
        dv = devs_c[d_idx]
        dv isa TransformerApparatus.TransformerApparatusRuntime && continue
        dv.last_conductance = max(0.0, sum(alpha[i] * devs_all[i][d_idx].last_conductance for i in 1:p))
        dv.last_voltage = sum(alpha[i] * devs_all[i][d_idx].last_voltage for i in 1:p)
        dv.last_current = sum(alpha[i] * devs_all[i][d_idx].last_current for i in 1:p)
        dv.last_forward_current_a = max(0.0, sum(alpha[i] * devs_all[i][d_idx].last_forward_current_a for i in 1:p))
        dv.last_reverse_diode_current_a = max(0.0, sum(alpha[i] * devs_all[i][d_idx].last_reverse_diode_current_a for i in 1:p))
        dv.last_snubber_current_a = sum(alpha[i] * devs_all[i][d_idx].last_snubber_current_a for i in 1:p)
        dv.last_history_current_a = sum(alpha[i] * devs_all[i][d_idx].last_history_current_a for i in 1:p)
        if hasproperty(dv, :last_semiconductor_loss_w)
            dv.last_semiconductor_loss_w = max(0.0, sum(alpha[i] * devs_all[i][d_idx].last_semiconductor_loss_w for i in 1:p))
        end
        if hasproperty(dv, :previous_semiconductor_loss_w)
            dv.previous_semiconductor_loss_w = max(0.0, sum(alpha[i] * devs_all[i][d_idx].previous_semiconductor_loss_w for i in 1:p))
        end
        if hasproperty(dv, :last_transition_time_s)
            dv.last_transition_time_s = blend_time(i -> devs_all[i][d_idx].last_transition_time_s)
        end
        if hasproperty(dv, :gate_driver) && dv.gate_driver !== nothing
            drv = dv.gate_driver
            drv.last_command_time_s = blend_time(i -> devs_all[i][d_idx].gate_driver.last_command_time_s)
            drv.last_turn_on_time_s = blend_time(i -> devs_all[i][d_idx].gate_driver.last_turn_on_time_s)
            drv.last_turn_off_time_s = blend_time(i -> devs_all[i][d_idx].gate_driver.last_turn_off_time_s)
        end
        if dv.snubber !== nothing && hasproperty(dv.snubber, :last_resistor_loss_w)
            dv.snubber.last_resistor_loss_w = max(0.0, sum(alpha[i] * devs_all[i][d_idx].snubber.last_resistor_loss_w for i in 1:p))
        end
        if dv.extended_fidelity !== nothing
            fid = dv.extended_fidelity
            fid.previous_terminal_voltage_v = sum(
                alpha[i] * devs_all[i][d_idx].extended_fidelity.previous_terminal_voltage_v for i in 1:p
            )
            fid.previous_terminal_current_a = sum(
                alpha[i] * devs_all[i][d_idx].extended_fidelity.previous_terminal_current_a for i in 1:p
            )
            if fid.junction_charge !== nothing
                jc = fid.junction_charge
                jc.last_capacitance_f = max(0.0, sum(alpha[i] * devs_all[i][d_idx].extended_fidelity.junction_charge.last_capacitance_f for i in 1:p))
                jc.last_displacement_current_a = sum(alpha[i] * devs_all[i][d_idx].extended_fidelity.junction_charge.last_displacement_current_a for i in 1:p)
            end
            if fid.switching_energy !== nothing
                fid.switching_energy.last_event_energy_j = max(0.0, sum(alpha[i] * devs_all[i][d_idx].extended_fidelity.switching_energy.last_event_energy_j for i in 1:p))
            end
            if fid.recovered_charge !== nothing &&
               all(i -> devs_all[i][d_idx].extended_fidelity.recovered_charge.recovery_active ==
                        fid.recovered_charge.recovery_active, 1:p)
                rc = fid.recovered_charge
                q_bl = max(
                    0.0,
                    sum(alpha[i] * devs_all[i][d_idx].extended_fidelity.recovered_charge.stored_charge_c for i in 1:p),
                )
                rc.stored_charge_c = q_bl
                fid.candidate_recovery_charge_c = q_bl
                rc.previous_stored_charge_c = max(0.0, sum(alpha[i] * devs_all[i][d_idx].extended_fidelity.recovered_charge.previous_stored_charge_c for i in 1:p))
                rc.last_recovery_current_a = min(0.0, sum(alpha[i] * devs_all[i][d_idx].extended_fidelity.recovered_charge.last_recovery_current_a for i in 1:p))
                rc.peak_reverse_current_a = min(0.0, sum(alpha[i] * devs_all[i][d_idx].extended_fidelity.recovered_charge.peak_reverse_current_a for i in 1:p))
                rc.last_recovery_duration_s = max(0.0, sum(alpha[i] * devs_all[i][d_idx].extended_fidelity.recovered_charge.last_recovery_duration_s for i in 1:p))
                rc.recovery_start_time_s = blend_time(i -> devs_all[i][d_idx].extended_fidelity.recovered_charge.recovery_start_time_s)
                rc.last_recovery_zero_time_s = blend_time(i -> devs_all[i][d_idx].extended_fidelity.recovered_charge.last_recovery_zero_time_s)
            end
            if fid.turn_off_tail !== nothing &&
               all(i -> devs_all[i][d_idx].extended_fidelity.turn_off_tail.active ==
                        fid.turn_off_tail.active, 1:p)
                tl = fid.turn_off_tail
                tl.last_cutoff_time_s = blend_time(i -> devs_all[i][d_idx].extended_fidelity.turn_off_tail.last_cutoff_time_s)
                if tl.active
                    tl.initial_current_a = max(0.0, sum(alpha[i] * devs_all[i][d_idx].extended_fidelity.turn_off_tail.initial_current_a for i in 1:p))
                    t_off = blend_time(i -> devs_all[i][d_idx].extended_fidelity.turn_off_tail.turn_off_time_s)
                    if isfinite(t_off)
                        dur = max(0.0, start_time_s - t_off)
                        tl.turn_off_time_s = t_off
                        tl.last_duration_s = dur
                        tl.current_a = tl.initial_current_a * exp(-dur / tl.decay_time_s)
                    else
                        tl.current_a = max(0.0, sum(alpha[i] * devs_all[i][d_idx].extended_fidelity.turn_off_tail.current_a for i in 1:p))
                    end
                else
                    tl.current_a = 0.0
                    tl.initial_current_a = max(0.0, sum(alpha[i] * devs_all[i][d_idx].extended_fidelity.turn_off_tail.initial_current_a for i in 1:p))
                    tl.turn_off_time_s = blend_time(i -> devs_all[i][d_idx].extended_fidelity.turn_off_tail.turn_off_time_s)
                    tl.last_duration_s = max(0.0, sum(alpha[i] * devs_all[i][d_idx].extended_fidelity.turn_off_tail.last_duration_s for i in 1:p))
                end
            end
        end
    end

    if hasproperty(cand.runtime, :bridge_legs)
        for lidx in eachindex(cand.runtime.bridge_legs)
            leg = cand.runtime.bridge_legs[lidx]
            leg.last_dc_positive_voltage_v = sum(alpha[i] * snaps[i].runtime.bridge_legs[lidx].last_dc_positive_voltage_v for i in 1:p)
            leg.last_ac_terminal_voltage_v = sum(alpha[i] * snaps[i].runtime.bridge_legs[lidx].last_ac_terminal_voltage_v for i in 1:p)
            leg.last_dc_negative_voltage_v = sum(alpha[i] * snaps[i].runtime.bridge_legs[lidx].last_dc_negative_voltage_v for i in 1:p)
            leg.last_command_time_s = blend_time(i -> snaps[i].runtime.bridge_legs[lidx].last_command_time_s)
        end
    end
    for uidx in eachindex(_runtime_vsc_units_tuple(cand.runtime))
        uc = _runtime_vsc_units_tuple(cand.runtime)[uidx]
        if uc !== cand.runtime && hasproperty(uc, :bridge_legs)
            for lidx in eachindex(uc.bridge_legs)
                leg = uc.bridge_legs[lidx]
                leg.last_dc_positive_voltage_v = sum(alpha[i] * _runtime_vsc_units_tuple(snaps[i].runtime)[uidx].bridge_legs[lidx].last_dc_positive_voltage_v for i in 1:p)
                leg.last_ac_terminal_voltage_v = sum(alpha[i] * _runtime_vsc_units_tuple(snaps[i].runtime)[uidx].bridge_legs[lidx].last_ac_terminal_voltage_v for i in 1:p)
                leg.last_dc_negative_voltage_v = sum(alpha[i] * _runtime_vsc_units_tuple(snaps[i].runtime)[uidx].bridge_legs[lidx].last_dc_negative_voltage_v for i in 1:p)
                leg.last_command_time_s = blend_time(i -> _runtime_vsc_units_tuple(snaps[i].runtime)[uidx].bridge_legs[lidx].last_command_time_s)
            end
        end
    end

    units_all = [_runtime_vsc_units_tuple(s.runtime) for s in snaps]
    units_c = _runtime_vsc_units_tuple(cand.runtime)
    ctasks_all = [_integrator_controller_tasks_tuple(s) for s in snaps]
    ctasks_c = _integrator_controller_tasks_tuple(cand)
    scheds_all = [_integrator_schedulers_tuple(s) for s in snaps]
    scheds_c = _integrator_schedulers_tuple(cand)
    merge_tol = 1.0e-12

    blend_cmd(cmds, u_ref, vdc_val) = begin
        c_last = cmds[end]
        p_vsc = u_ref.parameters
        vref = ntuple(k -> sum(alpha[i] * cmds[i].pole_voltage_reference_v[k] for i in 1:p), 4)
        iref = ntuple(k -> sum(alpha[i] * cmds[i].phase_current_reference_a[k] for i in 1:p), 3)
        ref_ang = c_last.angle_rad
        ang = mod(
            sum(alpha[i] * (ref_ang + rem(cmds[i].angle_rad - ref_ang, 2.0 * pi, RoundNearest)) for i in 1:p),
            2.0 * pi,
        )
        freq = sum(alpha[i] * cmds[i].frequency_hz for i in 1:p)
        pw = sum(alpha[i] * cmds[i].active_power_w for i in 1:p)
        qw = sum(alpha[i] * cmds[i].reactive_power_var for i in 1:p)
        vp = sum(alpha[i] * cmds[i].positive_sequence_voltage_v for i in 1:p)
        vn = sum(alpha[i] * cmds[i].negative_sequence_voltage_v for i in 1:p)
        vz = sum(alpha[i] * cmds[i].zero_sequence_voltage_v for i in 1:p)
        duties = SwitchDetailedVSC.extended_vsc_modulation_duties(
            (vref[1], vref[2], vref[3]), vref[4], max(1.0, vdc_val), p_vsc.wire_form;
            minimum_duty=p_vsc.minimum_duty, maximum_duty=p_vsc.maximum_duty,
        )
        typeof(c_last)(
            c_last.controller_family, c_last.wire_form, duties, vref, iref, ang, freq,
            pw, qw, vp, vn, vz, c_last.sequence_extractor_settled, c_last.limited,
            c_last.mode, c_last.request_disposition,
        )
    end

    for uidx in eachindex(units_c)
        uc = units_c[uidx]
        if hasproperty(uc.control_state, :direct_voltage_integral_a)
            uc.control_state.direct_voltage_integral_a = sum(
                alpha[i] * units_all[i][uidx].control_state.direct_voltage_integral_a for i in 1:p
            )
            uc.control_state.quadrature_voltage_integral_a = sum(
                alpha[i] * units_all[i][uidx].control_state.quadrature_voltage_integral_a for i in 1:p
            )
        end
        if hasproperty(uc.control_state, :resonant_alpha)
            for fname in (:resonant_alpha, :resonant_beta, :resonant_zero)
                grp_c = getproperty(uc.control_state, fname)
                for j in eachindex(grp_c)
                    grp_c[j].derivative_state = sum(
                        alpha[i] * getproperty(units_all[i][uidx].control_state, fname)[j].derivative_state
                        for i in 1:p
                    )
                    grp_c[j].integral_state = sum(
                        alpha[i] * getproperty(units_all[i][uidx].control_state, fname)[j].integral_state
                        for i in 1:p
                    )
                end
            end
        end
        if hasproperty(uc, :held_measurement)
            hms = [units_all[i][uidx].held_measurement for i in 1:p]
            hm_last = hms[end]
            pv = ntuple(k -> sum(alpha[i] * hms[i].phase_voltage_v[k] for i in 1:p), 3)
            ci = ntuple(k -> sum(alpha[i] * hms[i].converter_current_a[k] for i in 1:p), 3)
            gi = ntuple(k -> sum(alpha[i] * hms[i].grid_current_a[k] for i in 1:p), 3)
            fv = ntuple(k -> sum(alpha[i] * hms[i].filter_voltage_v[k] for i in 1:p), 3)
            ni = sum(alpha[i] * hms[i].neutral_current_a for i in 1:p)
            vdc = max(1.0, sum(alpha[i] * hms[i].dc_link_voltage_v for i in 1:p))
            uc.held_measurement = typeof(hm_last)(pv, ci, gi, fv, ni, vdc, hm_last.time_s)
        end
        if hasproperty(uc, :held_command)
            vdc_hm = uc.held_measurement.dc_link_voltage_v
            new_hc = blend_cmd([units_all[i][uidx].held_command for i in 1:p], uc, vdc_hm)
            uc.held_command = new_hc
            uc.control_state.held_duties = new_hc.duties
            uc.control_state.held_pole_voltage_reference_v = new_hc.pole_voltage_reference_v
            if uidx <= length(ctasks_c)
                ct = ctasks_c[uidx]
                ct.held_output = new_hc
                for k in eachindex(ct.pending)
                    pend = ct.pending[k]
                    if all(i -> k <= length(ctasks_all[i][uidx].pending), 1:p)
                        p_cmds = [ctasks_all[i][uidx].pending[k].value for i in 1:p]
                        new_pv = blend_cmd(p_cmds, uc, vdc_hm)
                        ct.pending[k] = hasproperty(pend, :sample_index) ?
                            typeof(pend)(pend.release_tick, pend.sample_tick, pend.sample_index, new_pv) :
                            typeof(pend)(pend.release_tick, pend.sample_tick, new_pv)
                    end
                end
            end
            if uidx <= length(scheds_c)
                sched = scheds_c[uidx]
                subtick_on = hasproperty(uc, :subtick_pwm_enabled) && uc.subtick_pwm_enabled
                leg_k = 0
                for (tidx, t) in enumerate(sched.tasks)
                    if t isa ExactPWMTask
                        leg_k += 1
                        if all(i -> uidx <= length(scheds_all[i]) && tidx <= length(scheds_all[i][uidx].tasks), 1:p)
                            d_req = clamp(
                                sum(alpha[i] * scheds_all[i][uidx].tasks[tidx].last_requested_duty for i in 1:p),
                                uc.parameters.minimum_duty,
                                uc.parameters.maximum_duty,
                            )
                            t.last_requested_duty = d_req
                            if subtick_on
                                d_quant = clamp(
                                    sum(alpha[i] * scheds_all[i][uidx].tasks[tidx].last_quantized_duty for i in 1:p),
                                    uc.parameters.minimum_duty,
                                    uc.parameters.maximum_duty,
                                )
                                t.last_quantized_duty = d_quant
                                if hasproperty(uc, :subtick_pwm_fall_time_s) &&
                                   leg_k <= length(uc.subtick_pwm_fall_time_s) &&
                                   all(i -> isfinite(units_all[i][uidx].subtick_pwm_fall_time_s[leg_k]), 1:p)
                                    carrier_period_s = t.carrier_period_ticks * sched.tick_s
                                    raw_fall_s = sum(
                                        alpha[i] * units_all[i][uidx].subtick_pwm_fall_time_s[leg_k]
                                        for i in 1:p
                                    )
                                    nearest_grid_s = sched.origin_s +
                                        round(Int, (raw_fall_s - sched.origin_s) / sched.tick_s) * sched.tick_s
                                    snapped_fall_s = abs(raw_fall_s - nearest_grid_s) <= merge_tol ?
                                        nearest_grid_s : raw_fall_s
                                    uc.subtick_pwm_fall_time_s[leg_k] = (
                                        snapped_fall_s > start_time_s + merge_tol &&
                                        snapped_fall_s < start_time_s + carrier_period_s - merge_tol
                                    ) ? snapped_fall_s : Inf
                                end
                            end
                        end
                    end
                end
            end
        end
    end
    if length(units_c) >= 2 &&
       any(u -> hasproperty(u, :subtick_pwm_enabled) && u.subtick_pwm_enabled, units_c) &&
       isdefined(@__MODULE__, :_merge_multi_unit_subtick_pwm_edges!)
        _merge_multi_unit_subtick_pwm_edges!(units_c, merge_tol)
    end
    lin = nonlinear_linear_system(cand.runtime.network)
    dt = hasproperty(cand.runtime, :study) && hasproperty(cand.runtime.study, :specification) &&
        hasproperty(cand.runtime.study.specification, :timing) ?
        cand.runtime.study.specification.timing.fixed_step_s :
        (hasproperty(cand.runtime, :study) && hasproperty(cand.runtime.study, :timestep_s) ?
         Float64(cand.runtime.study.timestep_s) : 50.0e-6)
    for bt in _runtime_bridge_topologies_tuple(cand.runtime)
        Branches.refresh_accepted_dependents!(bt, lin.v, dt)
    end
    for xf in _runtime_transformers_tuple(cand.runtime)
        hasproperty(xf, :prepared) && (xf.prepared = false)
        hasproperty(xf, :prepared_from_step) && (xf.prepared_from_step = 0)
    end
    hasproperty(cand, :transaction) && (cand.transaction = TimestepTransaction(cand.runtime))
    cand.runtime.network.transaction = TimestepTransaction(cand.runtime.network.accepted_state)
    nn_mod = parentmodule(typeof(cand.runtime.network))
    isdefined(nn_mod, :_invalidate_system_scratch!) &&
        nn_mod._invalidate_system_scratch!(cand.runtime.network)
    return cand
end

function _solve_general_periodic_facts_study(
    @nospecialize(study),
    @nospecialize(clean_one_period_study),
    policy::FACTSLCCSystems.FACTSLCCPeriodicInitializationPolicy,
    @nospecialize(prepare_fn),
    @nospecialize(advance_fn!),
    @nospecialize(record_initial!),
    period_s::Float64,
)
    # Validate active operating point and solver capability via general strategy selector:
    select_initialization_strategy(study; strategy=:periodic)

    dt = hasproperty(study, :specification) && hasproperty(study.specification, :timing) ?
        study.specification.timing.fixed_step_s : Float64(study.timestep_s)
    period_ticks_real = period_s / dt
    period_ticks = round(Int, period_ticks_real)
    isapprox(period_ticks_real, period_ticks; atol=1.0e-9, rtol=1.0e-9) || throw(ArgumentError(
        "periodic initialization requires an integer number of fixed steps per fundamental period",
    ))

    seed = Base.invokelatest(identity, prepare_fn(clean_one_period_study))
    seed isa parentmodule(@__MODULE__).SolverUnavailableResult && return seed
    props_period, group_of_dev = _general_runtime_thermal_propagators(seed.runtime, dt, period_ticks)
    T_seed = _general_runtime_pack_thermal(seed.runtime)
    has_thermal = !isempty(T_seed)
    T_min_flat = Float64[]
    T_max_flat = Float64[]
    if has_thermal
        for d in _runtime_devices_tuple(seed.runtime)
            if d.extended_fidelity !== nothing && d.extended_fidelity.thermal !== nothing
                th = d.extended_fidelity.thermal
                se = d.extended_fidelity.switching_energy
                tmin = se !== nothing ? max(th.ambient_temperature_k, first(se.junction_temperature_axis_k) + 0.05) :
                    th.ambient_temperature_k
                tmax = se !== nothing ? (last(se.junction_temperature_axis_k) - 0.5) : 450.0
                nstages = length(th.node_temperature_k)
                append!(T_min_flat, fill(tmin, nstages))
                append!(T_max_flat, fill(tmax, nstages))
            end
        end
    end
    vsc_units_seed = _runtime_vsc_units_tuple(seed.runtime)
    use_vsc_diff = !isempty(vsc_units_seed)
    has_seq = any(u -> hasproperty(u.control_state, :sequence), vsc_units_seed)
    has_thermal_elec_coupling = any(_runtime_devices_tuple(seed.runtime)) do d
        d.extended_fidelity !== nothing && d.extended_fidelity.channel_temperature_law !== nothing
    end

    last_sat_fracs = zeros(Float64, length(vsc_units_seed))
    function capture_sat_fracs!(@nospecialize(w_integ))
        if use_vsc_diff
            us = _runtime_vsc_units_tuple(w_integ.runtime)
            for (uidx, u) in enumerate(us)
                uidx > length(last_sat_fracs) && break
                cs = u.control_state
                if hasproperty(cs, :saturation_count) && hasproperty(cs, :sample_count)
                    last_sat_fracs[uidx] = cs.saturation_count / max(1, cs.sample_count)
                else
                    last_sat_fracs[uidx] = 0.0
                end
            end
        end
        return nothing
    end

    function eval_one_period(@nospecialize(cand_in))
        w = deepcopy(cand_in)
        advance_fn!(w, period_ticks)
        max_kcl = maximum(@view w.recorder.kcl_residual_a[1:w.recorder.write_index])
        capture_sat_fracs!(w)
        _general_normalize_periodic_integrator!(w, period_s, clean_one_period_study.start_time_s)
        return w, max_kcl
    end

    ac_dc_topology = if use_vsc_diff && !isempty(_runtime_transformers_tuple(seed.runtime))
        lin_s = nonlinear_linear_system(seed.runtime.network)
        pole_set = Set{Int}()
        dc_set = Set{Int}()
        for u in vsc_units_seed
            if hasproperty(u, :pole_nodes)
                for pn in u.pole_nodes
                    pn > 0 && push!(pole_set, pn)
                end
            end
            for sym in (:dc_positive_node, :dc_negative_node, :dc_midpoint_node)
                if hasproperty(u, sym)
                    dn = getproperty(u, sym)
                    (dn isa Int && dn > 0) && push!(dc_set, dn)
                end
            end
        end
        changed_dc = true
        while changed_dc
            changed_dc = false
            for elem in lin_s.elements
                if hasproperty(elem, :a) && hasproperty(elem, :b)
                    ea, eb = getproperty(elem, :a), getproperty(elem, :b)
                    if ea isa Int && eb isa Int && ea > 0 && eb > 0 &&
                       !(ea in pole_set) && !(eb in pole_set)
                        if (ea in dc_set) && !(eb in dc_set)
                            push!(dc_set, eb); changed_dc = true
                        elseif (eb in dc_set) && !(ea in dc_set)
                            push!(dc_set, ea); changed_dc = true
                        end
                    end
                end
            end
        end
        ac_rls = Int[
            ei for (ei, elem) in enumerate(lin_s.elements)
            if elem isa Branches.SeriesRLBranch && !(elem.a in dc_set) && !(elem.b in dc_set)
        ]
        (ac_rl_indices=ac_rls, ac_rl_lookup=Dict{Int,Int}(ei => k for (k, ei) in enumerate(ac_rls)))
    else
        nothing
    end

    circ_groups = use_vsc_diff ? _general_detect_circulating_zero_sequence_groups(seed.runtime) : Vector{Int}[]
    n_circ = length(circ_groups)

    function eval_period_measuring_ac_dc(@nospecialize(cand_in))
        if ac_dc_topology === nothing
            w0, kcl0 = eval_one_period(cand_in)
            return w0, kcl0, Float64[]
        end
        chunk_steps = gcd(period_ticks, 5)
        n_chunks = div(period_ticks, chunk_steps)
        w = deepcopy(cand_in)
        rt_w = w.runtime
        lin_w = nonlinear_linear_system(rt_w.network)
        ac_rl_indices = ac_dc_topology.ac_rl_indices
        n_rl = length(ac_rl_indices)
        rl_sums_0 = zeros(Float64, n_rl)
        rl_sums_t = zeros(Float64, n_rl)
        rl_sums_sin = zeros(Float64, n_rl)
        xfs_w = _runtime_transformers_tuple(rt_w)
        xf_sums_0 = [
            hasproperty(xf, :accepted_state) ? zeros(Float64, length(xf.accepted_state.coil_current_a)) : Float64[]
            for xf in xfs_w
        ]
        xf_sums_t = [zeros(Float64, length(v)) for v in xf_sums_0]
        xf_sums_sin = [zeros(Float64, length(v)) for v in xf_sums_0]
        @inbounds for (j, ei) in enumerate(ac_rl_indices)
            i0 = (lin_w.elements[ei]::Branches.SeriesRLBranch).i_last
            rl_sums_0[j] += 0.5 * i0
            rl_sums_t[j] += -0.25 * i0
        end
        for (xi, xf) in enumerate(xfs_w)
            if hasproperty(xf, :accepted_state)
                c0 = xf.accepted_state.coil_current_a
                xf_sums_0[xi] .+= 0.5 .* c0
                xf_sums_t[xi] .+= -0.25 .* c0
            end
        end
        inv_n_chunks = 1.0 / n_chunks
        for k in 1:n_chunks
            advance_fn!(w, chunk_steps)
            sk = k * inv_n_chunks
            wk_0 = k == n_chunks ? 0.5 : 1.0
            wk_t = wk_0 * (sk - 0.5)
            wk_sin = wk_0 * sin(2.0 * pi * sk)
            @inbounds for (j, ei) in enumerate(ac_rl_indices)
                ik = (lin_w.elements[ei]::Branches.SeriesRLBranch).i_last
                rl_sums_0[j] += wk_0 * ik
                rl_sums_t[j] += wk_t * ik
                rl_sums_sin[j] += wk_sin * ik
            end
            for (xi, xf) in enumerate(xfs_w)
                if hasproperty(xf, :accepted_state)
                    ck = xf.accepted_state.coil_current_a
                    xf_sums_0[xi] .+= wk_0 .* ck
                    xf_sums_t[xi] .+= wk_t .* ck
                    xf_sums_sin[xi] .+= wk_sin .* ck
                end
            end
        end
        max_kcl = maximum(@view w.recorder.kcl_residual_a[1:w.recorder.write_index])
        capture_sat_fracs!(w)
        _general_normalize_periodic_integrator!(w, period_s, clean_one_period_study.start_time_s)

        x_ref, _, _ = _general_pack_differential_subspace(w)
        dx_dc = zeros(Float64, length(x_ref))
        ac_rl_lookup = ac_dc_topology.ac_rl_lookup

        six_over_pi = 6.0 / pi
        denom_c1 = 1.0 - 6.0 / (pi * pi)
        dc_tail_shift_moments(sum_0::Float64, sum_t::Float64, sum_sin::Float64) = begin
            mean_i = sum_0 * inv_n_chunks
            abs(mean_i) <= 1.0e-9 && return 0.0
            m1 = 12.0 * (sum_t * inv_n_chunks)
            s1 = 2.0 * (sum_sin * inv_n_chunks)
            slope_i = (m1 + six_over_pi * s1) / denom_c1
            u = -slope_i / mean_i
            if 0.0 <= u <= 0.45
                f_u = u < 1.0e-4 ? (1.0 - 0.5 * u + (u * u) / 12.0) :
                    (u * exp(-u) / (1.0 - exp(-u)))
                return -f_u * mean_i
            else
                return 0.0
            end
        end

        d_idx = 1
        elem_d_slots = Dict{Int,Int}()
        for (ei, elem) in enumerate(lin_w.elements)
            if elem isa Branches.CapacitorBranch
                d_idx += 1
            elseif elem isa Branches.SeriesRLBranch
                elem_d_slots[ei] = d_idx
                if haskey(ac_rl_lookup, ei)
                    j_rl = ac_rl_lookup[ei]
                    dx_dc[d_idx] = dc_tail_shift_moments(
                        rl_sums_0[j_rl], rl_sums_t[j_rl], rl_sums_sin[j_rl],
                    )
                end
                d_idx += 1
            elseif elem isa Branches.SeriesRLCBranch
                d_idx += 2
            elseif elem isa Lines.CoupledFrequencyDependentLine
                st = elem.runtime_state
                d_idx += length(st.rational_state) + length(st.previous_incident_wave) +
                         length(st.incident_wave) + length(st.outgoing_wave)
            elseif elem isa Lines.CoupledDelayedFrequencyDependentLine
                st = elem.runtime_state
                d_idx += length(st.outgoing_history) + length(st.relaxation_current_a)
            end
        end
        xf_d_slots = Dict{Int,Int}()
        for (xi, xf) in enumerate(xfs_w)
            if hasproperty(xf, :accepted_state)
                xf_d_slots[xi] = d_idx
                xs = xf.accepted_state
                nc = length(xs.coil_current_a)
                nw = length(xs.winding_loss_state)
                for c in 1:nc
                    dx_dc[d_idx + c - 1] = dc_tail_shift_moments(
                        xf_sums_0[xi][c], xf_sums_t[xi][c], xf_sums_sin[xi][c],
                    )
                end
                d_idx += nc + nw
            end
        end
        if n_circ > 0
            units_w = _runtime_vsc_units_tuple(rt_w)
            for grp in circ_groups
                for uidx in grp
                    u_w = units_w[uidx]
                    fb_d = Int[]
                    for fb in u_w.filter_branches
                        for (ei, elem) in enumerate(lin_w.elements)
                            if elem === fb && haskey(elem_d_slots, ei)
                                push!(fb_d, elem_d_slots[ei])
                                break
                            end
                        end
                    end
                    if length(fb_d) == 3
                        fb_cm = (dx_dc[fb_d[1]] + dx_dc[fb_d[2]] + dx_dc[fb_d[3]]) / 3.0
                        for slot in fb_d
                            dx_dc[slot] -= fb_cm
                        end
                    end
                    for (xi, xf) in enumerate(xfs_w)
                        if xf === u_w.transformer && haskey(xf_d_slots, xi) &&
                           length(xf.accepted_state.coil_current_a) >= 3
                            c0_slot = xf_d_slots[xi]
                            xf_cm = (dx_dc[c0_slot] + dx_dc[c0_slot + 1] + dx_dc[c0_slot + 2]) / 3.0
                            for p in 0:2
                                dx_dc[c0_slot + p] -= xf_cm
                            end
                            break
                        end
                    end
                end
            end
        end
        if maximum(abs, dx_dc; init=0.0) <= 3.50
            fill!(dx_dc, 0.0)
        end
        return w, max_kcl, dx_dc
    end

    function same_switch_mode(@nospecialize(a_integ), @nospecialize(b_integ))
        devs_a = _runtime_devices_tuple(a_integ.runtime)
        devs_b = _runtime_devices_tuple(b_integ.runtime)
        length(devs_a) == length(devs_b) || return false
        for (da, db) in zip(devs_a, devs_b)
            da.closed == db.closed || return false
            da.reverse_diode_conducting == db.reverse_diode_conducting || return false
        end
        return true
    end

    function conduction_mode_matches(@nospecialize(a_integ), @nospecialize(b_integ))
        same_switch_mode(a_integ, b_integ) || return false
        for (ua, ub) in zip(_runtime_vsc_units_tuple(a_integ.runtime), _runtime_vsc_units_tuple(b_integ.runtime))
            if hasproperty(ua, :filter_branches) && hasproperty(ub, :filter_branches)
                for (fba, fbb) in zip(ua.filter_branches, ub.filter_branches)
                    if !(abs(fba.i_last) <= 1.0e-6 && abs(fbb.i_last) <= 1.0e-6) &&
                       (signbit(fba.i_last) != signbit(fbb.i_last))
                        return false
                    end
                end
            end
        end
        return true
    end

    function measure_step_discontinuity(@nospecialize(pa), @nospecialize(pb), ang_idxs::Vector{Int})
        if use_vsc_diff
            xa, sca, ang_p = _general_pack_differential_subspace(pa)
            xb, scb, _ = _general_pack_differential_subspace(pb)
            diff_p = xb .- xa
            scale_p = max.(sca, scb)
            for aidx in ang_p
                diff_p[aidx] = rem(xb[aidx] - xa[aidx], 2.0 * pi, RoundNearest)
                scale_p[aidx] = 1.0
            end
            disc_val = maximum(abs.(diff_p ./ scale_p); init=0.0)
            if has_thermal
                Ta = _statcom_flatten_thermal(_general_runtime_pack_thermal(pa.runtime))
                Tb = _statcom_flatten_thermal(_general_runtime_pack_thermal(pb.runtime))
                disc_val = max(
                    disc_val,
                    maximum(abs.((Tb .- Ta) ./ (1.0 .+ max.(abs.(Ta), abs.(Tb)))); init=0.0),
                )
            end
            return disc_val
        else
            xa = _general_runtime_pack_state_vector(pa)
            xb = _general_runtime_pack_state_vector(pb)
            diff_p = xb .- xa
            scale_p = 1.0 .+ max.(abs.(xa), abs.(xb))
            for aidx in ang_idxs
                diff_p[aidx] = rem(xb[aidx] - xa[aidx], 2.0 * pi, RoundNearest)
                scale_p[aidx] = 1.0
            end
            return maximum(abs.(diff_p ./ scale_p); init=0.0)
        end
    end

    start_t0 = Float64(clean_one_period_study.start_time_s)
    if use_vsc_diff && policy.subtick_pwm_resolution
        _general_enable_subtick_pwm_at_period_boundary!(seed, start_t0)
    end
    circ_stage = fill(:monitoring, n_circ)
    circ_prev_i0 = [Float64[] for _ in 1:n_circ]
    circ_prev_di0 = [Float64[] for _ in 1:n_circ]
    circ_one_minus_lam = fill(0.0, n_circ)

    function step_circulating_zero_sequence!(
        @nospecialize(in_integ),
        @nospecialize(target_integ),
    )
        n_circ == 0 && return (false, false)
        any_shifted = false
        any_hold_natural = false
        for g in 1:n_circ
            grp = circ_groups[g]
            i0_in, ipk_in, isc_in = _general_measure_group_zero_sequence(in_integ, grp)
            i0_out, ipk_out, isc_out = _general_measure_group_zero_sequence(target_integ, grp)
            sc_ref = max(5.0, isc_in, isc_out)
            di0 = i0_out .- i0_in
            i_knee = max(2.5, min(ipk_in, ipk_out))
            st = circ_stage[g]
            if st === :monitoring
                in_abs = maximum(abs, i0_in; init=0.0)
                out_abs = maximum(abs, i0_out; init=0.0)
                di_abs = maximum(abs, di0; init=0.0)
                if in_abs >= 1.15 * i_knee && di_abs / sc_ref > 0.012
                    in_abs_safe = max(1.0e-9, in_abs)
                    circ_prev_i0[g] = i0_in
                    circ_prev_di0[g] = di0
                    target_span = min(max(2.5 * di_abs, 0.60 * i_knee), 1.50 * i_knee)
                    i0_p2_target = ((in_abs_safe + target_span) / in_abs_safe) .* i0_in
                    _general_apply_circulating_zero_sequence_shift!(
                        target_integ, grp, i0_p2_target .- i0_out,
                    )
                    any_shifted = true
                    circ_stage[g] = :above_knee_p2
                elseif out_abs < 1.15 * i_knee && dot(di0, i0_out) > 0.0 && (
                    (in_abs > 0.15 && dot(i0_in, i0_out) > 0.0 && out_abs > in_abs &&
                     (di_abs / sc_ref > 0.012 || out_abs / sc_ref > 0.020)) ||
                    (out_abs / sc_ref > 0.025 && di_abs / sc_ref > 0.018)
                )
                    i0_target = (1.35 * i_knee / out_abs) .* i0_out
                    _general_apply_circulating_zero_sequence_shift!(
                        target_integ, grp, i0_target .- i0_out,
                    )
                    circ_stage[g] = :above_knee_p1
                    any_shifted = true
                end
            elseif st === :above_knee_p1
                di_abs = maximum(abs, di0; init=0.0)
                if di_abs / sc_ref <= 0.008
                    circ_stage[g] = :closed
                else
                    in_abs_safe = max(1.0e-9, maximum(abs, i0_in; init=0.0))
                    circ_prev_i0[g] = i0_in
                    circ_prev_di0[g] = di0
                    target_span = min(max(2.5 * di_abs, 0.60 * i_knee), 1.50 * i_knee)
                    i0_p2_target = ((in_abs_safe + target_span) / in_abs_safe) .* i0_in
                    _general_apply_circulating_zero_sequence_shift!(
                        target_integ, grp, i0_p2_target .- i0_out,
                    )
                    any_shifted = true
                    circ_stage[g] = :above_knee_p2
                end
            elseif st === :above_knee_p2
                ds_i0 = i0_in .- circ_prev_i0[g]
                dd_i0 = di0 .- circ_prev_di0[g]
                denom_s = dot(ds_i0, ds_i0)
                one_minus_lam = denom_s > 1.0e-9 ? (-dot(dd_i0, ds_i0) / denom_s) : 0.0
                if 0.05 <= one_minus_lam <= 1.50
                    circ_one_minus_lam[g] = one_minus_lam
                    lam_eff = 1.0 - one_minus_lam
                    shift_exact = (lam_eff / one_minus_lam) .* di0
                    max_s = maximum(abs, shift_exact; init=0.0)
                    if max_s > 4.0 * i_knee
                        shift_exact .*= (4.0 * i_knee / max_s)
                    end
                    _general_apply_circulating_zero_sequence_shift!(
                        target_integ, grp, shift_exact,
                    )
                    any_shifted = true
                end
                circ_stage[g] = :closed
            elseif st === :closed && circ_one_minus_lam[g] >= 0.05
                if maximum(abs, di0; init=0.0) / sc_ref > 0.008 &&
                   maximum(abs, i0_in; init=0.0) >= 1.05 * i_knee
                    oml = circ_one_minus_lam[g]
                    shift_polish = ((1.0 - oml) / oml) .* di0
                    max_s = maximum(abs, shift_polish; init=0.0)
                    if max_s <= 1.5 * i_knee
                        _general_apply_circulating_zero_sequence_shift!(
                            target_integ, grp, shift_polish,
                        )
                        any_shifted = true
                    end
                    circ_one_minus_lam[g] = 0.0
                end
            end
        end
        return (any_shifted, any_hold_natural)
    end

    n_vsc_units = length(vsc_units_seed)
    sat_th_prev  = fill(NaN, n_vsc_units)
    sat_dth_prev = fill(NaN, n_vsc_units)
    sat_r_prev   = fill(NaN, n_vsc_units)
    sat_dr_prev  = fill(NaN, n_vsc_units)

    function vsc_unit_polar_state(u)
        hasproperty(u, :control_state) && hasproperty(u, :held_measurement) &&
            hasproperty(u, :held_command) || return nothing
        cs = u.control_state
        hm = u.held_measurement
        hasproperty(cs, :angle_rad) &&
            hasproperty(cs, :direct_current_integral_v) &&
            hasproperty(cs, :quadrature_current_integral_v) &&
            hasproperty(hm, :phase_voltage_v) &&
            hasproperty(hm, :dc_link_voltage_v) || return nothing
        v_dq = SwitchDetailedVSC.park_transform(
            SwitchDetailedVSC.clarke_transform(hm.phase_voltage_v),
            cs.angle_rad,
        )
        vx = v_dq.direct + cs.direct_current_integral_v
        vy = v_dq.quadrature + cs.quadrature_current_integral_v
        vlim = 0.95 * hm.dc_link_voltage_v / sqrt(3.0)
        return (
            r = hypot(vx, vy),
            th = atan(vy, vx),
            vd = v_dq.direct,
            vq = v_dq.quadrature,
            vlim = vlim,
        )
    end

    function step_saturated_polar_manifold!(
        @nospecialize(in_integ),
        @nospecialize(target_integ);
        allow_jump::Bool=true,
    )
        (!use_vsc_diff || n_vsc_units == 0) && return false
        us_in = _runtime_vsc_units_tuple(in_integ.runtime)
        us_out = _runtime_vsc_units_tuple(target_integ.runtime)
        any_shifted = false
        for uidx in 1:min(n_vsc_units, length(us_in), length(us_out))
            if last_sat_fracs[uidx] >= 0.90
                pin = vsc_unit_polar_state(us_in[uidx])
                pout = vsc_unit_polar_state(us_out[uidx])
                if pin === nothing || pout === nothing || pout.vlim <= 0.0
                    sat_th_prev[uidx] = NaN; sat_dth_prev[uidx] = NaN
                    sat_r_prev[uidx] = NaN; sat_dr_prev[uidx] = NaN
                    continue
                end
                dth = rem(pout.th - pin.th, 2.0 * pi, RoundNearest)
                dr = pout.r - pin.r
                if allow_jump && isfinite(sat_th_prev[uidx]) && abs(dth) > 0.005
                    step_th = rem(pin.th - sat_th_prev[uidx], 2.0 * pi, RoundNearest)
                    if abs(step_th) > 0.005
                        slope_th = (dth - sat_dth_prev[uidx]) / step_th
                        if -1.5 <= slope_th <= -0.02
                            th_star = pin.th - dth / slope_th
                            dth_jump = clamp(
                                rem(th_star - pout.th, 2.0 * pi, RoundNearest),
                                -pi / 3,
                                pi / 3,
                            )
                            r_new = pout.r
                            if isfinite(sat_r_prev[uidx]) && abs(pin.r - sat_r_prev[uidx]) > 1.0
                                slope_r = (dr - sat_dr_prev[uidx]) / (pin.r - sat_r_prev[uidx])
                                if -1.8 <= slope_r <= -0.05
                                    r_cand = pin.r - dr / slope_r
                                    r_new = clamp(
                                        r_cand,
                                        pout.vlim,
                                        max(pout.r, pout.vlim) * 1.4,
                                    )
                                end
                            end
                            th_new = pout.th + dth_jump
                            id_new = r_new * cos(th_new) - pout.vd
                            iq_new = r_new * sin(th_new) - pout.vq
                            u_n = us_out[uidx]
                            dId = id_new - u_n.control_state.direct_current_integral_v
                            dIq = iq_new - u_n.control_state.quadrature_current_integral_v
                            u_n.control_state.direct_current_integral_v += dId
                            u_n.control_state.quadrature_current_integral_v += dIq
                            new_hc = _shift_vsc_held_command(
                                u_n.held_command,
                                u_n,
                                dId,
                                dIq,
                                0.0,
                                0.0,
                                0.0,
                                (0.0, 0.0, 0.0),
                                u_n.held_measurement.dc_link_voltage_v,
                            )
                            u_n.held_command = new_hc
                            u_n.control_state.held_duties = new_hc.duties
                            any_shifted = true
                        end
                    end
                end
                sat_th_prev[uidx] = pin.th
                sat_dth_prev[uidx] = dth
                sat_r_prev[uidx] = pin.r
                sat_dr_prev[uidx] = dr
            else
                sat_th_prev[uidx] = NaN; sat_dth_prev[uidx] = NaN
                sat_r_prev[uidx] = NaN; sat_dr_prev[uidx] = NaN
            end
        end
        return any_shifted
    end

    cur, max_kcl_a = eval_one_period(seed)
    T_cur_flat = if has_thermal
        T1 = _general_runtime_pack_thermal(cur.runtime)
        T_star = policy.thermal_anderson_acceleration ?
            _statcom_cauer_exact_closure(T_seed, T1, props_period, group_of_dev) : T1
        clamp.(_statcom_flatten_thermal(T_star), T_min_flat, T_max_flat)
    else
        Float64[]
    end
    if has_thermal
        _general_runtime_unpack_thermal!(cur.runtime, _statcom_unflatten_thermal(T_cur_flat, T_seed))
    end
    if use_vsc_diff
        _general_close_all_vsc_observer_lpfs!(seed, cur, period_s)
        _project_all_vsc_plls_to_synchronous_manifold!(cur)
    elseif policy.thermal_anderson_acceleration
        _general_close_open_loop_circuit_lpfs!(seed, cur, period_s)
    end
    settle_shifted = false
    if has_seq
        prev_cur = deepcopy(cur)
        cur, kcl_settle, dx_dc_settle = eval_period_measuring_ac_dc(prev_cur)
        if !isempty(dx_dc_settle) && any(!iszero, dx_dc_settle)
            _general_apply_differential_delta!(cur, dx_dc_settle)
            settle_shifted = true
        end
        max_kcl_a = max(max_kcl_a, kcl_settle)
        if has_thermal
            T_prev = _general_runtime_pack_thermal(prev_cur.runtime)
            T2 = _general_runtime_pack_thermal(cur.runtime)
            T_star2 = policy.thermal_anderson_acceleration ?
                _statcom_cauer_exact_closure(T_prev, T2, props_period, group_of_dev) : T2
            T_cur_flat = clamp.(_statcom_flatten_thermal(T_star2), T_min_flat, T_max_flat)
            _general_runtime_unpack_thermal!(cur.runtime, _statcom_unflatten_thermal(T_cur_flat, T_seed))
        end
        _general_close_all_vsc_observer_lpfs!(prev_cur, cur, period_s)
        if n_circ > 0
            c_sh, _ = step_circulating_zero_sequence!(prev_cur, cur)
            settle_shifted |= c_sh
        end
        if use_vsc_diff && (isempty(dx_dc_settle) || !any(!iszero, dx_dc_settle))
            step_saturated_polar_manifold!(prev_cur, cur; allow_jump=false)
        end
    end

    x_cur, scales_cur, angle_indices, obs_lpf_indices = if use_vsc_diff
        _general_pack_differential_subspace_with_observers(cur)
    else
        xv, ai = _general_runtime_pack_state_vector_with_angle(cur)
        (xv, 1.0 .+ abs.(xv), ai, Int[])
    end
    scales_aa = copy(scales_cur)
    for aidx in angle_indices
        scales_aa[aidx] = 1.0
    end
    seq_cur = has_seq ? _pack_all_vsc_sequences(cur.runtime) : Float64[]
    template = deepcopy(cur)
    x_template = copy(x_cur)

    R_hist = Vector{Vector{Float64}}()
    X_hist = Vector{Vector{Float64}}()
    T_hist = Vector{Vector{Float64}}()
    S_hist = Vector{Vector{Float64}}()
    G_hist = Any[]
    aa_window = policy.slow_state_anderson_acceleration ? 6 : 1

    best_cand = deepcopy(cur)
    best_out_next = nothing
    best_x_out_next = Float64[]
    best_g_vec = Float64[]
    best_seq_out = Float64[]
    best_T_target_flat = Float64[]
    last_pure_template = deepcopy(cur)
    best_abs = Inf
    best_scaled = Inf
    prev_scaled = Inf
    first_scaled = Inf
    last_scaled = Inf
    last_mode_same = true
    last_dominant_idx = 1
    dx_sign_accum = zeros(Float64, length(x_cur))
    dx_abs_accum = zeros(Float64, length(x_cur))
    converged = false
    verified_step1_disc = Inf
    iters_used = 0
    prev_closed = BitVector(getfield.(_runtime_devices_tuple(cur.runtime), :closed))
    next_cand_is_pure_output = !settle_shifted
    prev_natural_r = nothing

    for iter in 1:policy.maximum_iterations
        iters_used = iter
        cand = deepcopy(template)
        cand_is_pure_output = next_cand_is_pure_output
        if use_vsc_diff
            dx_apply = x_cur .- x_template
            for aidx in angle_indices
                dx_apply[aidx] = rem(x_cur[aidx] - x_template[aidx], 2.0 * pi, RoundNearest)
            end
            if any(!iszero, dx_apply)
                cand_is_pure_output = false
                _general_apply_differential_delta!(cand, dx_apply)
            end
            if has_seq && !isempty(seq_cur) && any(!iszero, dx_apply)
                _unpack_all_vsc_sequences!(cand.runtime, seq_cur)
            end
        else
            _general_runtime_unpack_state_vector!(cand, x_cur)
            has_seq && _unpack_all_vsc_sequences!(cand.runtime, seq_cur)
        end
        T_in = has_thermal ? _statcom_unflatten_thermal(T_cur_flat, T_seed) : Vector{Float64}[]
        has_thermal && _general_runtime_unpack_thermal!(cand.runtime, T_in)

        out, kcl_it, dx_dc_iter = if use_vsc_diff && !has_seq && iter == 1
            eval_period_measuring_ac_dc(cand)
        elseif !cand_is_pure_output
            try
                (eval_one_period(cand)..., Float64[])
            catch err
                if err isa DomainError || err isa ArgumentError ||
                   err isa NonlinearSolveFailure
                    empty!(R_hist); empty!(X_hist); empty!(T_hist); empty!(S_hist); empty!(G_hist)
                    cand = deepcopy(best_out_next !== nothing ? best_out_next : last_pure_template)
                    has_thermal && _general_runtime_unpack_thermal!(cand.runtime, T_in)
                    cand_is_pure_output = true
                    (eval_one_period(cand)..., Float64[])
                else
                    rethrow(err)
                end
            end
        else
            (eval_one_period(cand)..., Float64[])
        end
        max_kcl_a = max(max_kcl_a, kcl_it)
        cur_closed = BitVector(getfield.(_runtime_devices_tuple(out.runtime), :closed))
        mode_same = conduction_mode_matches(cand, out)
        last_mode_same = mode_same

        x_in, scales_in, _ = if use_vsc_diff
            _general_pack_differential_subspace(cand)
        else
            xv = _general_runtime_pack_state_vector(cand)
            (xv, 1.0 .+ abs.(xv), angle_indices)
        end
        x_out, scales_out, _ = if use_vsc_diff
            _general_pack_differential_subspace(out)
        else
            xv = _general_runtime_pack_state_vector(out)
            (xv, 1.0 .+ abs.(xv), angle_indices)
        end
        dx = x_out .- x_in
        scales_x = use_vsc_diff ? max.(scales_in, scales_out) : (1.0 .+ max.(abs.(x_in), abs.(x_out)))
        for aidx in angle_indices
            dx[aidx] = rem(x_out[aidx] - x_in[aidx], 2.0 * pi, RoundNearest)
            scales_x[aidx] = 1.0
        end
        if iter == 1
            scales_aa = copy(scales_x)
        end
        scaled_components = abs.(dx ./ scales_x)
        if !isempty(scaled_components)
            last_dominant_idx = argmax(scaled_components)
            if length(dx) == length(dx_sign_accum)
                dx_sign_accum .+= dx
                dx_abs_accum .+= abs.(dx)
            end
        end
        abs_res = maximum(abs, dx; init=0.0)
        scaled_res = maximum(scaled_components; init=0.0)

        T_out_flat = Float64[]
        T_target_flat = Float64[]
        if has_thermal
            T_out = _general_runtime_pack_thermal(out.runtime)
            T_out_flat = _statcom_flatten_thermal(T_out)
            dT = T_out_flat .- T_cur_flat
            abs_res = max(abs_res, maximum(abs, dT; init=0.0))
            scaled_res = max(scaled_res, maximum(abs.(dT ./ (1.0 .+ max.(abs.(T_cur_flat), abs.(T_out_flat)))); init=0.0))
            T_tgt = policy.thermal_anderson_acceleration ?
                _statcom_cauer_exact_closure(T_in, T_out, props_period, group_of_dev) : T_out
            T_target_flat = clamp.(_statcom_flatten_thermal(T_tgt), T_min_flat, T_max_flat)
        end

        seq_out = Float64[]
        if has_seq
            seq_in_vec = use_vsc_diff ? _pack_all_vsc_sequences(cand.runtime) : seq_cur
            seq_out = _pack_all_vsc_sequences(out.runtime)
            ds = seq_out .- seq_in_vec
            abs_res = max(abs_res, maximum(abs, ds; init=0.0))
            if use_vsc_diff
                seq_sc = max(20.0, maximum(abs, seq_in_vec; init=20.0), maximum(abs, seq_out; init=20.0))
                scaled_res = max(scaled_res, maximum(abs.(ds) ./ seq_sc; init=0.0))
            else
                scaled_res = max(scaled_res, maximum(abs.(ds ./ (1.0 .+ max.(abs.(seq_in_vec), abs.(seq_out)))); init=0.0))
            end
        end

        iter == 1 && (first_scaled = scaled_res)
        last_scaled = scaled_res

        is_new_best = scaled_res < best_scaled
        if is_new_best
            best_scaled = scaled_res
            best_abs = abs_res
            best_cand = deepcopy(out)
            if has_thermal
                _general_runtime_unpack_thermal!(best_cand.runtime, _statcom_unflatten_thermal(T_target_flat, T_seed))
            end
        end

        if (use_vsc_diff || mode_same) && (abs_res <= policy.absolute_state_tolerance || scaled_res <= policy.relative_state_tolerance)
            p_in = deepcopy(cand)
            if has_thermal
                _general_runtime_unpack_thermal!(p_in.runtime, _statcom_unflatten_thermal(T_target_flat, T_seed))
            end
            p_out = deepcopy(out)
            if has_thermal
                _general_runtime_unpack_thermal!(p_out.runtime, _statcom_unflatten_thermal(T_target_flat, T_seed))
            end
            advance_fn!(p_in, 1)
            advance_fn!(p_out, 1)
            step1_disc = measure_step_discontinuity(p_in, p_out, angle_indices)
            if step1_disc <= 0.95 * policy.first_step_scaled_discontinuity_tolerance
                converged = true
                verified_step1_disc = step1_disc
                best_abs = abs_res
                best_scaled = scaled_res
                best_cand = deepcopy(cand)
                if has_thermal
                    _general_runtime_unpack_thermal!(best_cand.runtime, _statcom_unflatten_thermal(T_target_flat, T_seed))
                end
                break
            end
        end

        if !use_vsc_diff && cur_closed != prev_closed
            empty!(R_hist); empty!(X_hist); empty!(T_hist); empty!(S_hist); empty!(G_hist)
        end
        prev_closed = cur_closed

        out_next = deepcopy(out)
        dc_shifted = false
        if use_vsc_diff && !isempty(dx_dc_iter) && any(!iszero, dx_dc_iter)
            _general_apply_differential_delta!(out_next, dx_dc_iter)
            dc_shifted = true
        end
        circ_shifted = false
        circ_hold_natural = false
        if use_vsc_diff && n_circ > 0
            circ_shifted, circ_hold_natural = step_circulating_zero_sequence!(cand, out_next)
        end
        sat_shifted = false
        if use_vsc_diff && !dc_shifted
            sat_shifted = step_saturated_polar_manifold!(cand, out_next)
        end
        if use_vsc_diff
            _general_close_all_vsc_observer_lpfs!(cand, out_next, period_s)
            x_out, _, _ = _general_pack_differential_subspace(out_next)
            dx = x_out .- x_in
            for aidx in angle_indices
                dx[aidx] = rem(x_out[aidx] - x_in[aidx], 2.0 * pi, RoundNearest)
            end
        elseif policy.thermal_anderson_acceleration
            if _general_close_open_loop_circuit_lpfs!(cand, out_next, period_s)
                x_out = _general_runtime_pack_state_vector(out_next)
                dx = x_out .- x_in
                for aidx in angle_indices
                    dx[aidx] = rem(x_out[aidx] - x_in[aidx], 2.0 * pi, RoundNearest)
                end
            end
        end

        if circ_shifted
            best_scaled = Inf
            best_out_next = nothing
            scales_aa = copy(scales_x)
        end

        g_vec = x_out
        if is_new_best && !circ_shifted && !sat_shifted
            best_out_next = deepcopy(out_next)
            best_x_out_next = copy(x_out)
            best_g_vec = copy(x_out)
            has_seq && (best_seq_out = copy(seq_out))
            has_thermal && (best_T_target_flat = copy(T_target_flat))
        end

        if use_vsc_diff && length(R_hist) >= 2 && scaled_res > 3.0 * best_scaled && best_out_next !== nothing
            empty!(R_hist); empty!(X_hist); empty!(T_hist); empty!(S_hist); empty!(G_hist)
            template = deepcopy(best_out_next)
            last_pure_template = deepcopy(template)
            x_template = copy(best_x_out_next)
            x_cur = copy(best_g_vec)
            has_seq && !isempty(best_seq_out) && (seq_cur = copy(best_seq_out))
            has_thermal && (T_cur_flat = copy(best_T_target_flat))
            prev_scaled = best_scaled
            next_cand_is_pure_output = true
            prev_natural_r = nothing
            continue
        end

        template = deepcopy(out_next)
        last_pure_template = deepcopy(out_next)
        x_template = copy(x_out)
        prev_scaled = scaled_res

        if dc_shifted || circ_shifted || sat_shifted || circ_hold_natural
            empty!(R_hist); empty!(X_hist); empty!(T_hist); empty!(S_hist); empty!(G_hist)
            x_cur = copy(x_out)
            has_seq && (seq_cur = copy(seq_out))
            has_thermal && (T_cur_flat = copy(T_target_flat))
            next_cand_is_pure_output = !(dc_shifted || circ_shifted || sat_shifted)
            prev_natural_r = nothing
            continue
        end

        if use_vsc_diff && !same_switch_mode(cand, out)
            empty!(R_hist); empty!(X_hist); empty!(T_hist); empty!(S_hist); empty!(G_hist)
            x_cur = copy(x_out)
            has_seq && (seq_cur = copy(seq_out))
            has_thermal && (T_cur_flat = copy(T_target_flat))
            next_cand_is_pure_output = true
            prev_natural_r = nothing
            continue
        end

        if use_vsc_diff && !isempty(G_hist) && !same_switch_mode(G_hist[end], out_next)
            empty!(R_hist); empty!(X_hist); empty!(T_hist); empty!(S_hist); empty!(G_hist)
        end

        r_vec = use_vsc_diff ? (dx ./ scales_aa) : (dx ./ scales_x)
        if use_vsc_diff && !isempty(obs_lpf_indices)
            r_vec[obs_lpf_indices] .= 0.0
        end

        if use_vsc_diff && cand_is_pure_output && prev_natural_r !== nothing &&
           same_switch_mode(cand, out_next) &&
           scaled_res <= 3.0 * policy.relative_state_tolerance &&
           norm(r_vec) > 0.0 && norm(prev_natural_r) > 0.0 &&
           dot(r_vec, prev_natural_r) < -0.5 * norm(r_vec) * norm(prev_natural_r)
            mid_snap = _general_blend_same_mode_integrators(
                Any[cand, out_next], Float64[0.5, 0.5], start_t0,
            )
            if has_thermal
                _general_runtime_unpack_thermal!(
                    mid_snap.runtime, _statcom_unflatten_thermal(T_target_flat, T_seed),
                )
                T_cur_flat = copy(T_target_flat)
            end
            template = mid_snap
            x_template, _, _ = _general_pack_differential_subspace(template)
            x_cur = copy(x_template)
            has_seq && (seq_cur = _pack_all_vsc_sequences(template.runtime))
            empty!(R_hist); empty!(X_hist); empty!(T_hist); empty!(S_hist); empty!(G_hist)
            next_cand_is_pure_output = false
            prev_natural_r = nothing
            continue
        end

        push!(R_hist, r_vec)
        push!(X_hist, g_vec)
        has_thermal && push!(T_hist, T_target_flat)
        has_seq && push!(S_hist, seq_out)
        use_vsc_diff && push!(G_hist, deepcopy(out_next))
        while length(R_hist) > aa_window
            popfirst!(R_hist)
            popfirst!(X_hist)
            has_thermal && popfirst!(T_hist)
            has_seq && popfirst!(S_hist)
            use_vsc_diff && !isempty(G_hist) && popfirst!(G_hist)
        end

        aa_reg = 1.0e-3
        aa_max_gamma = use_vsc_diff ? 3.0 : 1.5
        alpha = _solve_anderson_weights(R_hist, aa_reg, aa_max_gamma)
        is_natural_alpha = length(alpha) == 1 && alpha[1] == 1.0
        if use_vsc_diff && length(G_hist) >= 2 && !is_natural_alpha
            blended = _general_blend_same_mode_integrators(G_hist, alpha, start_t0)
            template = blended
            x_template, _, _ = _general_pack_differential_subspace(template)
            x_cur = copy(x_template)
            has_seq && (seq_cur = _pack_all_vsc_sequences(template.runtime))
            if has_thermal
                T_cur_flat = policy.thermal_anderson_acceleration ?
                    copy(T_target_flat) :
                    clamp.(sum(alpha[i] .* T_hist[i] for i in eachindex(alpha)), T_min_flat, T_max_flat)
            end
        else
            if !isempty(angle_indices) && length(alpha) > 1
                x_comb = zeros(Float64, length(g_vec))
                for i in eachindex(alpha)
                    xi = copy(X_hist[i])
                    for aidx in angle_indices
                        ref_ang = X_hist[end][aidx]
                        xi[aidx] = ref_ang + rem(xi[aidx] - ref_ang, 2.0 * pi, RoundNearest)
                    end
                    x_comb .+= alpha[i] .* xi
                end
                x_cur = x_comb
            else
                x_cur = sum(alpha[i] .* X_hist[i] for i in eachindex(alpha))
            end
            if use_vsc_diff && !isempty(obs_lpf_indices)
                x_cur[obs_lpf_indices] .= x_out[obs_lpf_indices]
            end
            if has_thermal
                T_cur_flat = policy.thermal_anderson_acceleration ?
                    copy(T_target_flat) :
                    clamp.(sum(alpha[i] .* T_hist[i] for i in eachindex(alpha)), T_min_flat, T_max_flat)
            end
            if has_seq && !isempty(S_hist)
                seq_cur = sum(alpha[i] .* S_hist[i] for i in eachindex(alpha))
            end
        end
        next_cand_is_pure_output = is_natural_alpha
        prev_natural_r = is_natural_alpha ? copy(r_vec) : nothing
    end

    if !converged
        if study isa GeneralCircuits.CircuitStudy
            dom_owner = _general_circuit_dominant_state_owner(best_cand, last_dominant_idx)
            monotonic_drift = (last_dominant_idx <= length(dx_abs_accum)) &&
                (dx_abs_accum[last_dominant_idx] > 0.0) &&
                (abs(dx_sign_accum[last_dominant_idx]) >= 0.90 * dx_abs_accum[last_dominant_idx])
            diag_code = if monotonic_drift || last_scaled >= 0.98 * first_scaled
                :aperiodic_state_drift
            elseif !last_mode_same
                :switching_limit_cycle
            else
                :residual_stagnation
            end
            msg = "periodic initialization did not converge within $(policy.maximum_iterations) iterations on circuit $(study.circuit.name) (diagnostic=$(diag_code), owner=$(dom_owner), abs=$(best_abs), scaled=$(best_scaled))"
            xb_fail = _general_runtime_pack_state_vector(best_cand)
            sig_fail = bytes2hex(sha256(join((
                study.circuit.signature_sha256,
                String(diag_code),
                repr(xb_fail),
            ), '\n')))
            fail_rep = GeneralCircuits.CircuitInitializationReport(
                :aimora_general_circuit_initialization_report_v1,
                StudyCore.PeriodicInitialization,
                :non_convergent,
                :general_periodic_propagator_anderson,
                study.integration_method,
                study.timestep_s,
                period_s,
                iters_used,
                length(xb_fail) + length(T_cur_flat),
                best_abs,
                best_scaled,
                Inf,
                max_kcl_a,
                diag_code,
                dom_owner,
                String[msg],
                sig_fail,
            )
            throw(GeneralCircuits.CircuitPeriodicInitializationError(diag_code, dom_owner, msg, fail_rep))
        end
        throw(ArgumentError(
            "periodic initialization did not converge within $(policy.maximum_iterations) iterations (abs=$(best_abs), scaled=$(best_scaled))",
        ))
    end

    # Independent first-step phase discontinuity probe
    first_step_disc = if isfinite(verified_step1_disc) && !has_thermal_elec_coupling
        verified_step1_disc
    else
        probe_a = deepcopy(best_cand)
        advance_fn!(probe_a, 1)
        probe_b, _ = eval_one_period(best_cand)
        advance_fn!(probe_b, 1)
        measure_step_discontinuity(probe_a, probe_b, angle_indices)
    end
    first_step_disc <= policy.first_step_scaled_discontinuity_tolerance || throw(ArgumentError(
        "periodic initialization failed independent first-step phase probe (scaled discontinuity=$(first_step_disc) > $(policy.first_step_scaled_discontinuity_tolerance))",
    ))

    # Transfer converged periodic initial condition onto caller's full-horizon study.
    # Copy discrete valve/conduction states FIRST so closed-switch KVL projection sees the exact periodic mode:
    seeded = prepare_fn(study)
    seeded isa parentmodule(@__MODULE__).SolverUnavailableResult && return seeded
    for (dv, sv) in zip(_runtime_devices_tuple(seeded.runtime), _runtime_devices_tuple(best_cand.runtime))
        dv.closed = sv.closed
        dv.reverse_diode_conducting = sv.reverse_diode_conducting
        dv.conduction_direction = sv.conduction_direction
        dv.last_conductance = sv.last_conductance
        dv.last_history_current_a = sv.last_history_current_a
        dv.last_voltage = sv.last_voltage
        dv.last_current = sv.last_current
        dv.last_forward_current_a = sv.last_forward_current_a
        dv.last_reverse_diode_current_a = sv.last_reverse_diode_current_a
        dv.last_snubber_current_a = sv.last_snubber_current_a
        dv.last_semiconductor_loss_w = sv.last_semiconductor_loss_w
        dv.previous_semiconductor_loss_w = sv.previous_semiconductor_loss_w
        dv.last_transition_time_s = sv.last_transition_time_s
        if dv.gate_driver !== nothing && sv.gate_driver !== nothing
            dv.gate_driver.commanded_on = sv.gate_driver.commanded_on
            dv.gate_driver.applied_on = sv.gate_driver.applied_on
            dv.gate_driver.pending_state = sv.gate_driver.pending_state
            dv.gate_driver.pending_transition_time_s = sv.gate_driver.pending_transition_time_s
            dv.gate_driver.last_command_time_s = sv.gate_driver.last_command_time_s
            dv.gate_driver.last_turn_on_time_s = sv.gate_driver.last_turn_on_time_s
            dv.gate_driver.last_turn_off_time_s = sv.gate_driver.last_turn_off_time_s
        end
        if dv.snubber !== nothing && sv.snubber !== nothing
            dv.snubber.last_resistor_loss_w = sv.snubber.last_resistor_loss_w
        end
        if dv.extended_fidelity !== nothing && sv.extended_fidelity !== nothing
            df, sf = dv.extended_fidelity, sv.extended_fidelity
            df.candidate_time_s = sf.candidate_time_s
            df.candidate_step_s = sf.candidate_step_s
            df.candidate_method = sf.candidate_method
            df.candidate_prepared = sf.candidate_prepared
            df.candidate_recovery_charge_c = sf.candidate_recovery_charge_c
            df.previous_terminal_voltage_v = sf.previous_terminal_voltage_v
            df.previous_terminal_current_a = sf.previous_terminal_current_a
            df.pending_event_current_a = sf.pending_event_current_a
            df.pending_event_blocking_voltage_v = sf.pending_event_blocking_voltage_v
            if df.junction_charge !== nothing && sf.junction_charge !== nothing
                df.junction_charge.last_capacitance_f = sf.junction_charge.last_capacitance_f
                df.junction_charge.last_displacement_current_a = sf.junction_charge.last_displacement_current_a
            end
            if df.recovered_charge !== nothing && sf.recovered_charge !== nothing
                drc, src_rc = df.recovered_charge, sf.recovered_charge
                drc.recovery_active = src_rc.recovery_active
                drc.stored_charge_c = src_rc.stored_charge_c
                drc.previous_stored_charge_c = src_rc.previous_stored_charge_c
                drc.last_recovery_current_a = src_rc.last_recovery_current_a
                drc.peak_reverse_current_a = src_rc.peak_reverse_current_a
                drc.last_recovery_duration_s = src_rc.last_recovery_duration_s
                drc.recovery_start_time_s = src_rc.recovery_start_time_s
                drc.last_recovery_zero_time_s = src_rc.last_recovery_zero_time_s
                drc.episode = src_rc.episode
                if drc.stored_charge_c > 0.0
                    df.candidate_recovery_charge_c = drc.stored_charge_c
                end
            end
            if df.turn_off_tail !== nothing && sf.turn_off_tail !== nothing
                dtl, stl = df.turn_off_tail, sf.turn_off_tail
                dtl.active = stl.active
                dtl.current_a = stl.current_a
                dtl.initial_current_a = stl.initial_current_a
                dtl.last_duration_s = stl.last_duration_s
                dtl.turn_off_time_s = stl.turn_off_time_s
                dtl.last_cutoff_time_s = stl.last_cutoff_time_s
            end
            if df.switching_energy !== nothing && sf.switching_energy !== nothing
                df.switching_energy.last_event_energy_j = sf.switching_energy.last_event_energy_j
                df.switching_energy.last_reverse_recovery_start_time_s = sf.switching_energy.last_reverse_recovery_start_time_s
            end
        end
    end
    lin_dst = nonlinear_linear_system(seeded.runtime.network)
    lin_src = nonlinear_linear_system(best_cand.runtime.network)
    copyto!(lin_dst.v, lin_src.v)
    if hasproperty(seeded.runtime.network, :accepted_state) &&
       hasproperty(best_cand.runtime.network, :accepted_state) &&
       hasproperty(seeded.runtime.network.accepted_state, :constraint_current_a) &&
       length(seeded.runtime.network.accepted_state.constraint_current_a) ==
       length(best_cand.runtime.network.accepted_state.constraint_current_a)
        copyto!(
            seeded.runtime.network.accepted_state.constraint_current_a,
            best_cand.runtime.network.accepted_state.constraint_current_a,
        )
    end
    if hasproperty(seeded.runtime.network, :topology_signature) &&
       hasproperty(best_cand.runtime.network, :topology_signature)
        seeded.runtime.network.topology_signature = best_cand.runtime.network.topology_signature
        seeded.runtime.network.previous_topology_signature = best_cand.runtime.network.previous_topology_signature
    end
    if hasproperty(seeded.runtime, :control_states) && hasproperty(best_cand.runtime, :control_states)
        for (dst_st, src_st) in zip(seeded.runtime.control_states, best_cand.runtime.control_states)
            copyto!(dst_st.held_outputs, src_st.held_outputs)
            dst_st.next_sample_tick = src_st.next_sample_tick
            dst_st.hysteresis_on = src_st.hysteresis_on
        end
    end
    x_best = _general_runtime_pack_state_vector(best_cand)
    _general_runtime_unpack_state_vector!(seeded, x_best)
    if has_thermal
        _general_runtime_unpack_thermal!(seeded.runtime, _general_runtime_pack_thermal(best_cand.runtime))
    end
    for (edst, esrc) in zip(lin_dst.elements, lin_src.elements)
        if edst isa Lines.CoupledPhaseDomainLine && esrc isa Lines.CoupledPhaseDomainLine
            snap = Lines.coupled_frequency_dependent_line_snapshot(esrc)
            Lines.restore_coupled_frequency_dependent_line_snapshot!(edst, snap)
        end
    end
    if hasproperty(seeded.runtime, :lead_polarity) && hasproperty(best_cand.runtime, :lead_polarity)
        seeded.runtime.lead_polarity = best_cand.runtime.lead_polarity
        seeded.runtime.lag_polarity = best_cand.runtime.lag_polarity
        seeded.runtime.commanded_polarity = best_cand.runtime.commanded_polarity
    end
    if hasproperty(seeded.runtime, :pulse_end_time_s) && hasproperty(best_cand.runtime, :pulse_end_time_s)
        seeded.runtime.firing_angle_rad .= best_cand.runtime.firing_angle_rad
        seeded.runtime.control_integral .= best_cand.runtime.control_integral
        seeded.runtime.pulse_end_time_s .= best_cand.runtime.pulse_end_time_s
        seeded.runtime.selected_path .= best_cand.runtime.selected_path
        seeded.runtime.commutation_start_time_s .= best_cand.runtime.commutation_start_time_s
        seeded.runtime.commutation_active .= best_cand.runtime.commutation_active
        seeded.runtime.completed_overlap_angle_rad .= best_cand.runtime.completed_overlap_angle_rad
        seeded.runtime.overlap_angle_rad .= best_cand.runtime.overlap_angle_rad
        seeded.runtime.extinction_angle_rad .= best_cand.runtime.extinction_angle_rad
        seeded.runtime.commutation_failure .= best_cand.runtime.commutation_failure
    end
    dst_units = _runtime_vsc_units_tuple(seeded.runtime)
    src_units = _runtime_vsc_units_tuple(best_cand.runtime)
    dst_ctasks = _integrator_controller_tasks_tuple(seeded)
    for (uidx, (du, su)) in enumerate(zip(dst_units, src_units))
        du.control_state = deepcopy(su.control_state)
        hasproperty(du, :held_measurement) && (du.held_measurement = su.held_measurement)
        if hasproperty(du, :held_command)
            du.held_command = su.held_command
            uidx <= length(dst_ctasks) && (dst_ctasks[uidx].held_output = du.held_command)
        end
        if hasproperty(du, :protection) && hasproperty(su, :protection) &&
           du.protection !== nothing && su.protection !== nothing
            du.protection.violation_start_s = su.protection.violation_start_s
            du.protection.healthy_start_s = su.protection.healthy_start_s
            du.protection.tripped = su.protection.tripped
        end
        if hasproperty(du, :bridge_topology) && hasproperty(su, :bridge_topology) &&
           du.bridge_topology !== nothing && su.bridge_topology !== nothing
            du.bridge_topology.blocked = su.bridge_topology.blocked
            copyto!(du.bridge_topology.position_faults, su.bridge_topology.position_faults)
            copyto!(du.bridge_topology.last_terminal_voltage_v, su.bridge_topology.last_terminal_voltage_v)
            copyto!(du.bridge_topology.last_terminal_current_a, su.bridge_topology.last_terminal_current_a)
        end
        if hasproperty(du, :bridge_legs) && hasproperty(su, :bridge_legs) &&
           du.bridge_legs !== nothing && su.bridge_legs !== nothing
            for (dl, sl) in zip(du.bridge_legs, su.bridge_legs)
                dl.blocked = sl.blocked
                dl.requested_upper_on = sl.requested_upper_on
                dl.requested_lower_on = sl.requested_lower_on
                dl.last_command_time_s = sl.last_command_time_s
                dl.last_dc_positive_voltage_v = sl.last_dc_positive_voltage_v
                dl.last_ac_terminal_voltage_v = sl.last_ac_terminal_voltage_v
                dl.last_dc_negative_voltage_v = sl.last_dc_negative_voltage_v
            end
        end
        if hasproperty(du, :subtick_pwm_enabled) && hasproperty(su, :subtick_pwm_enabled)
            du.subtick_pwm_enabled = su.subtick_pwm_enabled
        end
        if hasproperty(du, :subtick_pwm_fall_time_s) && hasproperty(su, :subtick_pwm_fall_time_s)
            copyto!(du.subtick_pwm_fall_time_s, su.subtick_pwm_fall_time_s)
        end
    end
    dst_scheds = _integrator_schedulers_tuple(seeded)
    src_scheds = _integrator_schedulers_tuple(best_cand)
    for (sidx, (dsched, ssched)) in enumerate(zip(dst_scheds, src_scheds))
        u_dst = sidx <= length(dst_units) ? dst_units[sidx] : nothing
        for (dtask, stask) in zip(dsched.tasks, ssched.tasks)
            if dtask isa ExactSampledTask && stask isa ExactSampledTask
                dtask.next_tick = stask.next_tick
                dtask.last_execution_tick = stask.last_execution_tick
            elseif dtask isa ExactSampledControlTask && stask isa ExactSampledControlTask
                dtask.next_tick = stask.next_tick
                dtask.last_sample_tick = stask.last_sample_tick
                dtask.last_write_tick = stask.last_write_tick
                if u_dst !== nothing && hasproperty(u_dst, :held_command)
                    dtask.held_output = u_dst.held_command
                end
                empty!(dtask.pending)
                append!(dtask.pending, deepcopy(stask.pending))
            elseif dtask isa ExactPWMTask && stask isa ExactPWMTask
                dtask.next_carrier_tick = stask.next_carrier_tick
                dtask.next_edge_tick = stask.next_edge_tick
                dtask.gate_high = stask.gate_high
                dtask.last_edge_tick = stask.last_edge_tick
                dtask.last_requested_duty = stask.last_requested_duty
                dtask.last_quantized_duty = stask.last_quantized_duty
            end
        end
    end
    if hasproperty(seeded.runtime, :post_event_damping_pending) &&
       hasproperty(best_cand.runtime, :post_event_damping_pending)
        seeded.runtime.post_event_damping_pending = best_cand.runtime.post_event_damping_pending
    end
    seeded.transaction = TimestepTransaction(seeded.runtime)
    seeded.runtime.network.transaction = TimestepTransaction(seeded.runtime.network.accepted_state)
    nn_mod = parentmodule(typeof(seeded.runtime.network))
    isdefined(nn_mod, :_invalidate_system_scratch!) && nn_mod._invalidate_system_scratch!(seeded.runtime.network)
    record_initial!(seeded)

    roles_desc = discover_model_state_roles_runtime(seeded; period_s=period_s)
    inv_records = _facts_state_records_from_descriptor(roles_desc)
    state_dim = length(x_best) + length(T_cur_flat) +
        (has_seq ? length(_pack_all_vsc_sequences(seeded.runtime)) : 0)
    spec_sig = if study isa GeneralCircuits.CircuitStudy
        study.circuit.signature_sha256
    elseif hasproperty(study, :specification) && hasproperty(study.specification, :signature_sha256)
        study.specification.signature_sha256
    else
        string(nameof(typeof(study)))
    end
    state_sig = bytes2hex(sha256(join((
        spec_sig,
        repr(period_s),
        repr(x_best),
        repr(T_cur_flat),
    ), '\n')))
    if seeded isa GeneralCircuitIntegrator
        seeded.initialization_report = GeneralCircuits.CircuitInitializationReport(
            :aimora_general_circuit_initialization_report_v1,
            StudyCore.PeriodicInitialization,
            :converged,
            :general_periodic_propagator_anderson,
            study.integration_method,
            study.timestep_s,
            period_s,
            iters_used,
            state_dim,
            best_abs,
            best_scaled,
            first_step_disc,
            max_kcl_a,
            :ok,
            :periodic_orbit,
            String[],
            state_sig,
        )
    elseif hasproperty(seeded, :initialization_report)
        seeded.initialization_report = FACTSLCCSystems.FACTSLCCInitializationReport(
            :aimora_facts_lcc_initialization_report_v1,
            :converged,
            :general_periodic_propagator_anderson,
            period_s,
            iters_used,
            state_dim,
            best_abs,
            best_scaled,
            first_step_disc,
            max_kcl_a,
            inv_records,
            state_sig,
            String[],
        )
    end
    return seeded
end

# 1. Series VSC (SSSC) Periodic Initialization via General Framework
function _sssc_build_clean_periodic_study(
    study::FACTSLCCSystems.SwitchingDetailedSSSCStudy,
    period_s::Float64,
)
    horizon_s = study.start_time_s + period_s
    clean_params = _statcom_periodic_clean_parameters(study.vsc_parameters, horizon_s + 1.0)
    clean_req = SwitchDetailedVSC.ExtendedVSCPlantRequest(
        timestamp_s=study.plant_request.timestamp_s,
        valid_until_s=max(study.plant_request.valid_until_s, horizon_s + 1.0),
        available_active_power_w=study.plant_request.available_active_power_w,
        active_power_reference_w=study.plant_request.active_power_reference_w,
        reactive_power_reference_var=study.plant_request.reactive_power_reference_var,
        voltage_reference_v=study.plant_request.voltage_reference_v,
        frequency_reference_hz=study.plant_request.frequency_reference_hz,
        active_power_ramp_w_per_s=study.plant_request.active_power_ramp_w_per_s,
        reactive_power_ramp_var_per_s=study.plant_request.reactive_power_ramp_var_per_s,
        current_priority=study.plant_request.current_priority,
        provenance=study.plant_request.provenance,
    )
    clean_spec = FACTSLCCSystems.FACTSLCCSystemSpecification(
        study.specification.identity,
        study.specification.selection,
        study.specification.ports,
        FACTSLCCSystems.detailed_sssc_constituent_signatures(
            study.detailed_semiconductor,
            clean_params,
            study.injection_transformer,
        ),
        study.specification.rated_bases,
        study.specification.timing,
        study.specification.controls,
        study.specification.provenance,
        study.specification.validity_domain;
        event_commands=FACTSLCCSystems.FACTSLCCEventCommand[],
        uncertainty_alternatives=study.specification.uncertainty_alternatives,
        output_channels=study.specification.output_channels,
    )
    return FACTSLCCSystems.SwitchingDetailedSSSCStudy(
        clean_spec;
        source_phase_peak_voltage_v=study.source_phase_peak_voltage_v,
        source_resistance_ohm=study.source_resistance_ohm,
        load_resistance_ohm=study.load_resistance_ohm,
        load_inductance_h=study.load_inductance_h,
        vsc_parameters=clean_params,
        plant_request=clean_req,
        injection_transformer=study.injection_transformer,
        detailed_semiconductor=study.detailed_semiconductor,
        start_time_s=study.start_time_s,
        stop_time_s=horizon_s,
    )
end

function prepare_switching_detailed_sssc(
    study::FACTSLCCSystems.SwitchingDetailedSSSCStudy,
    policy::FACTSLCCSystems.FACTSLCCPeriodicInitializationPolicy,
)
    period_s = inv(study.vsc_parameters.frequency_hz)
    clean_study = _sssc_build_clean_periodic_study(study, period_s)
    return _solve_general_periodic_facts_study(
        study,
        clean_study,
        policy,
        prepare_switching_detailed_sssc,
        advance_switching_detailed_sssc!,
        integ -> _record_sssc_sample!(integ.recorder, integ.runtime, 1, 0.0),
        period_s,
    )
end

# 2. Shunt Thyristor Compensators (TCR, TSC, SVC) Periodic Initialization via General Framework
function prepare_switching_detailed_shunt_compensator(
    study::FACTSLCCSystems.SwitchingDetailedShuntCompensatorStudy,
    policy::FACTSLCCSystems.FACTSLCCPeriodicInitializationPolicy,
)
    period_s = inv(study.source_frequency_hz)
    clean_spec = FACTSLCCSystems.FACTSLCCSystemSpecification(
        study.specification.identity,
        study.specification.selection,
        study.specification.ports,
        study.specification.constituent_signatures,
        study.specification.rated_bases,
        study.specification.timing,
        study.specification.controls,
        study.specification.provenance,
        study.specification.validity_domain;
        event_commands=FACTSLCCSystems.FACTSLCCEventCommand[],
        uncertainty_alternatives=study.specification.uncertainty_alternatives,
        output_channels=study.specification.output_channels,
    )
    clean_study = FACTSLCCSystems.SwitchingDetailedShuntCompensatorStudy(
        clean_spec;
        source_phase_peak_voltage_v=study.source_phase_peak_voltage_v,
        source_frequency_hz=study.source_frequency_hz,
        source_resistance_ohm=study.source_resistance_ohm,
        tcr=study.tcr,
        tsc=study.tsc,
        detailed_semiconductor=study.detailed_semiconductor,
        initial_state=study.initial_state,
        start_time_s=study.start_time_s,
        stop_time_s=study.start_time_s + period_s,
    )
    return _solve_general_periodic_facts_study(
        study,
        clean_study,
        policy,
        prepare_switching_detailed_shunt_compensator,
        advance_switching_detailed_shunt_compensator!,
        integ -> _record_shunt_sample!(integ.recorder, integ.runtime, 1, 0.0),
        period_s,
    )
end

# 3. Series Thyristor Compensator (TCSC) Periodic Initialization via General Framework
function prepare_switching_detailed_series_compensator(
    study::FACTSLCCSystems.SwitchingDetailedSeriesCompensatorStudy,
    policy::FACTSLCCSystems.FACTSLCCPeriodicInitializationPolicy,
)
    period_s = inv(study.source_frequency_hz)
    clean_spec = FACTSLCCSystems.FACTSLCCSystemSpecification(
        study.specification.identity,
        study.specification.selection,
        study.specification.ports,
        study.specification.constituent_signatures,
        study.specification.rated_bases,
        study.specification.timing,
        study.specification.controls,
        study.specification.provenance,
        study.specification.validity_domain;
        event_commands=FACTSLCCSystems.FACTSLCCEventCommand[],
        uncertainty_alternatives=study.specification.uncertainty_alternatives,
        output_channels=study.specification.output_channels,
    )
    clean_study = FACTSLCCSystems.SwitchingDetailedSeriesCompensatorStudy(
        clean_spec;
        source_phase_peak_voltage_v=study.source_phase_peak_voltage_v,
        source_frequency_hz=study.source_frequency_hz,
        source_resistance_ohm=study.source_resistance_ohm,
        load_resistance_ohm=study.load_resistance_ohm,
        load_inductance_h=study.load_inductance_h,
        tcsc=study.tcsc,
        detailed_semiconductor=study.detailed_semiconductor,
        initial_state=study.initial_state,
        start_time_s=study.start_time_s,
        stop_time_s=study.start_time_s + period_s,
    )
    return _solve_general_periodic_facts_study(
        study,
        clean_study,
        policy,
        prepare_switching_detailed_series_compensator,
        advance_switching_detailed_series_compensator!,
        integ -> _record_series_sample!(integ.recorder, integ.runtime, 1, 0.0),
        period_s,
    )
end

# 4. Dual-Transformer Thyristor Quadrature Phase Shifter (QPS) Periodic Initialization via General Framework
function prepare_switching_detailed_quadrature_phase_shifter(
    study::FACTSLCCSystems.SwitchingDetailedQuadraturePhaseShifterStudy,
    policy::FACTSLCCSystems.FACTSLCCPeriodicInitializationPolicy,
)
    period_s = inv(study.source_frequency_hz)
    clean_spec = FACTSLCCSystems.FACTSLCCSystemSpecification(
        study.specification.identity,
        study.specification.selection,
        study.specification.ports,
        study.specification.constituent_signatures,
        study.specification.rated_bases,
        study.specification.timing,
        study.specification.controls,
        study.specification.provenance,
        study.specification.validity_domain;
        event_commands=FACTSLCCSystems.FACTSLCCEventCommand[],
        uncertainty_alternatives=study.specification.uncertainty_alternatives,
        output_channels=study.specification.output_channels,
    )
    clean_study = FACTSLCCSystems.SwitchingDetailedQuadraturePhaseShifterStudy(
        clean_spec;
        source_phase_peak_voltage_v=study.source_phase_peak_voltage_v,
        source_frequency_hz=study.source_frequency_hz,
        source_resistance_ohm=study.source_resistance_ohm,
        load_resistance_ohm=study.load_resistance_ohm,
        load_inductance_h=study.load_inductance_h,
        excitation_transformer=study.excitation_transformer,
        injection_transformer=study.injection_transformer,
        taps=study.taps,
        initial_tap_identity=study.initial_tap_identity,
        detailed_semiconductor=study.detailed_semiconductor,
        initial_state=study.initial_state,
        start_time_s=study.start_time_s,
        stop_time_s=study.start_time_s + period_s,
    )
    return _solve_general_periodic_facts_study(
        study,
        clean_study,
        policy,
        prepare_switching_detailed_quadrature_phase_shifter,
        advance_switching_detailed_quadrature_phase_shifter!,
        integ -> _record_quadrature_phase_shifter_sample!(integ.recorder, integ.runtime, 1, 0.0),
        period_s,
    )
end

# 5. Coupled Shared-DC VSC-FACTS (UPFC and Two-Line IPFC) Periodic Initialization via General Framework
function _shared_dc_vsc_facts_build_clean_periodic_study(
    study::Union{
        FACTSLCCSystems.SwitchingDetailedUPFCStudy,
        FACTSLCCSystems.SwitchingDetailedIPFCStudy,
    },
    period_s::Float64,
)
    horizon_s = study.start_time_s + period_s
    clean_units = map(study.units) do u
        clean_p = _statcom_periodic_clean_parameters(u.vsc_parameters, horizon_s + 1.0)
        clean_req = SwitchDetailedVSC.ExtendedVSCPlantRequest(
            timestamp_s=u.plant_request.timestamp_s,
            valid_until_s=max(u.plant_request.valid_until_s, horizon_s + 1.0),
            available_active_power_w=u.plant_request.available_active_power_w,
            active_power_reference_w=u.plant_request.active_power_reference_w,
            reactive_power_reference_var=u.plant_request.reactive_power_reference_var,
            voltage_reference_v=u.plant_request.voltage_reference_v,
            frequency_reference_hz=u.plant_request.frequency_reference_hz,
            active_power_ramp_w_per_s=u.plant_request.active_power_ramp_w_per_s,
            reactive_power_ramp_var_per_s=u.plant_request.reactive_power_ramp_var_per_s,
            current_priority=u.plant_request.current_priority,
            provenance=u.plant_request.provenance,
        )
        FACTSLCCSystems.SwitchingDetailedVSCFACTSUnit(
            u.identity,
            u.placement;
            vsc_parameters=clean_p,
            plant_request=clean_req,
            transformer=u.transformer,
            detailed_semiconductor=u.detailed_semiconductor,
        )
    end
    constituent_sigs = study isa FACTSLCCSystems.SwitchingDetailedUPFCStudy ?
        FACTSLCCSystems.detailed_upfc_constituent_signatures(clean_units) :
        FACTSLCCSystems.detailed_ipfc_constituent_signatures(clean_units)
    clean_spec = FACTSLCCSystems.FACTSLCCSystemSpecification(
        study.specification.identity,
        study.specification.selection,
        study.specification.ports,
        constituent_sigs,
        study.specification.rated_bases,
        study.specification.timing,
        study.specification.controls,
        study.specification.provenance,
        study.specification.validity_domain;
        event_commands=FACTSLCCSystems.FACTSLCCEventCommand[],
        uncertainty_alternatives=study.specification.uncertainty_alternatives,
        output_channels=study.specification.output_channels,
    )
    if study isa FACTSLCCSystems.SwitchingDetailedUPFCStudy
        return FACTSLCCSystems.SwitchingDetailedUPFCStudy(
            clean_spec;
            source_phase_peak_voltage_v=study.source_phase_peak_voltage_v,
            source_resistance_ohm=study.source_resistance_ohm,
            load_resistance_ohm=study.load_resistance_ohm,
            load_inductance_h=study.load_inductance_h,
            units=clean_units,
            start_time_s=study.start_time_s,
            stop_time_s=horizon_s,
        )
    else
        return FACTSLCCSystems.SwitchingDetailedIPFCStudy(
            clean_spec;
            source_phase_peak_voltage_v=study.source_phase_peak_voltage_v,
            source_resistance_ohm=study.source_resistance_ohm,
            line_load_resistance_ohm=study.line_load_resistance_ohm,
            line_load_inductance_h=study.line_load_inductance_h,
            units=clean_units,
            start_time_s=study.start_time_s,
            stop_time_s=horizon_s,
        )
    end
end

function prepare_switching_detailed_shared_dc_vsc_facts(
    study::Union{
        FACTSLCCSystems.SwitchingDetailedUPFCStudy,
        FACTSLCCSystems.SwitchingDetailedIPFCStudy,
    },
    policy::FACTSLCCSystems.FACTSLCCPeriodicInitializationPolicy,
)
    period_s = inv(study.units[1].vsc_parameters.frequency_hz)
    clean_study = _shared_dc_vsc_facts_build_clean_periodic_study(study, period_s)
    return _solve_general_periodic_facts_study(
        study,
        clean_study,
        policy,
        prepare_switching_detailed_shared_dc_vsc_facts,
        advance_switching_detailed_shared_dc_vsc_facts!,
        integ -> _record_shared_dc_vsc_facts_sample!(integ.recorder, integ.runtime, 1, 0.0),
        period_s,
    )
end

# 6. Six- and Twelve-Pulse Line-Commutated Converter HVDC (LCC-HVDC) Periodic Initialization via General Framework
function prepare_switching_detailed_lcc_hvdc(
    study::FACTSLCCSystems.SwitchingDetailedLCCHVDCStudy,
    policy::FACTSLCCSystems.FACTSLCCPeriodicInitializationPolicy,
)
    period_s = inv(study.source_frequency_hz)
    clean_spec = FACTSLCCSystems.FACTSLCCSystemSpecification(
        study.specification.identity,
        study.specification.selection,
        study.specification.ports,
        study.specification.constituent_signatures,
        study.specification.rated_bases,
        study.specification.timing,
        study.specification.controls,
        study.specification.provenance,
        study.specification.validity_domain;
        event_commands=FACTSLCCSystems.FACTSLCCEventCommand[],
        uncertainty_alternatives=study.specification.uncertainty_alternatives,
        output_channels=study.specification.output_channels,
    )
    clean_study = FACTSLCCSystems.SwitchingDetailedLCCHVDCStudy(
        clean_spec;
        poles=study.poles,
        rectifier_source_phase_peak_voltage_v=study.rectifier_source_phase_peak_voltage_v,
        inverter_source_phase_peak_voltage_v=study.inverter_source_phase_peak_voltage_v,
        inverter_source_angle_rad=study.inverter_source_angle_rad,
        source_frequency_hz=study.source_frequency_hz,
        rectifier_source_resistance_ohm=study.rectifier_source_resistance_ohm,
        inverter_source_resistance_ohm=study.inverter_source_resistance_ohm,
        detailed_semiconductor=study.detailed_semiconductor,
        vdcol=study.vdcol,
        metallic_return_resistance_ohm=study.metallic_return_resistance_ohm,
        metallic_return_inductance_h=study.metallic_return_inductance_h,
        metallic_return_preparation=study.metallic_return_preparation,
        extinction_margin_rad=study.extinction_margin_rad,
        start_time_s=study.start_time_s,
        stop_time_s=study.start_time_s + period_s,
    )
    return _solve_general_periodic_facts_study(
        study,
        clean_study,
        policy,
        prepare_switching_detailed_lcc_hvdc,
        advance_switching_detailed_lcc_hvdc!,
        integ -> _record_lcc_hvdc_sample!(integ.recorder, integ.runtime, 1, 0.0),
        period_s,
    )
end

# 7. Arbitrary User-Assembled CircuitStudy Periodic Initialization via Common Circuit-Level Engine
function prepare_general_circuit_periodic(
    study::GeneralCircuits.CircuitStudy,
    policy::StudyCore.ModelInitializationPolicy,
    period_s::Float64,
)
    clean_study = GeneralCircuits.CircuitStudy(
        study.circuit;
        start_time_s=study.start_time_s,
        stop_time_s=study.start_time_s + period_s,
        timestep_s=study.timestep_s,
        integration_method=study.integration_method,
        preserve_hardware_fixed_grid=policy.preserve_hardware_fixed_grid,
        fast_mode_decay_threshold=policy.fast_mode_decay_threshold,
    )
    facts_policy = FACTSLCCSystems.FACTSLCCPeriodicInitializationPolicy(policy)
    return _solve_general_periodic_facts_study(
        study,
        clean_study,
        facts_policy,
        st -> prepare_general_circuit(
            st;
            subtick_switching_enabled=policy.subtick_switching_resolution,
            ignore_disturbances=(st === clean_study),
        ),
        advance_general_circuit!,
        integ -> _record_general_circuit_sample!(integ.recorder, integ.runtime, 1),
        period_s,
    )
end

# 8. Unified Strategy-Dispatch Entrypoint for `AIMORA.initialize_model` and `ModelInitializationPolicy`
function prepare_facts_with_general_policy(
    study,
    policy::StudyCore.ModelInitializationPolicy,
)
    sel = select_initialization_strategy(
        study;
        strategy=policy.strategy,
        preserve_hardware_fixed_grid=policy.preserve_hardware_fixed_grid,
    )
    if sel.selected_strategy === StudyCore.PeriodicInitialization
        facts_policy = FACTSLCCSystems.FACTSLCCPeriodicInitializationPolicy(policy)
        study isa FACTSLCCSystems.SwitchingDetailedSTATCOMStudy &&
            return prepare_switching_detailed_statcom(study, facts_policy)
        study isa FACTSLCCSystems.SwitchingDetailedSSSCStudy &&
            return prepare_switching_detailed_sssc(study, facts_policy)
        study isa FACTSLCCSystems.SwitchingDetailedShuntCompensatorStudy &&
            return prepare_switching_detailed_shunt_compensator(study, facts_policy)
        study isa FACTSLCCSystems.SwitchingDetailedSeriesCompensatorStudy &&
            return prepare_switching_detailed_series_compensator(study, facts_policy)
        study isa FACTSLCCSystems.SwitchingDetailedQuadraturePhaseShifterStudy &&
            return prepare_switching_detailed_quadrature_phase_shifter(study, facts_policy)
        study isa Union{
            FACTSLCCSystems.SwitchingDetailedUPFCStudy,
            FACTSLCCSystems.SwitchingDetailedIPFCStudy,
        } && return prepare_switching_detailed_shared_dc_vsc_facts(study, facts_policy)
        study isa FACTSLCCSystems.SwitchingDetailedLCCHVDCStudy &&
            return prepare_switching_detailed_lcc_hvdc(study, facts_policy)
    end
    # Transient (or steady-state fallback on non-periodic operating points):
    study isa FACTSLCCSystems.SwitchingDetailedSTATCOMStudy &&
        return prepare_switching_detailed_statcom(study)
    study isa FACTSLCCSystems.SwitchingDetailedSSSCStudy &&
        return prepare_switching_detailed_sssc(study)
    study isa FACTSLCCSystems.SwitchingDetailedShuntCompensatorStudy &&
        return prepare_switching_detailed_shunt_compensator(study)
    study isa FACTSLCCSystems.SwitchingDetailedSeriesCompensatorStudy &&
        return prepare_switching_detailed_series_compensator(study)
    study isa FACTSLCCSystems.SwitchingDetailedQuadraturePhaseShifterStudy &&
        return prepare_switching_detailed_quadrature_phase_shifter(study)
    study isa Union{
        FACTSLCCSystems.SwitchingDetailedUPFCStudy,
        FACTSLCCSystems.SwitchingDetailedIPFCStudy,
    } && return prepare_switching_detailed_shared_dc_vsc_facts(study)
    study isa FACTSLCCSystems.SwitchingDetailedLCCHVDCStudy &&
        return prepare_switching_detailed_lcc_hvdc(study)
    throw(ArgumentError("unsupported FACTS/LCC study type $(typeof(study))"))
end

function execute_general_model_initialization(
    target,
    policy::StudyCore.ModelInitializationPolicy;
    timestep_s::Real=50.0e-6,
    kwargs...,
)
    sel = select_initialization_strategy(
        target;
        strategy=policy.strategy,
        preserve_hardware_fixed_grid=policy.preserve_hardware_fixed_grid,
    )
    unavailable_t = parentmodule(@__MODULE__).SolverUnavailableResult
    if target isa GeneralCircuits.CircuitStudy
        prepared = if sel.selected_strategy === StudyCore.PeriodicInitialization
            prepare_general_circuit_periodic(target, policy, sel.period_s)
        elseif sel.selected_strategy === StudyCore.SteadyStateInitialization
            integ = prepare_general_circuit(
                target;
                subtick_switching_enabled=policy.subtick_switching_resolution,
            )
            integ isa unavailable_t && return integ
            _solve_general_circuit_dc_steady_state!(integ, policy)
        else
            integ = prepare_general_circuit(
                target;
                subtick_switching_enabled=policy.subtick_switching_resolution,
            )
            integ isa unavailable_t && return integ
            x0 = _general_runtime_pack_state_vector(integ)
            sig = bytes2hex(sha256(join((
                target.circuit.signature_sha256,
                "transient",
                repr(x0),
            ), '\n')))
            integ.initialization_report = GeneralCircuits.CircuitInitializationReport(
                :aimora_general_circuit_initialization_report_v1,
                StudyCore.TransientInitialization,
                :prepared,
                :consistent_initial_algebraic_state,
                target.integration_method,
                target.timestep_s,
                sel.period_s,
                1,
                length(x0),
                integ.runtime.last_kcl_residual_a,
                integ.runtime.last_kcl_residual_a,
                0.0,
                integ.runtime.last_kcl_residual_a,
                sel.rationale,
                :nodal_network,
                String[],
                sig,
            )
            integ
        end
        prepared isa unavailable_t && return prepared
        roles = target.analysis.state_roles
        return StudyCore.InitializedModelResult(prepared, sel, roles, prepared.initialization_report)
    elseif target isa Union{
        FACTSLCCSystems.SwitchingDetailedSTATCOMStudy,
        FACTSLCCSystems.SwitchingDetailedSSSCStudy,
        FACTSLCCSystems.SwitchingDetailedShuntCompensatorStudy,
        FACTSLCCSystems.SwitchingDetailedSeriesCompensatorStudy,
        FACTSLCCSystems.SwitchingDetailedQuadraturePhaseShifterStudy,
        FACTSLCCSystems.SwitchingDetailedUPFCStudy,
        FACTSLCCSystems.SwitchingDetailedIPFCStudy,
        FACTSLCCSystems.SwitchingDetailedLCCHVDCStudy,
    }
        prepared = prepare_facts_with_general_policy(target, policy)
        prepared isa unavailable_t && return prepared
        roles = discover_model_state_roles_runtime(
            prepared;
            period_s=sel.period_s,
            fast_mode_decay_threshold=policy.fast_mode_decay_threshold,
        )
        rep = hasproperty(prepared, :initialization_report) ? prepared.initialization_report : nothing
        return StudyCore.InitializedModelResult(prepared, sel, roles, rep)
    elseif _is_converter_system_study(target)
        prepared = prepare_converter_system(target)
        prepared isa unavailable_t && return prepared
        roles = discover_model_state_roles_runtime(
            prepared;
            period_s=sel.period_s,
            fast_mode_decay_threshold=policy.fast_mode_decay_threshold,
        )
        return StudyCore.InitializedModelResult(prepared, sel, roles, nothing)
    elseif target isa Inverter.InverterParams
        eq = Inverter.grid_following_inverter_equilibrium(target; timestep_s=Float64(timestep_s))
        inv_obj = StudyCore.DynamicStateInventory(
            differential=(:id_a, :iq_a, :xid, :xiq),
            algebraic=(:vd_v, :vq_v, :active_power_w, :reactive_power_var),
        )
        roles = StudyCore.ModelStateRoleDescriptor(
            inv_obj,
            [(
                owner=:average_value_grid_following_inverter,
                role=:dq_current_and_pi_integrals,
                dimension=4,
                coordinate_basis=:synchronous_dq,
                symmetry=:so2_complex_pair,
                timescale_s=target.l_filter_h / max(target.r_filter_ohm, 1.0e-6),
                fast_mode=false,
                circular_period=0.0,
            )],
            [(owner=:inverter_terminals, role=:dq_voltage_and_power, dimension=4)],
            NamedTuple{(:owner, :kind, :dimension),Tuple{Symbol,Symbol,Int}}[],
            NamedTuple{(:owner, :kind, :stage_count, :group_count),Tuple{Symbol,Symbol,Int,Int}}[],
            NamedTuple{(:owner, :sample_count, :sample_period_s, :channels),Tuple{Symbol,Int,Float64,Int}}[],
            NamedTuple{(:owner, :device_count, :subtick_capable),Tuple{Symbol,Int,Bool}}[],
            NamedTuple{(:owner, :kind, :period_ticks),Tuple{Symbol,Symbol,Int}}[],
        )
        return StudyCore.InitializedModelResult(eq, sel, roles, eq)
    end
    throw(ArgumentError(
        "general model initialization does not yet have an execution adapter for $(typeof(target))",
    ))
end
