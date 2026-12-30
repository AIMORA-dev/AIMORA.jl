using .StudyCore: DynamicStateInventory,
                  ModelFidelity,
                  AverageValue,
                  SwitchingDetailed,
                  ModelInitializationStrategy,
                  AutomaticInitialization,
                  SteadyStateInitialization,
                  PeriodicInitialization,
                  TransientInitialization,
                  model_initialization_strategy,
                  model_initialization_strategy_symbol,
                  ModelInitializationPolicy,
                  ModelInitializationSelection,
                  ModelStateRoleDescriptor,
                  InitializedModelResult

export ModelInitializationStrategy,
       AutomaticInitialization,
       SteadyStateInitialization,
       PeriodicInitialization,
       TransientInitialization,
       model_initialization_strategy,
       model_initialization_strategy_symbol,
       ModelInitializationPolicy,
       ModelInitializationSelection,
       ModelStateRoleDescriptor,
       InitializedModelResult,
       select_initialization_strategy,
       periodic_initialization_supported,
       discover_model_state_roles,
       initialize_model

function FACTSLCCSystems.FACTSLCCPeriodicInitializationPolicy(
    policy::ModelInitializationPolicy,
)
    return FACTSLCCSystems.FACTSLCCPeriodicInitializationPolicy(
        maximum_iterations=policy.maximum_iterations,
        absolute_state_tolerance=policy.absolute_state_tolerance,
        relative_state_tolerance=policy.relative_state_tolerance,
        first_step_scaled_discontinuity_tolerance=
            policy.first_step_scaled_discontinuity_tolerance,
        thermal_anderson_acceleration=policy.linear_propagator_closure,
        slow_state_anderson_acceleration=policy.fast_slow_acceleration,
        subtick_pwm_resolution=policy.subtick_switching_resolution,
    )
end

function StudyCore.ModelInitializationPolicy(
    policy::FACTSLCCSystems.FACTSLCCPeriodicInitializationPolicy;
    strategy::Union{ModelInitializationStrategy,Symbol}=PeriodicInitialization,
    adaptive_substepping::Bool=true,
    preserve_hardware_fixed_grid::Bool=true,
    fast_mode_decay_threshold::Real=0.10,
)
    return ModelInitializationPolicy(
        strategy=strategy,
        maximum_iterations=policy.maximum_iterations,
        absolute_state_tolerance=policy.absolute_state_tolerance,
        relative_state_tolerance=policy.relative_state_tolerance,
        first_step_scaled_discontinuity_tolerance=
            policy.first_step_scaled_discontinuity_tolerance,
        fast_slow_acceleration=policy.slow_state_anderson_acceleration,
        linear_propagator_closure=policy.thermal_anderson_acceleration,
        subtick_switching_resolution=policy.subtick_pwm_resolution,
        adaptive_substepping=adaptive_substepping,
        preserve_hardware_fixed_grid=preserve_hardware_fixed_grid,
        fast_mode_decay_threshold=fast_mode_decay_threshold,
    )
end

"""Return true when AIMORA provides a periodic boundary-value equilibrium solver for `target`."""
function periodic_initialization_supported(target)::Bool
    hasproperty(target, :runtime) && hasproperty(target.runtime, :study) &&
        return periodic_initialization_supported(target.runtime.study)
    return target isa Union{
        GeneralCircuits.CircuitStudy,
        PowerQualityFACTS.AbstractPowerQualityFACTSStudy,
        FACTSLCCSystems.SwitchingDetailedSTATCOMStudy,
        FACTSLCCSystems.SwitchingDetailedSSSCStudy,
        FACTSLCCSystems.SwitchingDetailedShuntCompensatorStudy,
        FACTSLCCSystems.SwitchingDetailedSeriesCompensatorStudy,
        FACTSLCCSystems.SwitchingDetailedQuadraturePhaseShifterStudy,
        FACTSLCCSystems.SwitchingDetailedUPFCStudy,
        FACTSLCCSystems.SwitchingDetailedIPFCStudy,
        FACTSLCCSystems.SwitchingDetailedLCCHVDCStudy,
    }
end

function _build_circuit_nonconvergent_report(
    study::GeneralCircuits.CircuitStudy,
    strategy::ModelInitializationStrategy,
    diagnostic_code::Symbol,
    dominant_owner::Symbol,
    message::String,
)
    an = study.analysis
    sig = bytes2hex(GeneralCircuits.sha256(join((
        study.circuit.signature_sha256,
        String(diagnostic_code),
        message,
    ), '\n')))
    return GeneralCircuits.CircuitInitializationReport(
        :aimora_general_circuit_initialization_report_v1,
        strategy,
        :non_convergent,
        :precheck_equation_analysis,
        study.integration_method,
        study.timestep_s,
        an.fundamental_period_s,
        0,
        an.differential_dimension + an.algebraic_dimension,
        Inf,
        Inf,
        Inf,
        0.0,
        diagnostic_code,
        dominant_owner,
        String[message],
        sig,
    )
end

function select_initialization_strategy(
    study::GeneralCircuits.CircuitStudy;
    strategy::Union{ModelInitializationStrategy,Symbol}=AutomaticInitialization,
    preserve_hardware_fixed_grid::Bool=study.preserve_hardware_fixed_grid,
)
    requested = model_initialization_strategy(strategy)
    an = GeneralCircuits.analyze_circuit_equations(study)
    hw_grid = preserve_hardware_fixed_grid && an.hardware_task_count > 0
    f_fund = an.fundamental_frequency_hz
    period_s = an.fundamental_period_s

    if requested === AutomaticInitialization
        rationale = if an.aperiodic_reason !== :none && an.aperiodic_reason !== :deenergized_circuit
            an.aperiodic_reason
        elseif an.recommended_strategy === SteadyStateInitialization
            :stationary_dc_operating_point
        elseif an.recommended_strategy === PeriodicInitialization
            :commensurate_ac_or_switching_periodic_orbit
        else
            :transient_operating_point
        end
        return ModelInitializationSelection(
            requested,
            an.recommended_strategy,
            false,
            an.recommended_strategy === SteadyStateInitialization ? 0.0 : f_fund,
            an.recommended_strategy === SteadyStateInitialization ? 0.0 : period_s,
            hw_grid,
            rationale,
        )
    elseif requested === PeriodicInitialization
        if an.aperiodic_reason !== :none
            owner = an.aperiodic_reason in (:floating_ungrounded_subgraph, :voltage_capacitor_loop_hazard) ?
                :nodal_network :
                (an.aperiodic_reason === :open_loop_unbounded_integrator ? :control_system_blocks : :excitation_sources)
            msg = "periodic initialization is not admissible for circuit $(study.circuit.name): $(an.aperiodic_reason)"
            rep = _build_circuit_nonconvergent_report(study, PeriodicInitialization, an.aperiodic_reason, owner, msg)
            throw(GeneralCircuits.CircuitPeriodicInitializationError(an.aperiodic_reason, owner, msg, rep))
        end
        if period_s <= 0.0
            msg = "periodic initialization requires a positive AC excitation or switching carrier frequency in circuit $(study.circuit.name)"
            rep = _build_circuit_nonconvergent_report(study, PeriodicInitialization, :stationary_dc_circuit, :excitation_sources, msg)
            throw(GeneralCircuits.CircuitPeriodicInitializationError(:stationary_dc_circuit, :excitation_sources, msg, rep))
        end
        return ModelInitializationSelection(
            requested,
            PeriodicInitialization,
            true,
            f_fund,
            period_s,
            hw_grid,
            :user_override_periodic,
        )
    elseif requested === SteadyStateInitialization
        if an.aperiodic_reason in (:floating_ungrounded_subgraph, :voltage_capacitor_loop_hazard, :initial_step_disturbance)
            throw(ArgumentError("steady-state initialization is inadmissible for circuit $(study.circuit.name): $(an.aperiodic_reason)"))
        end
        return ModelInitializationSelection(
            requested,
            SteadyStateInitialization,
            true,
            0.0,
            0.0,
            hw_grid,
            :user_override_steady_state,
        )
    else
        return ModelInitializationSelection(
            requested,
            TransientInitialization,
            true,
            f_fund,
            period_s,
            hw_grid,
            :user_override_transient,
        )
    end
end

function _model_start_time_s(target)::Float64
    hasproperty(target, :start_time_s) && return Float64(getproperty(target, :start_time_s))
    hasproperty(target, :time_origin_s) && return Float64(getproperty(target, :time_origin_s))
    hasproperty(target, :runtime) && return _model_start_time_s(getproperty(target, :runtime))
    return 0.0
end

function _check_vsc_scenario_disturbance_at_start(vsc_params, t0::Float64)
    hasproperty(vsc_params, :scenario) || return (false, :none)
    sc = vsc_params.scenario
    if hasproperty(sc, :island_start_s) && hasproperty(sc, :reconnect_time_s) &&
       sc.island_start_s <= t0 < sc.reconnect_time_s
        return (true, :initial_islanded_operating_point)
    end
    if hasproperty(sc, :block_time_s) && hasproperty(sc, :restart_time_s) &&
       sc.block_time_s <= t0 < sc.restart_time_s
        return (true, :initial_blocked_operating_point)
    end
    if hasproperty(sc, :fault_start_s) && hasproperty(sc, :fault_end_s) &&
       sc.fault_start_s <= t0 < sc.fault_end_s &&
       (!hasproperty(sc, :fault_voltage_factor) || sc.fault_voltage_factor != 1.0)
        return (true, :initial_ac_fault_condition)
    end
    if hasproperty(sc, :dc_sag_start_s) && hasproperty(sc, :dc_sag_end_s) &&
       sc.dc_sag_start_s <= t0 < sc.dc_sag_end_s &&
       (!hasproperty(sc, :dc_sag_factor) || sc.dc_sag_factor != 1.0)
        return (true, :initial_dc_sag_condition)
    end
    return (false, :none)
end

function _has_initial_disturbance_or_block(target)
    t0 = _model_start_time_s(target)
    if hasproperty(target, :vsc_parameters)
        disturbed, reason = _check_vsc_scenario_disturbance_at_start(target.vsc_parameters, t0)
        disturbed && return (true, reason)
    end
    if hasproperty(target, :shunt_vsc_parameters)
        disturbed, reason = _check_vsc_scenario_disturbance_at_start(target.shunt_vsc_parameters, t0)
        disturbed && return (true, reason)
    end
    if hasproperty(target, :series_vsc_parameters)
        disturbed_vec = target.series_vsc_parameters isa Tuple || target.series_vsc_parameters isa AbstractVector ?
            target.series_vsc_parameters : (target.series_vsc_parameters,)
        for vp in disturbed_vec
            disturbed, reason = _check_vsc_scenario_disturbance_at_start(vp, t0)
            disturbed && return (true, reason)
        end
    end
    for collection_sym in (:units, :stations)
        if hasproperty(target, collection_sym)
            coll = getproperty(target, collection_sym)
            if coll isa Tuple || coll isa AbstractVector
                for item in coll
                    if hasproperty(item, :vsc_parameters)
                        disturbed, reason = _check_vsc_scenario_disturbance_at_start(item.vsc_parameters, t0)
                        disturbed && return (true, reason)
                    end
                    if hasproperty(item, :ac_source_peak_voltage_v) && Float64(item.ac_source_peak_voltage_v) <= 0.0
                        return (true, :deenergized_ac_source)
                    end
                end
            end
        end
    end
    if hasproperty(target, :specification)
        spec = target.specification
        if hasproperty(spec, :event_commands)
            for cmd in spec.event_commands
                if isapprox(cmd.time_s, t0; atol=1.0e-12, rtol=0.0) &&
                   cmd.kind in (
                       FACTSLCCSystems.FACTSLCCAlternatingCurrentFault,
                       FACTSLCCSystems.FACTSLCCDirectCurrentFault,
                       FACTSLCCSystems.FACTSLCCBlock,
                       FACTSLCCSystems.FACTSLCCBypass,
                       FACTSLCCSystems.FACTSLCCValveMisfire,
                   )
                    return (true, :initial_scheduled_disturbance)
                end
            end
        end
    end
    if hasproperty(target, :events)
        evts = getproperty(target, :events)
        if evts isa Tuple || evts isa AbstractVector
            for ev in evts
                if hasproperty(ev, :time_s) && isapprox(Float64(ev.time_s), t0; atol=1.0e-12, rtol=0.0)
                    return (true, :initial_scheduled_disturbance)
                end
            end
        end
    end
    for v_sym in (:source_phase_peak_voltage_v, :rectifier_source_phase_peak_voltage_v, :inverter_source_phase_peak_voltage_v)
        if hasproperty(target, v_sym) && Float64(getproperty(target, v_sym)) <= 0.0
            return (true, :deenergized_ac_source)
        end
    end
    if hasproperty(target, :input_voltage_v) && Float64(target.input_voltage_v) <= 0.0
        return (true, :deenergized_dc_source)
    end
    return (false, :none)
end

function _is_time_invariant_equilibrium_model(target)::Bool
    if hasproperty(target, :specification)
        spec = target.specification
        if hasproperty(spec, :selection) && hasproperty(spec.selection, :fidelity)
            spec.selection.fidelity === AverageValue && return true
        end
    end
    T_name = String(nameof(typeof(target)))
    if startswith(T_name, "Average") && (endswith(T_name, "Study") || endswith(T_name, "Initialization"))
        return true
    end
    target isa Inverter.InverterParams && return true
    return false
end

function _detect_model_frequencies_and_hardware_grid(target)
    f_ac = 0.0
    f_sw = 0.0
    has_hw_grid = false
    incommensurate = false

    register_f_ac!(val::Float64) = begin
        val <= 0.0 && return
        if f_ac <= 0.0
            f_ac = val
        elseif !isapprox(val, f_ac; atol=1.0e-9, rtol=1.0e-9)
            incommensurate = true
        end
    end

    if hasproperty(target, :vsc_parameters)
        vp = target.vsc_parameters
        hasproperty(vp, :frequency_hz) && register_f_ac!(Float64(vp.frequency_hz))
        hasproperty(vp, :carrier_frequency_hz) && (f_sw = max(f_sw, Float64(vp.carrier_frequency_hz)))
        has_hw_grid |= hasproperty(vp, :scheduler_tick_s) && vp.scheduler_tick_s > 0.0
    end
    if hasproperty(target, :shunt_vsc_parameters)
        vp = target.shunt_vsc_parameters
        hasproperty(vp, :frequency_hz) && register_f_ac!(Float64(vp.frequency_hz))
        hasproperty(vp, :carrier_frequency_hz) && (f_sw = max(f_sw, Float64(vp.carrier_frequency_hz)))
        has_hw_grid |= hasproperty(vp, :scheduler_tick_s) && vp.scheduler_tick_s > 0.0
    end
    if hasproperty(target, :series_vsc_parameters)
        vps = target.series_vsc_parameters
        vp_list = (vps isa Tuple || vps isa AbstractVector) ? vps : (vps,)
        for vp in vp_list
            hasproperty(vp, :frequency_hz) && register_f_ac!(Float64(vp.frequency_hz))
            hasproperty(vp, :carrier_frequency_hz) && (f_sw = max(f_sw, Float64(vp.carrier_frequency_hz)))
            has_hw_grid |= hasproperty(vp, :scheduler_tick_s) && vp.scheduler_tick_s > 0.0
        end
    end
    for collection_sym in (:units, :stations)
        if hasproperty(target, collection_sym)
            coll = getproperty(target, collection_sym)
            if coll isa Tuple || coll isa AbstractVector
                for item in coll
                    if hasproperty(item, :vsc_parameters)
                        vp = item.vsc_parameters
                        hasproperty(vp, :frequency_hz) && register_f_ac!(Float64(vp.frequency_hz))
                        hasproperty(vp, :carrier_frequency_hz) && (f_sw = max(f_sw, Float64(vp.carrier_frequency_hz)))
                        has_hw_grid |= hasproperty(vp, :scheduler_tick_s) && vp.scheduler_tick_s > 0.0
                    end
                end
            end
        end
    end

    if f_ac <= 0.0 && hasproperty(target, :source_frequency_hz)
        register_f_ac!(Float64(target.source_frequency_hz))
    end
    if f_ac <= 0.0 && hasproperty(target, :frequency_hz)
        register_f_ac!(Float64(target.frequency_hz))
    end
    if f_sw <= 0.0 && hasproperty(target, :switching_frequency_hz)
        f_sw = Float64(target.switching_frequency_hz)
    end
    if f_sw <= 0.0 && hasproperty(target, :carrier_frequency_hz)
        f_sw = Float64(target.carrier_frequency_hz)
    end

    fixed_step_s = 0.0
    if hasproperty(target, :timestep_s)
        fixed_step_s = Float64(target.timestep_s)
    end
    if hasproperty(target, :specification)
        spec = target.specification
        if f_ac <= 0.0 && hasproperty(spec, :rated_bases) &&
           hasproperty(spec.rated_bases, :frequency_hz)
            register_f_ac!(Float64(spec.rated_bases.frequency_hz))
        end
        if hasproperty(spec, :timing)
            tm = spec.timing
            if f_sw <= 0.0 && hasproperty(tm, :carrier_frequency_hz) && tm.carrier_frequency_hz > 0.0
                f_sw = Float64(tm.carrier_frequency_hz)
            elseif f_sw <= 0.0 && hasproperty(tm, :firing_frequency_hz) && tm.firing_frequency_hz > 0.0
                f_sw = Float64(tm.firing_frequency_hz)
            end
            if fixed_step_s <= 0.0 && hasproperty(tm, :fixed_step_s)
                fixed_step_s = Float64(tm.fixed_step_s)
            end
            has_hw_grid |= hasproperty(tm, :control_period_s) && tm.control_period_s > 0.0
        end
    end

    f_fund = f_ac > 0.0 ? f_ac : f_sw
    period_s = f_fund > 0.0 ? inv(f_fund) : 0.0
    step_commensurate = if period_s > 0.0 && fixed_step_s > 0.0
        steps = period_s / fixed_step_s
        isapprox(steps, round(steps); atol=1.0e-9, rtol=1.0e-9)
    else
        true
    end
    return (
        f_ac=f_ac,
        f_sw=f_sw,
        has_hw_grid=has_hw_grid,
        incommensurate=incommensurate,
        step_commensurate=step_commensurate,
    )
end

"""Automatically determine or validate an overridden initialization strategy from model structure, operating conditions, and solver capabilities."""
function select_initialization_strategy(
    target;
    strategy::Union{ModelInitializationStrategy,Symbol}=AutomaticInitialization,
    preserve_hardware_fixed_grid::Bool=true,
)
    hasproperty(target, :runtime) && hasproperty(target.runtime, :study) &&
        return select_initialization_strategy(
            target.runtime.study;
            strategy=strategy,
            preserve_hardware_fixed_grid=preserve_hardware_fixed_grid,
        )

    requested = model_initialization_strategy(strategy)
    disturbed, disturb_reason = _has_initial_disturbance_or_block(target)
    time_inv = _is_time_invariant_equilibrium_model(target)
    clocks = _detect_model_frequencies_and_hardware_grid(target)
    f_fund = clocks.f_ac > 0.0 ? clocks.f_ac : clocks.f_sw
    period_s = f_fund > 0.0 ? inv(f_fund) : 0.0
    hw_grid = preserve_hardware_fixed_grid && clocks.has_hw_grid
    periodic_capable = periodic_initialization_supported(target)

    if requested === AutomaticInitialization
        if disturbed
            return ModelInitializationSelection(
                requested,
                TransientInitialization,
                false,
                f_fund,
                period_s,
                hw_grid,
                disturb_reason,
            )
        elseif time_inv
            return ModelInitializationSelection(
                requested,
                SteadyStateInitialization,
                false,
                0.0,
                0.0,
                hw_grid,
                :time_invariant_or_average_value_equilibrium,
            )
        elseif clocks.incommensurate
            return ModelInitializationSelection(
                requested,
                TransientInitialization,
                false,
                f_fund,
                period_s,
                hw_grid,
                :incommensurate_multi_terminal_frequencies,
            )
        elseif period_s > 0.0 && !clocks.step_commensurate
            return ModelInitializationSelection(
                requested,
                TransientInitialization,
                false,
                f_fund,
                period_s,
                hw_grid,
                :non_integer_steps_per_period,
            )
        elseif period_s > 0.0 && periodic_capable
            return ModelInitializationSelection(
                requested,
                PeriodicInitialization,
                false,
                f_fund,
                period_s,
                hw_grid,
                :commensurate_ac_or_switching_periodic_orbit,
            )
        elseif period_s > 0.0
            return ModelInitializationSelection(
                requested,
                TransientInitialization,
                false,
                f_fund,
                period_s,
                hw_grid,
                :transient_preparation_only_for_target,
            )
        else
            return ModelInitializationSelection(
                requested,
                SteadyStateInitialization,
                false,
                0.0,
                0.0,
                hw_grid,
                :stationary_dc_operating_point,
            )
        end
    end

    # Explicit user override validation:
    if requested === PeriodicInitialization
        disturbed && throw(ArgumentError(
            "periodic initialization requires an active grid-connected operating point at start_time_s (detected $(disturb_reason))",
        ))
        clocks.incommensurate && throw(ArgumentError(
            "periodic initialization requires commensurate AC fundamental frequencies across all converter terminals",
        ))
        period_s > 0.0 || throw(ArgumentError(
            "periodic initialization override requires a positive AC fundamental or switching frequency",
        ))
        clocks.step_commensurate || throw(ArgumentError(
            "periodic initialization requires an integer number of fixed steps per fundamental period",
        ))
        periodic_capable || throw(ArgumentError(
            "periodic initialization solver is not available for $(typeof(target))",
        ))
        return ModelInitializationSelection(
            requested,
            PeriodicInitialization,
            true,
            f_fund,
            period_s,
            hw_grid,
            :user_override_periodic,
        )
    elseif requested === SteadyStateInitialization
        disturbed && throw(ArgumentError(
            "steady-state initialization requires an undisturbed active operating point at start_time_s (detected $(disturb_reason))",
        ))
        return ModelInitializationSelection(
            requested,
            SteadyStateInitialization,
            true,
            0.0,
            0.0,
            hw_grid,
            :user_override_steady_state,
        )
    else
        return ModelInitializationSelection(
            requested,
            TransientInitialization,
            true,
            f_fund,
            period_s,
            hw_grid,
            :user_override_transient,
        )
    end
end

"""Discover physical differential, algebraic, history, linear-propagator, delay-ring, switching, and hardware-scheduler roles."""
function discover_model_state_roles(target)
    if target isa GeneralCircuits.CircuitStudy && active_solver_backend() === nothing
        return target.analysis.state_roles
    elseif target isa GeneralCircuits.CircuitModel && active_solver_backend() === nothing
        return GeneralCircuits.analyze_circuit_equations(target).state_roles
    end
    backend = active_solver_backend()
    return backend === nothing ?
           _solver_unavailable_result(
               :discover_model_state_roles,
               :model_initialization,
           ) :
           discover_model_state_roles(backend, target)
end

function select_initialization_strategy(
    study::PowerQualityFACTS.AbstractPowerQualityFACTSStudy;
    strategy::Union{ModelInitializationStrategy,Symbol}=AutomaticInitialization,
    preserve_hardware_fixed_grid::Bool=true,
)
    requested = model_initialization_strategy(strategy)
    vsc = study isa PowerQualityFACTS.SwitchingDetailedUPQCStudy ?
        study.shunt_vsc_parameters : study.vsc_parameters
    f_fund = vsc.frequency_hz
    period_s = inv(f_fund)
    dist = study.disturbance
    immediate_disturbance = isfinite(dist.start_time_s) &&
        dist.start_time_s <= study.start_time_s + 16eps(Float64) * max(1.0, study.start_time_s)
    if requested === AutomaticInitialization
        if immediate_disturbance
            return ModelInitializationSelection(
                requested,
                TransientInitialization,
                false,
                f_fund,
                period_s,
                preserve_hardware_fixed_grid,
                :immediate_grid_disturbance_transient_start,
            )
        end
        return ModelInitializationSelection(
            requested,
            PeriodicInitialization,
            false,
            f_fund,
            period_s,
            preserve_hardware_fixed_grid,
            :switching_power_quality_periodic_operating_point,
        )
    end
    rationale = requested === PeriodicInitialization ? :user_requested_periodic :
                requested === SteadyStateInitialization ? :user_requested_steady_state :
                :user_requested_transient
    return ModelInitializationSelection(
        requested,
        requested,
        true,
        f_fund,
        period_s,
        preserve_hardware_fixed_grid,
        rationale,
    )
end

function discover_model_state_roles(study::PowerQualityFACTS.AbstractPowerQualityFACTSStudy)
    readiness = PowerQualityFACTS.power_quality_facts_readiness(study)
    vsc = study isa PowerQualityFACTS.SwitchingDetailedUPQCStudy ?
        study.shunt_vsc_parameters : study.vsc_parameters
    period_s = inv(vsc.frequency_hz)
    ctrl_ticks = max(1, round(Int, vsc.controller.control_period_s / vsc.timestep_s))
    diff_groups = NamedTuple{(:owner, :role, :dimension, :coordinate_basis, :symmetry, :timescale_s, :fast_mode, :circular_period),Tuple{Symbol,Symbol,Int,Symbol,Symbol,Float64,Bool,Float64}}[]
    push!(diff_groups, (
        owner=:dc_link_capacitor, role=:capacitor_voltage, dimension=1,
        coordinate_basis=:dc, symmetry=:none, timescale_s=10.0 * period_s,
        fast_mode=false, circular_period=0.0,
    ))
    n_ac = readiness.wire_form === SwitchDetailedVSC.FourWireForm ? 4 : 3
    push!(diff_groups, (
        owner=:converter_filter_inductors, role=:inductor_current, dimension=n_ac,
        coordinate_basis=:abc, symmetry=:three_phase, timescale_s=0.1 * period_s,
        fast_mode=true, circular_period=0.0,
    ))
    if study isa Union{PowerQualityFACTS.SwitchingDetailedDVRStudy,PowerQualityFACTS.SwitchingDetailedUPQCStudy}
        push!(diff_groups, (
            owner=:series_injection_transformer, role=:winding_flux, dimension=6,
            coordinate_basis=:abc, symmetry=:three_phase, timescale_s=0.5 * period_s,
            fast_mode=false, circular_period=0.0,
        ))
    end
    has_storage = (study isa PowerQualityFACTS.SwitchingDetailedESTATCOMStudy) ||
        (hasproperty(study, :storage) && study.storage !== nothing)
    if has_storage
        push!(diff_groups, (
            owner=:battery_storage_pack, role=:state_of_charge_and_dc_inductor, dimension=2,
            coordinate_basis=:dc, symmetry=:none, timescale_s=3600.0,
            fast_mode=false, circular_period=0.0,
        ))
    end
    n_diff = sum(g.dimension for g in diff_groups)
    n_nodes = study isa PowerQualityFACTS.SwitchingDetailedUPQCStudy ? 20 :
              study isa PowerQualityFACTS.SwitchingDetailedDVRStudy ? 17 :
              readiness.wire_form === SwitchDetailedVSC.FourWireForm ? 13 : 11
    diff_syms = Tuple(g.owner for g in diff_groups)
    inv_obj = DynamicStateInventory(;
        differential=diff_syms,
        algebraic=(:nodal_voltages, :valve_currents),
        discrete=(:valve_conduction, :gate_commands, :series_bypass),
        delayed_history=(:companion_histories, :controller_integrators),
        scheduler=(:digital_control_calendar, :pwm_carrier_calendar),
        random=(),
    )
    return ModelStateRoleDescriptor(
        inv_obj,
        diff_groups,
        [(owner=:nodal_network, role=:node_voltages, dimension=n_nodes)],
        [(owner=:companion_branches, kind=:trapezoidal_or_backward_euler, dimension=n_diff)],
        NamedTuple{(:owner, :kind, :stage_count, :group_count),Tuple{Symbol,Symbol,Int,Int}}[],
        NamedTuple{(:owner, :sample_count, :sample_period_s, :channels),Tuple{Symbol,Int,Float64,Int}}[],
        [(owner=:power_semiconductor_bridges, device_count=readiness.valve_count, subtick_capable=true)],
        [(owner=:digital_control_and_pwm, kind=:sampled_controller, period_ticks=ctrl_ticks)],
    )
end

"""Automatically or explicitly initialize a supported AIMORA model onto its steady-state, periodic, or transient initial condition."""
function initialize_model(
    target;
    strategy::Union{ModelInitializationStrategy,Symbol}=AutomaticInitialization,
    policy::Union{Nothing,ModelInitializationPolicy}=nothing,
    on_nonconvergence::Symbol=:throw,
    kwargs...,
)
    on_nonconvergence in (:throw, :diagnostic_report) || throw(ArgumentError(
        "on_nonconvergence must be :throw or :diagnostic_report",
    ))
    resolved_policy = if policy === nothing
        ModelInitializationPolicy(; strategy=strategy)
    elseif strategy === AutomaticInitialization || model_initialization_strategy(strategy) === policy.strategy
        policy
    else
        ModelInitializationPolicy(
            strategy=strategy,
            maximum_iterations=policy.maximum_iterations,
            absolute_state_tolerance=policy.absolute_state_tolerance,
            relative_state_tolerance=policy.relative_state_tolerance,
            first_step_scaled_discontinuity_tolerance=
                policy.first_step_scaled_discontinuity_tolerance,
            fast_slow_acceleration=policy.fast_slow_acceleration,
            linear_propagator_closure=policy.linear_propagator_closure,
            subtick_switching_resolution=policy.subtick_switching_resolution,
            adaptive_substepping=policy.adaptive_substepping,
            preserve_hardware_fixed_grid=policy.preserve_hardware_fixed_grid,
            fast_mode_decay_threshold=policy.fast_mode_decay_threshold,
        )
    end
    try
        # Validate strategy compatibility up front even in open-core mode:
        select_initialization_strategy(
            target;
            strategy=resolved_policy.strategy,
            preserve_hardware_fixed_grid=resolved_policy.preserve_hardware_fixed_grid,
        )
        backend = active_solver_backend()
        return backend === nothing ?
               _solver_unavailable_result(
                   :initialize_model,
                   :model_initialization,
               ) :
               initialize_model(backend, target, resolved_policy; kwargs...)
    catch err
        if on_nonconvergence === :diagnostic_report &&
           err isa GeneralCircuits.CircuitPeriodicInitializationError &&
           target isa GeneralCircuits.CircuitStudy
            fallback_sel = ModelInitializationSelection(
                model_initialization_strategy(resolved_policy.strategy),
                TransientInitialization,
                resolved_policy.strategy !== AutomaticInitialization,
                target.analysis.fundamental_frequency_hz,
                target.analysis.fundamental_period_s,
                target.analysis.preserve_hardware_fixed_grid,
                err.diagnostic_code,
            )
            return InitializedModelResult(nothing, fallback_sel, target.analysis.state_roles, err.report)
        end
        rethrow()
    end
end

function initialize_model(
    target,
    policy::ModelInitializationPolicy;
    on_nonconvergence::Symbol=:throw,
    kwargs...,
)
    return initialize_model(
        target;
        strategy=policy.strategy,
        policy=policy,
        on_nonconvergence=on_nonconvergence,
        kwargs...,
    )
end
