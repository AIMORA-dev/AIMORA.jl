function _cauer_stage_propagator(
    capacitance_j_per_k::AbstractVector{Float64},
    resistance_k_per_w::AbstractVector{Float64},
    step_s::Float64,
)
    n = length(capacitance_j_per_k)
    n == length(resistance_k_per_w) && n >= 1 || throw(DimensionMismatch(
        "Cauer thermal network requires matching positive capacitance and resistance stages",
    ))
    A = zeros(Float64, n, n)
    for i in 1:n
        g_down = inv(resistance_k_per_w[i])
        g_up = i > 1 ? inv(resistance_k_per_w[i - 1]) : 0.0
        A[i, i] = capacitance_j_per_k[i] + step_s * (g_up + g_down)
        if i < n
            A[i, i + 1] = -step_s * g_down
            A[i + 1, i] = -step_s * g_down
        end
    end
    rhs = zeros(Float64, n, n)
    for i in 1:n
        rhs[i, i] = capacitance_j_per_k[i]
    end
    return A \ rhs
end

function _statcom_periodic_clean_parameters(
    parameters::SwitchDetailedVSC.ExtendedVSCParameters,
    horizon_s::Float64,
)
    base = parameters.scenario
    clear_t = max(horizon_s, base.end_time_s) + 1.0
    clean_scenario = SwitchDetailedVSC.ExtendedVSCScenarioParameters(
        negative_sequence_voltage_ratio=base.negative_sequence_voltage_ratio,
        zero_sequence_voltage_ratio=base.zero_sequence_voltage_ratio,
        harmonic_orders=base.harmonic_orders,
        harmonic_voltage_ratios=base.harmonic_voltage_ratios,
        fault_start_s=clear_t + 0.1,
        fault_end_s=clear_t + 0.2,
        fault_voltage_factor=1.0,
        fault_kind=base.fault_kind,
        faulted_phases=base.faulted_phases,
        dc_sag_start_s=clear_t + 0.3,
        dc_sag_end_s=clear_t + 0.4,
        dc_sag_factor=1.0,
        block_time_s=clear_t + 0.5,
        restart_time_s=clear_t + 0.6,
        island_start_s=clear_t + 0.7,
        reconnect_time_s=clear_t + 0.8,
        end_time_s=clear_t + 1.0,
        provenance=base.provenance,
    )
    return SwitchDetailedVSC.ExtendedVSCParameters(
        controller=parameters.controller,
        filter=parameters.filter,
        wire_form=parameters.wire_form,
        protection=parameters.protection,
        scenario=clean_scenario,
        frequency_hz=parameters.frequency_hz,
        rated_power_va=parameters.rated_power_va,
        grid_line_line_rms_v=parameters.grid_line_line_rms_v,
        grid_source_resistance_ohm=parameters.grid_source_resistance_ohm,
        grid_load_resistance_ohm=parameters.grid_load_resistance_ohm,
        neutral_grounding_resistance_ohm=parameters.neutral_grounding_resistance_ohm,
        dc_source_voltage_v=parameters.dc_source_voltage_v,
        dc_source_resistance_ohm=parameters.dc_source_resistance_ohm,
        dc_link_capacitance_f=parameters.dc_link_capacitance_f,
        current_limit_a=parameters.current_limit_a,
        carrier_frequency_hz=parameters.carrier_frequency_hz,
        scheduler_tick_s=parameters.scheduler_tick_s,
        timestep_s=parameters.timestep_s,
        minimum_duty=parameters.minimum_duty,
        maximum_duty=parameters.maximum_duty,
        semiconductor_on_conductance_s=parameters.semiconductor_on_conductance_s,
        semiconductor_off_conductance_s=parameters.semiconductor_off_conductance_s,
        semiconductor_forward_voltage_v=parameters.semiconductor_forward_voltage_v,
        diode_on_conductance_s=parameters.diode_on_conductance_s,
        diode_forward_voltage_v=parameters.diode_forward_voltage_v,
        snubber_resistance_ohm=parameters.snubber_resistance_ohm,
        snubber_capacitance_f=parameters.snubber_capacitance_f,
        commutation_dead_time_s=parameters.commutation_dead_time_s,
        minimum_gate_pulse_width_s=parameters.minimum_gate_pulse_width_s,
    )
end

"""Closed-form fundamental-frequency passive operating-point seed for balanced
zero-grid-power three-wire series-L STATCOM studies.

Provides a clean initial operating point without substituting for the natural
switching-detailed period map or its periodic residual checks.
"""
function _statcom_periodic_passive_operating_point(study)
    study.plant_request.active_power_reference_w == 0.0 &&
        study.plant_request.reactive_power_reference_var == 0.0 ||
        return nothing
    return _statcom_periodic_general_operating_point(study)
end

function _statcom_periodic_general_operating_point(study)
    p = study.vsc_parameters
    scenario = p.scenario
    preparation = study.coupling_transformer
    specification = preparation.specification
    model = specification.model
    supported_model = model isa TransformerApparatus.LowFrequencyTransformerModel ||
        model isa TransformerApparatus.BCTRANTransformerModel
    supported_model &&
    p.controller.family === SwitchDetailedVSC.SynchronousPLLGridFollowing &&
    p.filter.family === SwitchDetailedVSC.SeriesLFilter &&
    p.wire_form === SwitchDetailedVSC.ThreeWireForm &&
    scenario.negative_sequence_voltage_ratio == 0.0 &&
    scenario.zero_sequence_voltage_ratio == 0.0 &&
    isempty(scenario.harmonic_orders) &&
    study.start_time_s < scenario.island_start_s &&
    specification.settings.initialization_frequency_hz == p.frequency_hz &&
    specification.connection.node_order ==
        [:converter_a, :converter_b, :converter_c, :grid_a, :grid_b, :grid_c] &&
    specification.connection.incidence == Matrix{Float64}(I, 6, 6) ||
        return nothing

    angular_frequency = 2pi * p.frequency_hz
    half_step_angle = angular_frequency * p.timestep_s / 2
    abs(half_step_angle) < pi / 2 || return nothing
    discrete_frequency = (2 / p.timestep_s) * tan(half_step_angle)
    source_peak = sqrt(2 / 3) * p.grid_line_line_rms_v
    source = ComplexF64[
        source_peak * cis(angular_frequency * study.start_time_s -
            (phase - 1) * 2pi / 3) for phase in 1:3
    ]
    source_at_start = _statcom_source_values(study, study.start_time_s)
    source_tolerance = 256eps(Float64) * max(source_peak, 1.0)
    maximum(abs, real.(source) .- source_at_start) <= source_tolerance ||
        return nothing
    p_ref = study.plant_request.active_power_reference_w
    q_ref = study.plant_request.reactive_power_reference_var
    bus = source .* (
        study.background_load_resistance_ohm /
        (study.source_resistance_ohm + study.background_load_resistance_ohm)
    )
    grid_injection = zeros(ComplexF64, 3)
    if p_ref != 0.0 || q_ref != 0.0
        g_src = inv(study.source_resistance_ohm)
        g_load = inv(study.background_load_resistance_ohm)
        s_per_phase_conj = ComplexF64(p_ref, -q_ref) / 3.0
        for _ in 1:16
            abs(bus[1]) > 1.0 || return nothing
            grid_injection = ComplexF64[
                2.0 * s_per_phase_conj / conj(bus[phase]) for phase in 1:3
            ]
            bus_next = (source .* g_src .+ grid_injection) ./ (g_src + g_load)
            maximum(abs, bus_next .- bus) <= 1.0e-13 * max(source_peak, 1.0) && (bus = bus_next; break)
            bus = bus_next
        end
        maximum(abs, grid_injection) <= 1.05 * p.current_limit_a || return nothing
    end
    matrices = model.matrices
    impedance = matrices.resistance_ohm .+
        im * discrete_frequency .* matrices.inductance_h
    admittance = impedance \ Matrix{ComplexF64}(I, 6, 6) .+
        matrices.conductance_s .+
        im * discrete_frequency .* matrices.capacitance_f
    converter = -(
        admittance[4:6, 1:3] \ (admittance[4:6, 4:6] * bus .+ grid_injection)
    )
    terminal_voltage = vcat(converter, bus)
    coil_current = impedance \ terminal_voltage
    terminal_current = admittance * terminal_voltage
    filter_impedance = p.filter.converter_resistance_ohm +
        im * discrete_frequency * p.filter.converter_inductance_h
    pole = converter .+ filter_impedance .* terminal_current[1:3]
    current_tolerance = 512eps(Float64) * max(
        p.current_limit_a, maximum(abs, terminal_current; init=0.0), 1.0,
    )
    maximum(abs, terminal_current[4:6] .+ grid_injection) <= current_tolerance &&
    maximum(abs, (source .- bus) ./ study.source_resistance_ohm .+ grid_injection .-
        bus ./ study.background_load_resistance_ohm) <= current_tolerance ||
        throw(ArgumentError("STATCOM passive operating-point KCL failed"))
    maximum(abs, pole) < 0.95 * p.dc_source_voltage_v / sqrt(3.0) ||
        return nothing

    physical_derivative(values) = real.(im * angular_frequency .* values)
    operating_preparation = TransformerApparatus.prepare_transformer_apparatus(
        specification;
        initialization_mode=TransformerApparatus.SinusoidalTransformerOperatingPoint,
        initial_time_s=study.start_time_s,
        initial_node_voltage_v=real.(terminal_voltage),
        initial_node_voltage_derivative_v_per_s=physical_derivative(terminal_voltage),
        initial_coil_current_a=real.(coil_current),
        initial_coil_current_derivative_a_per_s=physical_derivative(coil_current),
    )
    bus_angle = angle(bus[1])
    v_diff_phasor = pole .- bus
    # Converter current control operates in the PLL synchronous frame aligned with bus[1]
    id_phasor = -grid_injection[1] * cis(-bus_angle)
    vd_drop = v_diff_phasor[1] * cis(-bus_angle)
    kp_i = p.controller.current_proportional_gain_v_per_a
    ωL_ff = 2pi * p.frequency_hz * p.filter.converter_inductance_h
    # Feedforward + PI compensation in dq frame: v_ref_d = v_bus_d - ωL*i_q + kp*e_d + I_d, where i_meas = -grid_current or converter_current
    integral = if p_ref == 0.0 && q_ref == 0.0
        cl_val = SwitchDetailedVSC.clarke_transform(Tuple(real.(pole .- bus)))
        (cl_val.alpha, cl_val.beta)
    else
        (real(vd_drop) + ωL_ff * imag(id_phasor), imag(vd_drop) - ωL_ff * real(id_phasor))
    end
    return (
        preparation=operating_preparation,
        filter_current_a=Tuple(real.(terminal_current[1:3])),
        filter_voltage_drop_v=Tuple(real.(pole .- converter)),
        pole_voltage_v=Tuple(real.(pole)),
        current_integral_dq_v=integral,
    )
end

function _initialize_statcom_periodic_control_operating_point!(
    runtime;
    passive_operating_point=nothing,
)
    parameters = runtime.parameters
    control = runtime.control_state
    frequency_rad_per_s = 2pi * parameters.frequency_hz
    control_period_s = parameters.controller.control_period_s
    sequence = control.sequence
    sample_count = length(sequence.samples)
    period_s = inv(parameters.frequency_hz)
    isapprox(
        sample_count * control_period_s,
        period_s;
        atol=64eps(period_s),
        rtol=0.0,
    ) || throw(ArgumentError(
        "periodic STATCOM control operating point requires one exact source period in the sequence window",
    ))
    preparation = runtime.coupling_transformer.preparation
    terminal_count = length(preparation.initial_node_voltage_v)
    terminal_count == 6 || throw(DimensionMismatch(
        "periodic STATCOM control operating point requires six ordered transformer terminals",
    ))
    grid_voltage_phasor = TransformerApparatus._transformer_sinusoidal_phasor(
        @view(preparation.initial_node_voltage_v[4:6]),
        @view(preparation.initial_node_voltage_derivative_v_per_s[4:6]),
        frequency_rad_per_s,
    )
    for sample_index in 0:sample_count
        sample_time_s = -period_s + sample_index * control_period_s
        phase_voltage_v = Tuple(real.(
            grid_voltage_phasor .* cis(frequency_rad_per_s * sample_time_s),
        ))
        angle_rad = rem2pi(
            frequency_rad_per_s * sample_time_s,
            RoundNearest,
        )
        SwitchDetailedVSC.advance_vsc_sequence_extractor!(
            sequence,
            phase_voltage_v,
            angle_rad,
        )
    end
    control.angle_rad = 0.0
    control.frequency_rad_per_s = frequency_rad_per_s
    control.pll_integral_rad_per_s = 0.0
    control.pll_locked = true
    measurement = _extended_vsc_measurement(runtime, runtime.time_s)
    power = SwitchDetailedVSC.instantaneous_three_phase_power(
        measurement.phase_voltage_v,
        measurement.grid_current_a,
        control.angle_rad,
    )
    current_stationary = SwitchDetailedVSC.clarke_transform(
        measurement.grid_current_a,
    )
    control.filtered_active_power_w = power.active_w
    control.filtered_reactive_power_var = power.reactive_var
    control.previous_current_alpha_a = current_stationary.alpha
    control.previous_current_beta_a = current_stationary.beta
    control.applied_active_power_reference_w =
        runtime.plant_request.active_power_reference_w
    control.applied_reactive_power_reference_var =
        runtime.plant_request.reactive_power_reference_var
    if passive_operating_point !== nothing
        control.direct_current_integral_v =
            passive_operating_point.current_integral_dq_v[1]
        control.quadrature_current_integral_v =
            passive_operating_point.current_integral_dq_v[2]
    end
    pole_reference_abc_v = passive_operating_point === nothing ?
        Tuple(preparation.initial_node_voltage_v[index] for index in 1:3) :
        passive_operating_point.pole_voltage_v
    duties = SwitchDetailedVSC.extended_vsc_modulation_duties(
        pole_reference_abc_v,
        0.0,
        measurement.dc_link_voltage_v,
        parameters.wire_form;
        minimum_duty=parameters.minimum_duty,
        maximum_duty=parameters.maximum_duty,
    )
    pole_reference_v = (pole_reference_abc_v..., 0.0)
    control.held_duties = duties
    control.held_pole_voltage_reference_v = pole_reference_v
    runtime.held_measurement = measurement
    runtime.held_command = SwitchDetailedVSC.ExtendedVSCControlCommand(
        parameters.controller.family,
        parameters.wire_form,
        duties,
        pole_reference_v,
        (0.0, 0.0, 0.0),
        control.angle_rad,
        parameters.frequency_hz,
        power.active_w,
        power.reactive_var,
        hypot(sequence.positive_direct_sum_v, sequence.positive_quadrature_sum_v) /
            sequence.retained_sample_count,
        hypot(sequence.negative_direct_sum_v, sequence.negative_quadrature_sum_v) /
            sequence.retained_sample_count,
        hypot(sequence.zero_direct_sum_v, sequence.zero_quadrature_sum_v) /
            sequence.retained_sample_count,
        true,
        false,
        control.mode,
        control.request_disposition,
    )
    return runtime
end

function _statcom_build_clean_periodic_study(
    study::FACTSLCCSystems.SwitchingDetailedSTATCOMStudy,
    period_s::Float64,
)
    horizon_s = study.start_time_s + period_s
    clean_parameters = _statcom_periodic_clean_parameters(study.vsc_parameters, horizon_s + 1.0)
    clean_request = SwitchDetailedVSC.ExtendedVSCPlantRequest(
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
        FACTSLCCSystems.detailed_statcom_constituent_signatures(
            study.detailed_semiconductor,
            clean_parameters,
            study.coupling_transformer,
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
    return FACTSLCCSystems.SwitchingDetailedSTATCOMStudy(
        clean_spec;
        source_phase_peak_voltage_v=study.source_phase_peak_voltage_v,
        source_resistance_ohm=study.source_resistance_ohm,
        background_load_resistance_ohm=study.background_load_resistance_ohm,
        vsc_parameters=clean_parameters,
        plant_request=clean_request,
        coupling_transformer=study.coupling_transformer,
        detailed_semiconductor=study.detailed_semiconductor,
        start_time_s=study.start_time_s,
        stop_time_s=horizon_s,
    )
end

function _statcom_reset_transformer_energy_accounting!(xfmr)
    xst = xfmr.accepted_state
    matrices = TransformerApparatus._transformer_terminal_matrices(xfmr.preparation)
    xst.stored_magnetic_energy_j = 0.5 * dot(xst.coil_current_a, matrices.inductance_h * xst.coil_current_a)
    xst.stored_electric_energy_j = 0.5 * dot(xst.coil_voltage_v, matrices.capacitance_f * xst.coil_voltage_v)
    if hasproperty(xst, :stored_frequency_dependent_winding_energy_j)
        xst.stored_frequency_dependent_winding_energy_j = 0.0
    end
    xst.supplied_energy_j = 0.0
    if hasproperty(xst, :minimum_supplied_energy_j)
        xst.minimum_supplied_energy_j = 0.0
    end
    xst.winding_loss_energy_j = 0.0
    if hasproperty(xst, :frequency_dependent_winding_loss_energy_j)
        xst.frequency_dependent_winding_loss_energy_j = 0.0
    end
    xst.dielectric_loss_energy_j = 0.0
    xfmr.initial_stored_energy_j = TransformerApparatus._transformer_total_stored_energy(xst)
    xev = xfmr.event_state
    xev.event_energy_j = 0.0
    xev.external_fault_energy_j = 0.0
    xev.internal_fault_energy_j = 0.0
    xev.numerical_dissipation_energy_j = 0.0
    return xfmr
end

@inline _statcom_shift_time(t::Float64, period_s::Float64) = isfinite(t) ? t - period_s : t

@inline function _statcom_canonical_past_time(t::Float64, boundary_s::Float64, horizon_s::Float64)
    return isfinite(t) && (boundary_s - t) > horizon_s ? boundary_s - horizon_s : t
end

function _statcom_normalize_periodic_integrator!(integrator::STATCOMIntegrator, period_s::Float64)
    rt = integrator.runtime
    ticks = round(Int, period_s / integrator.scheduler.tick_s)
    rt.time_s -= period_s
    rt.control_state.angle_rad = mod(rt.control_state.angle_rad, 2pi)
    rt.control_state.sample_count = 0
    rt.control_state.saturation_count = 0
    rt.control_state.pll_loss_count = 0
    rt.control_state.refusal_count = 0
    SwitchDetailedVSC._synchronize_vsc_sequence_sums!(rt.control_state.sequence)
    hm = rt.held_measurement
    rt.held_measurement = typeof(hm)(
        hm.phase_voltage_v, hm.converter_current_a, hm.grid_current_a, hm.filter_voltage_v,
        hm.neutral_current_a, hm.dc_link_voltage_v, hm.time_s - period_s,
    )
    hc = rt.held_command
    rt.held_command = typeof(hc)(
        hc.controller_family, hc.wire_form, hc.duties, hc.pole_voltage_reference_v,
        hc.phase_current_reference_a, mod(hc.angle_rad, 2pi), hc.frequency_hz,
        hc.active_power_w, hc.reactive_power_var, hc.positive_sequence_voltage_v,
        hc.negative_sequence_voltage_v, hc.zero_sequence_voltage_v,
        hc.sequence_extractor_settled, hc.limited, hc.mode, hc.request_disposition,
    )
    ph = max(period_s, rt.parameters.protection.trip_delay_s, rt.parameters.protection.restart_delay_s)
    rt.protection.violation_start_s = _statcom_canonical_past_time(
        _statcom_shift_time(rt.protection.violation_start_s, period_s), rt.time_s, ph,
    )
    rt.protection.healthy_start_s = _statcom_canonical_past_time(
        _statcom_shift_time(rt.protection.healthy_start_s, period_s), rt.time_s, ph,
    )
    rt.protection.trip_count = 0
    rt.protection.restart_count = 0
    rt.external_energy_j = 0.0
    rt.dissipated_energy_j = 0.0
    rt.linear_companion_energy_residual_j = 0.0
    rt.last_kcl_residual_a = 0.0
    rt.maximum_relative_charge_residual = 0.0
    rt.maximum_relative_flux_residual = 0.0
    rt.dispatch_count = 0
    rt.measurement_count = 0
    empty!(rt.boundary_occurrences)
    empty!(rt.events)
    for valve in _statcom_devices(rt)
        driver = valve.gate_driver
        if driver !== nothing
            dh = max(period_s, driver.turn_on_delay_s, driver.turn_off_delay_s,
                driver.dead_time_s, driver.minimum_pulse_width_s)
            driver.pending_transition_time_s = _statcom_shift_time(driver.pending_transition_time_s, period_s)
            driver.last_command_time_s = _statcom_canonical_past_time(
                _statcom_shift_time(driver.last_command_time_s, period_s), rt.time_s, dh,
            )
            driver.last_turn_on_time_s = _statcom_canonical_past_time(
                _statcom_shift_time(driver.last_turn_on_time_s, period_s), rt.time_s, dh,
            )
            driver.last_turn_off_time_s = _statcom_canonical_past_time(
                _statcom_shift_time(driver.last_turn_off_time_s, period_s), rt.time_s, dh,
            )
            driver.command_count = 0
            driver.transition_count = 0
            driver.filtered_pulse_count = 0
        end
        valve.last_evaluation_time_s = rt.time_s
        valve.last_transition_time_s = _statcom_canonical_past_time(
            _statcom_shift_time(valve.last_transition_time_s, period_s), rt.time_s, period_s,
        )
        valve.semiconductor_dissipated_energy_j = 0.0
        valve.topology_transition_count = 0
        valve.snubber === nothing || (valve.snubber.dissipated_energy_j = 0.0)
        fid = something(valve.extended_fidelity)
        fid.candidate_time_s = _statcom_shift_time(fid.candidate_time_s, period_s)
        fid.candidate_prepared = false
        fid.pending_event_current_a = 0.0
        fid.pending_event_blocking_voltage_v = 0.0
        fid.companion_energy_residual_j = 0.0
        fid.accepted_topology_transition_count = 0
        if fid.recovered_charge !== nothing
            rc = fid.recovered_charge
            rc.recovery_start_time_s = _statcom_canonical_past_time(
                _statcom_shift_time(rc.recovery_start_time_s, period_s),
                rt.time_s,
                period_s,
            )
            rc.last_recovery_zero_time_s = _statcom_canonical_past_time(
                _statcom_shift_time(rc.last_recovery_zero_time_s, period_s),
                rt.time_s,
                period_s,
            )
            rc.cumulative_recovered_charge_c = 0.0
            rc.recovery_zero_event_count = 0
            if rc.stored_charge_c > 0.0
                fid.candidate_recovery_charge_c = rc.stored_charge_c
                rc.episode = rc.recovery_active ?
                    Nonlinear._power_semiconductor_recovery_episode(:active, rc.recovery_start_time_s, rt.time_s) :
                    nothing
            else
                fid.candidate_recovery_charge_c = 0.0
                rc.episode = nothing
            end
        end
        if fid.turn_off_tail !== nothing
            fid.turn_off_tail.turn_off_time_s = _statcom_canonical_past_time(
                _statcom_shift_time(fid.turn_off_tail.turn_off_time_s, period_s),
                rt.time_s,
                period_s,
            )
            fid.turn_off_tail.last_cutoff_time_s = _statcom_canonical_past_time(
                _statcom_shift_time(fid.turn_off_tail.last_cutoff_time_s, period_s),
                rt.time_s,
                period_s,
            )
            fid.turn_off_tail.cutoff_event_count = 0
        end
        if fid.switching_energy !== nothing
            fid.switching_energy.cumulative_turn_on_energy_j = 0.0
            fid.switching_energy.cumulative_turn_off_energy_j = 0.0
            fid.switching_energy.cumulative_reverse_recovery_energy_j = 0.0
            fid.switching_energy.last_event_transition_count = 0
            fid.switching_energy.last_reverse_recovery_start_time_s = _statcom_canonical_past_time(
                _statcom_shift_time(fid.switching_energy.last_reverse_recovery_start_time_s, period_s),
                rt.time_s,
                period_s,
            )
        end
        fid.thermal.cumulative_input_energy_j = 0.0
        fid.thermal.cumulative_ambient_energy_j = 0.0
    end
    for leg in rt.bridge_legs
        leg.last_command_time_s = _statcom_canonical_past_time(
            _statcom_shift_time(leg.last_command_time_s, period_s),
            rt.time_s,
            max(period_s, leg.commutation_dead_time_s),
        )
        leg.command_count = 0
        leg.shoot_through_rejection_count = 0
        leg.block_count = 0
        leg.restart_count = 0
    end
    rt.bridge_topology.transition_count = 0
    rt.bridge_topology.refusal_count = 0
    rt.bridge_topology.dissipated_energy_j = 0.0
    xst = rt.coupling_transformer.accepted_state
    xst.accepted_time_s = rt.time_s
    xst.accepted_step_count = 0
    rt.coupling_transformer.prepared = false
    rt.coupling_transformer.prepared_from_step = 0
    _statcom_reset_transformer_energy_accounting!(rt.coupling_transformer)
    rt.next_boundary_index = 1
    rt.next_command_index = 1
    for task in integrator.scheduler.tasks
        if task isa ExactSampledTask
            task.next_tick -= ticks
            task.last_execution_tick = task.last_execution_tick == typemin(Int) ?
                typemin(Int) : task.last_execution_tick - ticks
            task.execution_count = 0
        elseif task isa ExactSampledControlTask
            task.next_tick -= ticks
            task.last_sample_tick = task.last_sample_tick == typemin(Int) ?
                typemin(Int) : task.last_sample_tick - ticks
            task.last_write_tick = task.last_write_tick == typemin(Int) ?
                typemin(Int) : task.last_write_tick - ticks
            task.sample_count = 0
            task.write_count = 0
            task.held_output = rt.held_command
            for i in eachindex(task.pending)
                p = task.pending[i]
                pv = p.value
                pv2 = typeof(pv)(
                    pv.controller_family, pv.wire_form, pv.duties, pv.pole_voltage_reference_v,
                    pv.phase_current_reference_a, mod(pv.angle_rad, 2pi), pv.frequency_hz,
                    pv.active_power_w, pv.reactive_power_var, pv.positive_sequence_voltage_v,
                    pv.negative_sequence_voltage_v, pv.zero_sequence_voltage_v,
                    pv.sequence_extractor_settled, pv.limited, pv.mode, pv.request_disposition,
                )
                task.pending[i] = hasproperty(p, :sample_index) ?
                    typeof(p)(p.release_tick - ticks, p.sample_tick - ticks, p.sample_index, pv2) :
                    typeof(p)(p.release_tick - ticks, p.sample_tick - ticks, pv2)
            end
        elseif task isa ExactPWMTask
            task.next_carrier_tick -= ticks
            task.next_edge_tick = task.next_edge_tick == typemax(Int) ?
                typemax(Int) : task.next_edge_tick - ticks
            task.last_edge_tick = task.last_edge_tick == typemin(Int) ?
                typemin(Int) : task.last_edge_tick - ticks
            task.cycle_count = 0
            task.edge_count = 0
            empty!(task.occurrences)
        end
    end
    empty!(integrator.scheduler.occurrences)
    for leg in eachindex(rt.subtick_pwm_fall_time_s)
        rt.subtick_pwm_fall_time_s[leg] = _statcom_shift_time(rt.subtick_pwm_fall_time_s[leg], period_s)
    end
    integrator.controller_task.held_output = rt.held_command
    integrator.transaction = TimestepTransaction(rt)
    rt.network.transaction = TimestepTransaction(rt.network.accepted_state)
    nn_mod = parentmodule(typeof(rt.network))
    isdefined(nn_mod, :_invalidate_system_scratch!) &&
        nn_mod._invalidate_system_scratch!(rt.network)
    rt.network.solve_count = 0
    integrator.accepted_step_index = 0
    integrator.completed = false
    integrator.failed = false
    integrator.last_failure = nothing
    return integrator
end

@inline _statcom_pack_rel_age(bt::Float64, ts::Float64) = isfinite(ts) ? bt - ts : -1.0
@inline _statcom_unpack_rel_age(bt::Float64, packed_age::Float64, fallback::Float64) =
    packed_age >= 0.0 ? bt - packed_age : fallback

function _statcom_pack_elec_ctrl_vector(integrator::STATCOMIntegrator)
    rt = integrator.runtime
    bt = rt.time_s
    lin = _statcom_linear_system(rt)
    cs = rt.control_state
    x = Float64[]
    append!(x, lin.v)
    push!(x, rt.dc_link_capacitor.i_prev, rt.dc_link_capacitor.v_prev, rt.dc_link_capacitor.i_last)
    for b in rt.filter_branches
        push!(x, b.i_prev, b.v_prev, b.i_last)
    end
    tstate = rt.coupling_transformer.accepted_state
    append!(x, tstate.coil_current_a)
    append!(x, tstate.capacitor_current_a)
    append!(x, tstate.coil_voltage_v)
    append!(x, tstate.winding_loss_state)
    append!(x, tstate.winding_loss_voltage_v)
    append!(x, tstate.terminal_voltage_v)
    append!(x, tstate.terminal_current_a)
    append!(x, rt.coupling_transformer.event_state.previous_network_voltage_v)
    append!(x, rt.bridge_topology.last_terminal_voltage_v)
    append!(x, rt.bridge_topology.last_terminal_current_a)
    for leg in rt.bridge_legs
        push!(
            x,
            leg.last_dc_positive_voltage_v,
            leg.last_ac_terminal_voltage_v,
            leg.last_dc_negative_voltage_v,
            _statcom_pack_rel_age(bt, leg.last_command_time_s),
        )
    end
    for valve in _statcom_devices(rt)
        push!(
            x,
            valve.last_conductance,
            valve.last_history_current_a,
            valve.last_voltage,
            valve.last_forward_current_a,
            valve.last_reverse_diode_current_a,
            valve.last_semiconductor_loss_w,
            valve.previous_semiconductor_loss_w,
            _statcom_pack_rel_age(bt, valve.last_transition_time_s),
        )
        drv = valve.gate_driver
        if drv !== nothing
            push!(
                x,
                _statcom_pack_rel_age(bt, drv.last_command_time_s),
                _statcom_pack_rel_age(bt, drv.last_turn_on_time_s),
                _statcom_pack_rel_age(bt, drv.last_turn_off_time_s),
            )
        end
        sn = valve.snubber
        fid = something(valve.extended_fidelity)
        jc = fid.junction_charge
        push!(
            x,
            sn.capacitor_voltage_v,
            sn.previous_current_a,
            sn.last_current_a,
            sn.last_branch_voltage_v,
            sn.last_resistor_loss_w,
        )
        push!(
            x,
            jc.previous_voltage_v,
            jc.previous_charge_c,
            jc.last_charge_c,
            jc.last_capacitance_f,
            jc.last_displacement_current_a,
        )
        push!(x, fid.previous_terminal_voltage_v, fid.previous_terminal_current_a)
        if fid.switching_energy !== nothing
            push!(x, fid.switching_energy.last_event_energy_j)
        end
        rc = fid.recovered_charge
        if rc !== nothing
            push!(
                x,
                rc.stored_charge_c,
                rc.previous_stored_charge_c,
                rc.last_recovery_current_a,
                rc.peak_reverse_current_a,
                rc.last_recovery_duration_s,
                _statcom_pack_rel_age(bt, rc.recovery_start_time_s),
                _statcom_pack_rel_age(bt, rc.last_recovery_zero_time_s),
            )
        end
        tl = fid.turn_off_tail
        if tl !== nothing
            push!(x, tl.current_a, tl.initial_current_a)
        end
    end
    ang_err = atan(sin(cs.angle_rad), cos(cs.angle_rad))
    push!(
        x,
        ang_err,
        cs.frequency_rad_per_s,
        cs.pll_integral_rad_per_s,
        cs.direct_current_integral_v,
        cs.quadrature_current_integral_v,
        cs.zero_current_integral_v,
        cs.direct_voltage_integral_a,
        cs.quadrature_voltage_integral_a,
        cs.filtered_active_power_w,
        cs.filtered_reactive_power_var,
        cs.previous_current_alpha_a,
        cs.previous_current_beta_a,
    )
    append!(x, collect(cs.held_duties))
    append!(x, collect(cs.held_pole_voltage_reference_v))
    for grp in (cs.resonant_alpha, cs.resonant_beta, cs.resonant_zero)
        for r in grp
            push!(x, r.derivative_state, r.integral_state)
        end
    end
    hm = rt.held_measurement
    hc = rt.held_command
    append!(x, collect(hm.phase_voltage_v))
    append!(x, collect(hm.converter_current_a))
    append!(x, collect(hm.grid_current_a))
    append!(x, collect(hm.filter_voltage_v))
    push!(x, hm.neutral_current_a, hm.dc_link_voltage_v)
    append!(x, collect(hc.phase_current_reference_a))
    hc_ang = atan(sin(hc.angle_rad), cos(hc.angle_rad))
    push!(
        x,
        hc_ang,
        hc.frequency_hz,
        hc.active_power_w,
        hc.reactive_power_var,
        hc.positive_sequence_voltage_v,
        hc.negative_sequence_voltage_v,
        hc.zero_sequence_voltage_v,
    )
    for task in integrator.pwm_tasks
        push!(x, task.last_requested_duty, task.last_quantized_duty)
    end
    return x
end

function _statcom_elec_ctrl_angle_And_slow_indices(integrator::STATCOMIntegrator)
    rt = integrator.runtime
    lin = _statcom_linear_system(rt)
    cs = rt.control_state
    nv = length(lin.v)
    slow_indices = Int[]
    # dc_link_capacitor.v_prev
    push!(slow_indices, nv + 2)
    # filter_branches i_prev & i_last
    base_flt = nv + 3
    for k in 1:length(rt.filter_branches)
        push!(slow_indices, base_flt + 3 * (k - 1) + 1, base_flt + 3 * (k - 1) + 3)
    end
    tstate = rt.coupling_transformer.accepted_state
    base_xfmr = base_flt + 3 * length(rt.filter_branches)
    # coil_current_a
    append!(slow_indices, (base_xfmr + 1):(base_xfmr + length(tstate.coil_current_a)))
    idx = nv + 3 + 3 * length(rt.filter_branches)
    for vec in (
        tstate.coil_current_a,
        tstate.capacitor_current_a,
        tstate.coil_voltage_v,
        tstate.winding_loss_state,
        tstate.winding_loss_voltage_v,
        tstate.terminal_voltage_v,
        tstate.terminal_current_a,
        rt.coupling_transformer.event_state.previous_network_voltage_v,
        rt.bridge_topology.last_terminal_voltage_v,
        rt.bridge_topology.last_terminal_current_a,
    )
        idx += length(vec)
    end
    idx += 4 * length(rt.bridge_legs)
    for valve in _statcom_devices(rt)
        idx += 8
        valve.gate_driver === nothing || (idx += 3)
        idx += 5 + 5 + 2
        fid = something(valve.extended_fidelity)
        fid.switching_energy === nothing || (idx += 1)
        fid.recovered_charge === nothing || (idx += 7)
        fid.turn_off_tail === nothing || (idx += 2)
    end
    cs_ang_idx = idx + 1
    # cs angle, freq, pll_int, Id_int, Iq_int
    append!(slow_indices, (idx + 1):(idx + 5))
    idx += 12 + 8
    for grp in (cs.resonant_alpha, cs.resonant_beta, cs.resonant_zero)
        idx += 2 * length(grp)
    end
    idx += 14 + 3
    hc_ang_idx = idx + 1
    return (cs_ang_idx, hc_ang_idx), slow_indices
end

function _statcom_unpack_elec_ctrl_vector!(integrator::STATCOMIntegrator, x::Vector{Float64})
    rt = integrator.runtime
    bt = rt.time_s
    lin = _statcom_linear_system(rt)
    cs = rt.control_state
    idx = 1
    nv = length(lin.v)
    lin.v .= @view x[idx:(idx + nv - 1)]; idx += nv
    rt.dc_link_capacitor.i_prev = x[idx]
    rt.dc_link_capacitor.v_prev = x[idx + 1]
    rt.dc_link_capacitor.i_last = x[idx + 2]
    idx += 3
    for b in rt.filter_branches
        b.i_prev = x[idx]; b.v_prev = x[idx + 1]; b.i_last = x[idx + 2]
        idx += 3
    end
    tstate = rt.coupling_transformer.accepted_state
    for vec in (
        tstate.coil_current_a,
        tstate.capacitor_current_a,
        tstate.coil_voltage_v,
        tstate.winding_loss_state,
        tstate.winding_loss_voltage_v,
        tstate.terminal_voltage_v,
        tstate.terminal_current_a,
        rt.coupling_transformer.event_state.previous_network_voltage_v,
        rt.bridge_topology.last_terminal_voltage_v,
        rt.bridge_topology.last_terminal_current_a,
    )
        n = length(vec)
        vec .= @view x[idx:(idx + n - 1)]; idx += n
    end
    _statcom_reset_transformer_energy_accounting!(rt.coupling_transformer)
    for leg in rt.bridge_legs
        leg.last_dc_positive_voltage_v = x[idx]
        leg.last_ac_terminal_voltage_v = x[idx + 1]
        leg.last_dc_negative_voltage_v = x[idx + 2]
        leg.last_command_time_s = _statcom_unpack_rel_age(bt, x[idx + 3], leg.last_command_time_s)
        idx += 4
    end
    for valve in _statcom_devices(rt)
        valve.last_conductance = max(0.0, x[idx])
        valve.last_history_current_a = x[idx + 1]
        valve.last_voltage = x[idx + 2]
        valve.last_forward_current_a = max(0.0, x[idx + 3])
        valve.last_reverse_diode_current_a = max(0.0, x[idx + 4])
        valve.last_semiconductor_loss_w = max(0.0, x[idx + 5])
        valve.previous_semiconductor_loss_w = max(0.0, x[idx + 6])
        valve.last_transition_time_s = _statcom_unpack_rel_age(bt, x[idx + 7], valve.last_transition_time_s)
        idx += 8
        drv = valve.gate_driver
        if drv !== nothing
            drv.last_command_time_s = _statcom_unpack_rel_age(bt, x[idx], drv.last_command_time_s)
            drv.last_turn_on_time_s = _statcom_unpack_rel_age(bt, x[idx + 1], drv.last_turn_on_time_s)
            drv.last_turn_off_time_s = _statcom_unpack_rel_age(bt, x[idx + 2], drv.last_turn_off_time_s)
            idx += 3
        end
        sn = valve.snubber
        fid = something(valve.extended_fidelity)
        jc = fid.junction_charge
        sn.capacitor_voltage_v = x[idx]
        sn.previous_current_a = x[idx + 1]
        sn.last_current_a = x[idx + 2]
        sn.last_branch_voltage_v = x[idx + 3]
        sn.last_resistor_loss_w = max(0.0, x[idx + 4])
        idx += 5
        jc.previous_voltage_v = x[idx]
        jc.previous_charge_c = x[idx + 1]
        jc.last_charge_c = x[idx + 2]
        jc.last_capacitance_f = max(0.0, x[idx + 3])
        jc.last_displacement_current_a = x[idx + 4]
        idx += 5
        fid.previous_terminal_voltage_v = x[idx]
        fid.previous_terminal_current_a = x[idx + 1]
        idx += 2
        if fid.switching_energy !== nothing
            fid.switching_energy.last_event_energy_j = max(0.0, x[idx])
            idx += 1
        end
        rc = fid.recovered_charge
        if rc !== nothing
            rc.stored_charge_c = max(0.0, x[idx])
            rc.previous_stored_charge_c = max(0.0, x[idx + 1])
            rc.last_recovery_current_a = min(0.0, x[idx + 2])
            rc.peak_reverse_current_a = min(0.0, x[idx + 3])
            rc.last_recovery_duration_s = max(0.0, x[idx + 4])
            rc.recovery_start_time_s = _statcom_unpack_rel_age(bt, x[idx + 5], rc.recovery_start_time_s)
            rc.last_recovery_zero_time_s = _statcom_unpack_rel_age(bt, x[idx + 6], rc.last_recovery_zero_time_s)
            idx += 7
        end
        tl = fid.turn_off_tail
        if tl !== nothing
            tl.current_a = max(0.0, x[idx])
            tl.initial_current_a = max(0.0, x[idx + 1])
            if tl.active && tl.initial_current_a > tl.cutoff_current_a && tl.current_a > 0.0
                dur = max(0.0, -tl.decay_time_s * log(clamp(tl.current_a / tl.initial_current_a, 1.0e-30, 1.0)))
                tl.last_duration_s = dur
                tl.turn_off_time_s = rt.time_s - dur
            end
            idx += 2
        end
    end
    cs.angle_rad = mod(x[idx], 2pi); idx += 1
    cs.frequency_rad_per_s = x[idx]; idx += 1
    cs.pll_integral_rad_per_s = x[idx]; idx += 1
    cs.direct_current_integral_v = x[idx]; idx += 1
    cs.quadrature_current_integral_v = x[idx]; idx += 1
    cs.zero_current_integral_v = x[idx]; idx += 1
    cs.direct_voltage_integral_a = x[idx]; idx += 1
    cs.quadrature_voltage_integral_a = x[idx]; idx += 1
    cs.filtered_active_power_w = x[idx]; idx += 1
    cs.filtered_reactive_power_var = x[idx]; idx += 1
    cs.previous_current_alpha_a = x[idx]; idx += 1
    cs.previous_current_beta_a = x[idx]; idx += 1
    hd = ntuple(i -> clamp(x[idx + i - 1], 0.0, 1.0), 4); idx += 4
    hp = ntuple(i -> x[idx + i - 1], 4); idx += 4
    cs.held_duties = hd
    cs.held_pole_voltage_reference_v = hp
    for grp in (cs.resonant_alpha, cs.resonant_beta, cs.resonant_zero)
        for r in grp
            r.derivative_state = x[idx]
            r.integral_state = x[idx + 1]
            idx += 2
        end
    end
    hm = rt.held_measurement
    hm_pv = (x[idx], x[idx + 1], x[idx + 2]); idx += 3
    hm_cc = (x[idx], x[idx + 1], x[idx + 2]); idx += 3
    hm_gc = (x[idx], x[idx + 1], x[idx + 2]); idx += 3
    hm_fv = (x[idx], x[idx + 1], x[idx + 2]); idx += 3
    hm_nc = x[idx]; hm_vdc = max(1.0, x[idx + 1]); idx += 2
    hm_time = rt.time_s - rt.parameters.controller.control_period_s
    rt.held_measurement = typeof(hm)(hm_pv, hm_cc, hm_gc, hm_fv, hm_nc, hm_vdc, hm_time)

    cmd = rt.held_command
    cmd_iref = (x[idx], x[idx + 1], x[idx + 2]); idx += 3
    cmd_ang = mod(x[idx], 2pi)
    cmd_freq = x[idx + 1]
    cmd_p = x[idx + 2]
    cmd_q = x[idx + 3]
    cmd_vp = max(0.0, x[idx + 4])
    cmd_vn = max(0.0, x[idx + 5])
    cmd_vz = max(0.0, x[idx + 6])
    idx += 7
    new_cmd = typeof(cmd)(
        cmd.controller_family, cmd.wire_form, hd, hp,
        cmd_iref, cmd_ang, cmd_freq,
        cmd_p, cmd_q, cmd_vp, cmd_vn, cmd_vz,
        cmd.sequence_extractor_settled, cmd.limited, cmd.mode, cmd.request_disposition,
    )
    rt.held_command = new_cmd
    integrator.controller_task.held_output = new_cmd
    for task in integrator.pwm_tasks
        d_req = clamp(x[idx], 0.0, 1.0)
        d_q = clamp(x[idx + 1], 0.0, 1.0)
        task.last_requested_duty = d_req
        task.last_quantized_duty = rt.subtick_pwm_enabled ? d_req :
            round(Int, d_q * task.carrier_period_ticks) / task.carrier_period_ticks
        idx += 2
    end
    idx == length(x) + 1 || throw(DimensionMismatch(
        "STATCOM periodic state unpack consumed $(idx - 1) of $(length(x)) elements",
    ))
    return integrator
end

function _statcom_pin_periodic_pi_integrals!(
    integrator::STATCOMIntegrator,
    target_direct_v::Float64,
    target_quadrature_v::Float64,
)
    rt = integrator.runtime
    cs = rt.control_state
    p = rt.parameters
    dId = target_direct_v - cs.direct_current_integral_v
    dIq = target_quadrature_v - cs.quadrature_current_integral_v
    cs.direct_current_integral_v = target_direct_v
    cs.quadrature_current_integral_v = target_quadrature_v
    if abs(dId) > 0.0 || abs(dIq) > 0.0
        hm = rt.held_measurement
        hc = rt.held_command
        dv_abc = SwitchDetailedVSC.inverse_clarke_transform(
            SwitchDetailedVSC.inverse_park_transform(
                SwitchDetailedVSC.SynchronousReferenceFrame(dId, dIq, 0.0),
                hc.angle_rad,
            ),
        )
        new_vref3 = (
            hc.pole_voltage_reference_v[1] + dv_abc[1],
            hc.pole_voltage_reference_v[2] + dv_abc[2],
            hc.pole_voltage_reference_v[3] + dv_abc[3],
        )
        new_duties = SwitchDetailedVSC.extended_vsc_modulation_duties(
            new_vref3,
            0.0,
            hm.dc_link_voltage_v,
            p.wire_form;
            minimum_duty=p.minimum_duty,
            maximum_duty=p.maximum_duty,
        )
        new_vref4 = (new_vref3..., 0.0)
        cs.held_pole_voltage_reference_v = new_vref4
        cs.held_duties = new_duties
        new_cmd = typeof(hc)(
            hc.controller_family, hc.wire_form, new_duties, new_vref4,
            hc.phase_current_reference_a, hc.angle_rad, hc.frequency_hz,
            hc.active_power_w, hc.reactive_power_var, hc.positive_sequence_voltage_v,
            hc.negative_sequence_voltage_v, hc.zero_sequence_voltage_v,
            hc.sequence_extractor_settled, hc.limited, hc.mode, hc.request_disposition,
        )
        rt.held_command = new_cmd
        integrator.controller_task.held_output = new_cmd
    end
    return integrator
end

function _statcom_pack_sequence_vec(sequence)
    n = length(sequence.samples)
    v = Vector{Float64}(undef, 6 * n)
    k = 1
    for s in sequence.samples
        v[k] = s.positive_direct_v
        v[k + 1] = s.positive_quadrature_v
        v[k + 2] = s.negative_direct_v
        v[k + 3] = s.negative_quadrature_v
        v[k + 4] = s.zero_direct_v
        v[k + 5] = s.zero_quadrature_v
        k += 6
    end
    return v
end

function _statcom_unpack_sequence_vec!(sequence, v::Vector{Float64})
    S = eltype(sequence.samples)
    n = length(sequence.samples)
    k = 1
    for i in 1:n
        sequence.samples[i] = S(v[k], v[k + 1], v[k + 2], v[k + 3], v[k + 4], v[k + 5])
        k += 6
    end
    SwitchDetailedVSC._synchronize_vsc_sequence_sums!(sequence)
    return sequence
end

function _statcom_thermal_groups(runtime::STATCOMRuntime)
    devices = _statcom_devices(runtime)
    params = Tuple{Vector{Float64},Vector{Float64}}[]
    group_of_device = Vector{Int}(undef, length(devices))
    for (idx, valve) in enumerate(devices)
        thermal = valve.extended_fidelity.thermal
        key = (copy(thermal.capacitance_j_per_k), copy(thermal.resistance_k_per_w))
        existing = findfirst(p -> p == key, params)
        if existing === nothing
            push!(params, key)
            group_of_device[idx] = length(params)
        else
            group_of_device[idx] = existing
        end
    end
    return params, group_of_device
end

function _statcom_pack_thermal(runtime::STATCOMRuntime)
    return [copy(v.extended_fidelity.thermal.node_temperature_k) for v in _statcom_devices(runtime)]
end

function _statcom_unpack_thermal!(runtime::STATCOMRuntime, temps::Vector{Vector{Float64}})
    for (valve, tvec) in zip(_statcom_devices(runtime), temps)
        thermal = valve.extended_fidelity.thermal
        copyto!(thermal.node_temperature_k, tvec)
        thermal.last_stored_energy_j = Nonlinear.power_semiconductor_thermal_stored_energy(thermal)
        thermal.last_ambient_heat_flow_w =
            (thermal.node_temperature_k[end] - thermal.ambient_temperature_k) /
            thermal.resistance_k_per_w[end]
    end
    return runtime
end

function _statcom_flatten_thermal(T::Vector{Vector{Float64}})
    v = Float64[]
    for tv in T
        append!(v, tv)
    end
    return v
end

function _statcom_unflatten_thermal(v::AbstractVector{Float64}, template_T::Vector{Vector{Float64}})
    out = Vector{Vector{Float64}}(undef, length(template_T))
    k = 1
    for i in eachindex(template_T)
        n = length(template_T[i])
        out[i] = collect(v[k:(k + n - 1)])
        k += n
    end
    return out
end

function _statcom_cauer_exact_closure(
    T0::Vector{Vector{Float64}},
    T1::Vector{Vector{Float64}},
    propagators::Vector{Matrix{Float64}},
    group_of_device::Vector{Int},
)
    solvers = [Matrix{Float64}(I, size(P, 1), size(P, 1)) - P for P in propagators]
    T_star = Vector{Vector{Float64}}(undef, length(T0))
    for i in eachindex(T0)
        g = group_of_device[i]
        T_star[i] = T0[i] .+ (solvers[g] \ (T1[i] .- T0[i]))
    end
    return T_star
end

function _statcom_slow_mode_residual(
    cand::STATCOMIntegrator,
    out::STATCOMIntegrator,
    T_flat_cur::Vector{Float64},
    T_flat_target::Vector{Float64},
)
    cs0, cs1 = cand.runtime.control_state, out.runtime.control_state
    dVdc = (out.runtime.dc_link_capacitor.v_prev - cand.runtime.dc_link_capacitor.v_prev) / 10.0
    dAng = atan(sin(cs1.angle_rad - cs0.angle_rad), cos(cs1.angle_rad - cs0.angle_rad)) / 0.01
    dFreq = (cs1.frequency_rad_per_s - cs0.frequency_rad_per_s) / 1.0
    dPll = (cs1.pll_integral_rad_per_s - cs0.pll_integral_rad_per_s) / 1.0
    dId = (cs1.direct_current_integral_v - cs0.direct_current_integral_v) / 5.0
    dIq = (cs1.quadrature_current_integral_v - cs0.quadrature_current_integral_v) / 5.0
    dP = (cs1.filtered_active_power_w - cs0.filtered_active_power_w) / 200.0
    dQ = (cs1.filtered_reactive_power_var - cs0.filtered_reactive_power_var) / 200.0
    dI_xfmr = (out.runtime.coupling_transformer.accepted_state.coil_current_a .-
               cand.runtime.coupling_transformer.accepted_state.coil_current_a) ./ 5.0
    dI_flt = [
        out.runtime.filter_branches[k].i_last - cand.runtime.filter_branches[k].i_last
        for k in 1:3
    ] ./ 5.0
    dT = clamp.(T_flat_target .- T_flat_cur, -25.0, 25.0) ./ 5.0
    return vcat([dVdc, dAng, dFreq, dPll, dId, dIq, dP, dQ], dI_xfmr, dI_flt, dT)
end

function _statcom_eval_exact_pwm_period(
    start_integrator::STATCOMIntegrator,
    period_ticks::Int,
    period_s::Float64,
    carrier_ticks::Int,
)
    integ = deepcopy(start_integrator)
    pwm_ticks = Tuple{Int,Int,Int}[]
    max_kcl_a = 0.0
    for step_index in 1:period_ticks
        advance_switching_detailed_statcom!(integ, 1)
        max_kcl_a = max(max_kcl_a, integ.runtime.last_kcl_residual_a)
        if mod(step_index - 1, carrier_ticks) == 0
            push!(pwm_ticks, ntuple(
                leg -> round(Int, integ.pwm_tasks[leg].last_quantized_duty * carrier_ticks),
                3,
            ))
        end
    end
    _statcom_normalize_periodic_integrator!(integ, period_s)
    return integ, pwm_ticks, max_kcl_a
end

function _statcom_periodic_state_inventory(runtime::STATCOMRuntime)
    tstate = runtime.coupling_transformer.accepted_state
    stage_count = sum(
        length(v.extended_fidelity.thermal.node_temperature_k)
        for v in _statcom_devices(runtime)
    )
    return FACTSLCCSystems.FACTSLCCInitializationStateRecord[
        FACTSLCCSystems.FACTSLCCInitializationStateRecord(
            :nodal_network, :node_voltages, length(_statcom_linear_system(runtime).v),
            :periodic_fixed_point,
        ),
        FACTSLCCSystems.FACTSLCCInitializationStateRecord(
            :dc_link_capacitor, :capacitor_state, 1, :periodic_fixed_point,
        ),
        FACTSLCCSystems.FACTSLCCInitializationStateRecord(
            :converter_filter, :series_rl_branches, length(runtime.filter_branches),
            :periodic_fixed_point,
        ),
        FACTSLCCSystems.FACTSLCCInitializationStateRecord(
            :coupling_transformer, :terminal_matrix_coils, length(tstate.coil_current_a),
            :periodic_fixed_point,
        ),
        FACTSLCCSystems.FACTSLCCInitializationStateRecord(
            :bridge_semiconductors, :snubber_and_junction_states,
            length(_statcom_devices(runtime)), :periodic_fixed_point,
        ),
        FACTSLCCSystems.FACTSLCCInitializationStateRecord(
            :bridge_semiconductors, :cauer_thermal_stages, stage_count,
            :exact_cauer_floquet_closure,
        ),
        FACTSLCCSystems.FACTSLCCInitializationStateRecord(
            :vsc_controller, :pll_dq_sequence_states,
            length(runtime.control_state.sequence.samples) + 12,
            :affine_coupled_anderson,
        ),
    ]
end

function _statcom_transfer_periodic_state_to_study(
    periodic_integrator::STATCOMIntegrator,
    study::FACTSLCCSystems.SwitchingDetailedSTATCOMStudy,
)
    src = periodic_integrator.runtime
    src_lin = _statcom_linear_system(src)
    target = prepare_switching_detailed_statcom(
        study;
        periodic_operating_point=true,
        subtick_pwm_enabled=src.subtick_pwm_enabled,
    )
    target isa parentmodule(@__MODULE__).SolverUnavailableResult && return target
    dst = target.runtime
    dst.subtick_pwm_enabled = src.subtick_pwm_enabled
    copyto!(dst.subtick_pwm_fall_time_s, src.subtick_pwm_fall_time_s)
    dst_lin = _statcom_linear_system(dst)
    copyto!(dst_lin.v, src_lin.v)
    dst.dc_link_capacitor.i_prev = src.dc_link_capacitor.i_prev
    dst.dc_link_capacitor.v_prev = src.dc_link_capacitor.v_prev
    dst.dc_link_capacitor.i_last = src.dc_link_capacitor.i_last
    for (db, sb) in zip(dst.filter_branches, src.filter_branches)
        db.i_prev = sb.i_prev
        db.v_prev = sb.v_prev
        db.i_last = sb.i_last
    end
    d_ts = dst.coupling_transformer.accepted_state
    s_ts = src.coupling_transformer.accepted_state
    for fn in fieldnames(typeof(d_ts))
        dv = getfield(d_ts, fn)
        sv = getfield(s_ts, fn)
        if dv isa AbstractArray
            copyto!(dv, sv)
        elseif ismutable(d_ts)
            setfield!(d_ts, fn, sv)
        end
    end
    d_ev = dst.coupling_transformer.event_state
    s_ev = src.coupling_transformer.event_state
    copyto!(d_ev.terminal_closed, s_ev.terminal_closed)
    copyto!(d_ev.terminal_transform, s_ev.terminal_transform)
    copyto!(d_ev.terminal_fault_admittance_s, s_ev.terminal_fault_admittance_s)
    copyto!(d_ev.previous_network_voltage_v, s_ev.previous_network_voltage_v)
    copyto!(d_ev.previous_fault_current_a, s_ev.previous_fault_current_a)
    _statcom_reset_transformer_energy_accounting!(dst.coupling_transformer)

    for (dv, sv) in zip(_statcom_devices(dst), _statcom_devices(src))
        dv.closed = sv.closed
        dv.reverse_diode_conducting = sv.reverse_diode_conducting
        dv.conduction_direction = sv.conduction_direction
        dv.last_conductance = sv.last_conductance
        dv.last_history_current_a = sv.last_history_current_a
        dv.last_evaluation_time_s = study.start_time_s
        dv.last_transition_time_s = sv.last_transition_time_s
        dv.last_voltage = sv.last_voltage
        dv.last_forward_current_a = sv.last_forward_current_a
        dv.last_reverse_diode_current_a = sv.last_reverse_diode_current_a
        dv.last_semiconductor_loss_w = sv.last_semiconductor_loss_w
        dv.previous_semiconductor_loss_w = sv.previous_semiconductor_loss_w
        dv.semiconductor_dissipated_energy_j = 0.0
        dv.topology_transition_count = 0
        if dv.gate_driver !== nothing && sv.gate_driver !== nothing
            dd, sd = dv.gate_driver, sv.gate_driver
            dd.commanded_on = sd.commanded_on
            dd.applied_on = sd.applied_on
            dd.pending_state = sd.pending_state
            dd.pending_transition_time_s = sd.pending_transition_time_s
            dd.last_command_time_s = sd.last_command_time_s
            dd.last_turn_on_time_s = sd.last_turn_on_time_s
            dd.last_turn_off_time_s = sd.last_turn_off_time_s
            dd.command_count = 0
            dd.transition_count = 0
            dd.filtered_pulse_count = 0
        end
        if dv.snubber !== nothing && sv.snubber !== nothing
            ds, ss = dv.snubber, sv.snubber
            ds.previous_current_a = ss.previous_current_a
            ds.capacitor_voltage_v = ss.capacitor_voltage_v
            ds.last_branch_voltage_v = ss.last_branch_voltage_v
            ds.last_current_a = ss.last_current_a
            ds.last_resistor_loss_w = ss.last_resistor_loss_w
            ds.dissipated_energy_j = 0.0
        end
        df = something(dv.extended_fidelity)
        sf = something(sv.extended_fidelity)
        df.previous_terminal_voltage_v = sf.previous_terminal_voltage_v
        df.previous_terminal_current_a = sf.previous_terminal_current_a
        df.pending_event_current_a = sf.pending_event_current_a
        df.pending_event_blocking_voltage_v = sf.pending_event_blocking_voltage_v
        df.candidate_prepared = false
        df.companion_energy_residual_j = 0.0
        df.accepted_topology_transition_count = 0
        if df.junction_charge !== nothing && sf.junction_charge !== nothing
            djc, sjc = df.junction_charge, sf.junction_charge
            djc.previous_voltage_v = sjc.previous_voltage_v
            djc.previous_charge_c = sjc.previous_charge_c
            djc.last_charge_c = sjc.last_charge_c
            djc.last_capacitance_f = sjc.last_capacitance_f
            djc.last_displacement_current_a = sjc.last_displacement_current_a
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
            drc.cumulative_recovered_charge_c = 0.0
            drc.recovery_zero_event_count = 0
        end
        if df.turn_off_tail !== nothing && sf.turn_off_tail !== nothing
            dtl, stl = df.turn_off_tail, sf.turn_off_tail
            dtl.active = stl.active
            dtl.current_a = stl.current_a
            dtl.initial_current_a = stl.initial_current_a
            dtl.last_duration_s = stl.last_duration_s
            dtl.turn_off_time_s = stl.turn_off_time_s
            dtl.last_cutoff_time_s = stl.last_cutoff_time_s
            dtl.cutoff_event_count = 0
        end
        if df.switching_energy !== nothing && sf.switching_energy !== nothing
            dse, sse = df.switching_energy, sf.switching_energy
            dse.last_event_energy_j = sse.last_event_energy_j
            dse.last_reverse_recovery_start_time_s = sse.last_reverse_recovery_start_time_s
            dse.last_event_transition_count = 0
            dse.cumulative_turn_on_energy_j = 0.0
            dse.cumulative_turn_off_energy_j = 0.0
            dse.cumulative_reverse_recovery_energy_j = 0.0
        end
        copyto!(df.thermal.node_temperature_k, sf.thermal.node_temperature_k)
        df.thermal.last_stored_energy_j = Nonlinear.power_semiconductor_thermal_stored_energy(df.thermal)
        df.thermal.last_ambient_heat_flow_w =
            (df.thermal.node_temperature_k[end] - df.thermal.ambient_temperature_k) /
            df.thermal.resistance_k_per_w[end]
        df.thermal.cumulative_input_energy_j = 0.0
        df.thermal.cumulative_ambient_energy_j = 0.0
    end

    dst.control_state = deepcopy(src.control_state)
    dst.held_measurement = src.held_measurement
    dst.held_command = src.held_command
    dst.protection.violation_start_s = src.protection.violation_start_s
    dst.protection.healthy_start_s = src.protection.healthy_start_s
    dst.protection.tripped = src.protection.tripped
    dst.bridge_topology.blocked = src.bridge_topology.blocked
    copyto!(dst.bridge_topology.position_faults, src.bridge_topology.position_faults)
    copyto!(dst.bridge_topology.last_terminal_voltage_v, src.bridge_topology.last_terminal_voltage_v)
    copyto!(dst.bridge_topology.last_terminal_current_a, src.bridge_topology.last_terminal_current_a)
    for (dl, sl) in zip(dst.bridge_legs, src.bridge_legs)
        dl.blocked = sl.blocked
        dl.requested_upper_on = sl.requested_upper_on
        dl.requested_lower_on = sl.requested_lower_on
        dl.last_command_time_s = sl.last_command_time_s
        dl.last_dc_positive_voltage_v = sl.last_dc_positive_voltage_v
        dl.last_ac_terminal_voltage_v = sl.last_ac_terminal_voltage_v
        dl.last_dc_negative_voltage_v = sl.last_dc_negative_voltage_v
    end
    for (dtask, stask) in zip(target.scheduler.tasks, periodic_integrator.scheduler.tasks)
        if dtask isa ExactSampledTask && stask isa ExactSampledTask
            dtask.next_tick = stask.next_tick
            dtask.last_execution_tick = stask.last_execution_tick
        elseif dtask isa ExactSampledControlTask && stask isa ExactSampledControlTask
            dtask.next_tick = stask.next_tick
            dtask.last_sample_tick = stask.last_sample_tick
            dtask.last_write_tick = stask.last_write_tick
            dtask.held_output = dst.held_command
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
    target.controller_task.held_output = dst.held_command
    dst.time_s = study.start_time_s
    dst.external_energy_j = 0.0
    dst.dissipated_energy_j = 0.0
    dst.linear_companion_energy_residual_j = 0.0
    dst.last_kcl_residual_a = 0.0
    dst.maximum_relative_charge_residual = 0.0
    dst.maximum_relative_flux_residual = 0.0
    dst.post_event_damping_pending = src.post_event_damping_pending
    empty!(dst.events)
    target.transaction = TimestepTransaction(dst)
    dst.network.transaction = TimestepTransaction(dst.network.accepted_state)
    nn_mod = parentmodule(typeof(dst.network))
    isdefined(nn_mod, :_invalidate_system_scratch!) &&
        nn_mod._invalidate_system_scratch!(dst.network)
    dst.network.solve_count = 0
    _record_statcom_sample!(target.recorder, dst, 1, 0.0)
    return target
end

function _statcom_observer_lpf_fixed_point4(
    cand_in::STATCOMIntegrator,
    out_raw::STATCOMIntegrator,
    period_s::Float64,
)
    ctrl = out_raw.runtime.parameters.controller
    cs0 = cand_in.runtime.control_state
    cs1 = out_raw.runtime.control_state
    if ctrl.family in (
        SwitchDetailedVSC.SynchronousPLLGridFollowing,
        SwitchDetailedVSC.StationaryResonantGridFollowing,
    )
        n_ctrl = max(1, round(Int, period_s / ctrl.control_period_s))
        ap = exp(-ctrl.control_period_s / ctrl.power_filter_time_constant_s)^n_ctrl
        avi = exp(-ctrl.control_period_s / ctrl.virtual_current_filter_time_constant_s)^n_ctrl
        return Float64[
            cs0.filtered_active_power_w + (cs1.filtered_active_power_w - cs0.filtered_active_power_w) / (1.0 - ap),
            cs0.filtered_reactive_power_var + (cs1.filtered_reactive_power_var - cs0.filtered_reactive_power_var) / (1.0 - ap),
            cs0.previous_current_alpha_a + (cs1.previous_current_alpha_a - cs0.previous_current_alpha_a) / (1.0 - avi),
            cs0.previous_current_beta_a + (cs1.previous_current_beta_a - cs0.previous_current_beta_a) / (1.0 - avi),
        ]
    end
    return Float64[
        cs1.filtered_active_power_w,
        cs1.filtered_reactive_power_var,
        cs1.previous_current_alpha_a,
        cs1.previous_current_beta_a,
    ]
end

function _statcom_set_observer_lpf4!(integ::STATCOMIntegrator, vals::AbstractVector{Float64})
    cs = integ.runtime.control_state
    cs.filtered_active_power_w = vals[1]
    cs.filtered_reactive_power_var = vals[2]
    cs.previous_current_alpha_a = vals[3]
    cs.previous_current_beta_a = vals[4]
    return integ
end

@inline function _statcom_observer_lpf_is_open_loop(runtime)::Bool
    return runtime.parameters.controller.family ===
        SwitchDetailedVSC.SynchronousPLLGridFollowing
end

function _statcom_measurement_due_before_control(integ::STATCOMIntegrator)::Bool
    rt = integ.runtime
    tick_s = rt.parameters.scheduler_tick_s
    start_tick = round(Int, rt.time_s / tick_s)
    abs(start_tick * tick_s - rt.time_s) <= 1.0e-12 * max(abs(rt.time_s), tick_s) ||
        return false
    O16 = OVER16TimestepIntegration
    meas_due_priority = nothing
    ctrl_next_tick = typemax(Int)
    ctrl_priority = typemax(Int)
    for task in integ.scheduler.tasks
        if task isa O16.ExactSampledTask && task.name === :extended_vsc_measurement
            if task.next_tick == start_tick
                meas_due_priority = task.priority
            end
        elseif task isa O16.ExactSampledControlTask && task.name === :extended_vsc_control
            ctrl_next_tick = task.next_tick
            ctrl_priority = task.priority
        end
    end
    meas_due_priority === nothing && return false
    return start_tick < ctrl_next_tick ||
        (start_tick == ctrl_next_tick && meas_due_priority < ctrl_priority)
end

function _statcom_sync_non_causal_held_diagnostics!(
    dst::STATCOMIntegrator,
    src_out::STATCOMIntegrator,
)
    rt = dst.runtime
    _statcom_observer_lpf_is_open_loop(rt) || return dst
    src_rt = src_out.runtime
    if _statcom_measurement_due_before_control(dst)
        hm_dst = rt.held_measurement
        hm_src = src_rt.held_measurement
        rt.held_measurement = typeof(hm_dst)(
            hm_src.phase_voltage_v,
            hm_src.converter_current_a,
            hm_src.grid_current_a,
            hm_src.filter_voltage_v,
            hm_src.neutral_current_a,
            hm_src.dc_link_voltage_v,
            hm_dst.time_s,
        )
    end
    hc = rt.held_command
    sc = src_rt.held_command
    synced_cmd = typeof(hc)(
        hc.controller_family,
        hc.wire_form,
        hc.duties,
        hc.pole_voltage_reference_v,
        sc.phase_current_reference_a,
        sc.angle_rad,
        sc.frequency_hz,
        sc.active_power_w,
        sc.reactive_power_var,
        sc.positive_sequence_voltage_v,
        sc.negative_sequence_voltage_v,
        sc.zero_sequence_voltage_v,
        hc.sequence_extractor_settled,
        hc.limited,
        hc.mode,
        hc.request_disposition,
    )
    rt.held_command = synced_cmd
    dst.controller_task.held_output = synced_cmd
    return dst
end

function _statcom_build_exact_floquet_closure_candidate(
    ref_cand::STATCOMIntegrator,
    ref_out::STATCOMIntegrator,
    period_s::Float64,
    props_period,
    group_of_device::Vector{Int},
    policy::FACTSLCCSystems.FACTSLCCPeriodicInitializationPolicy,
)
    closed = deepcopy(ref_cand)
    if policy.thermal_anderson_acceleration
        T_in_ref = _statcom_pack_thermal(ref_cand.runtime)
        T_out_ref = _statcom_pack_thermal(ref_out.runtime)
        T_star_ref = _statcom_cauer_exact_closure(T_in_ref, T_out_ref, props_period, group_of_device)
        T_clamped = _statcom_unflatten_thermal(
            clamp.(_statcom_flatten_thermal(T_star_ref), 290.0, 450.0),
            T_in_ref,
        )
        _statcom_unpack_thermal!(closed.runtime, T_clamped)
    end
    if _statcom_observer_lpf_is_open_loop(closed.runtime)
        _statcom_set_observer_lpf4!(closed, _statcom_observer_lpf_fixed_point4(ref_cand, ref_out, period_s))
        _statcom_sync_non_causal_held_diagnostics!(closed, ref_out)
    end
    return closed
end

function _statcom_observer_thermal_native_score(
    cand_in::STATCOMIntegrator,
    out_raw::STATCOMIntegrator,
)
    cs0, cs1 = cand_in.runtime.control_state, out_raw.runtime.control_state
    native_ratio(a::Float64, b::Float64) = abs(b - a) / (1.0e-8 + 1.0e-8 * max(abs(a), abs(b), 1.0))
    score = max(
        native_ratio(cs0.filtered_active_power_w, cs1.filtered_active_power_w),
        native_ratio(cs0.filtered_reactive_power_var, cs1.filtered_reactive_power_var),
        native_ratio(cs0.previous_current_alpha_a, cs1.previous_current_alpha_a),
        native_ratio(cs0.previous_current_beta_a, cs1.previous_current_beta_a),
    )
    T0 = _statcom_flatten_thermal(_statcom_pack_thermal(cand_in.runtime))
    T1 = _statcom_flatten_thermal(_statcom_pack_thermal(out_raw.runtime))
    for i in eachindex(T0, T1)
        score = max(score, native_ratio(T0[i], T1[i]))
    end
    return score
end

"""
Evaluate the aggregate shortlist merit across non-observer electrical, winding,
PLL/PI, and held-command P/Q rows under native denominators. Used to shortlist
fixed-chamber candidates; full four-family release scoring remains authoritative.
"""
function _statcom_non_observer_native_score(
    cand_in::STATCOMIntegrator,
    out_raw::STATCOMIntegrator,
)
    rt0, rt1 = cand_in.runtime, out_raw.runtime
    native_ratio(a::Float64, b::Float64) = abs(b - a) / (1.0e-8 + 1.0e-8 * max(abs(a), abs(b), 1.0))
    v0 = _statcom_linear_system(rt0).v
    v1 = _statcom_linear_system(rt1).v
    score = 0.0
    for i in eachindex(v0, v1)
        score = max(score, native_ratio(v0[i], v1[i]))
    end
    score = max(score, native_ratio(rt0.dc_link_capacitor.i_prev, rt1.dc_link_capacitor.i_prev))
    score = max(score, native_ratio(rt0.dc_link_capacitor.v_prev, rt1.dc_link_capacitor.v_prev))
    for i in eachindex(rt0.filter_branches, rt1.filter_branches)
        b0, b1 = rt0.filter_branches[i], rt1.filter_branches[i]
        score = max(score, native_ratio(b0.i_prev, b1.i_prev), native_ratio(b0.v_prev, b1.v_prev))
    end
    xs0, xs1 = rt0.coupling_transformer.accepted_state, rt1.coupling_transformer.accepted_state
    for (u0, u1) in (
        (xs0.coil_current_a, xs1.coil_current_a),
        (xs0.capacitor_current_a, xs1.capacitor_current_a),
        (xs0.winding_loss_state, xs1.winding_loss_state),
    )
        for i in eachindex(u0, u1)
            score = max(score, native_ratio(u0[i], u1[i]))
        end
    end
    cs0, cs1 = rt0.control_state, rt1.control_state
    hc0, hc1 = rt0.held_command, rt1.held_command
    da = rem(cs1.angle_rad - cs0.angle_rad, 2pi, RoundNearest)
    score = max(
        score,
        abs(da) / 2.0e-8,
        native_ratio(cs0.frequency_rad_per_s, cs1.frequency_rad_per_s),
        native_ratio(cs0.pll_integral_rad_per_s, cs1.pll_integral_rad_per_s),
        native_ratio(cs0.direct_current_integral_v, cs1.direct_current_integral_v),
        native_ratio(cs0.quadrature_current_integral_v, cs1.quadrature_current_integral_v),
        native_ratio(hc0.active_power_w, hc1.active_power_w),
        native_ratio(hc0.reactive_power_var, hc1.reactive_power_var),
    )
    return score
end

function _statcom_polish_fixed_chamber_orbit!(
    initial_cand::STATCOMIntegrator,
    initial_out::STATCOMIntegrator,
    initial_ticks,
    u_star::Tuple{Float64,Float64},
    remaining_iterations::Int,
    period_ticks::Int,
    period_s::Float64,
    carrier_ticks::Int,
    props_period,
    group_of_device::Vector{Int},
    scales::Vector{Float64},
    policy::FACTSLCCSystems.FACTSLCCPeriodicInitializationPolicy;
    initial_maps_used::Int=0,
    initial_iterations_used::Int=0,
    initial_max_kcl_a::Float64=0.0,
    initial_best_start::STATCOMIntegrator=initial_cand,
    initial_best_stop::STATCOMIntegrator=initial_out,
    initial_best_flips::Int=0,
    initial_best_abs_residual::Float64=Inf,
    initial_best_scaled_residual::Float64=Inf,
    initial_best_iteration::Int=initial_iterations_used,
)
    T_seed = _statcom_pack_thermal(initial_cand.runtime)
    T_out0 = _statcom_pack_thermal(initial_out.runtime)
    T_target0 = policy.thermal_anderson_acceleration ?
        _statcom_cauer_exact_closure(T_seed, T_out0, props_period, group_of_device) :
        T_out0
    T_flat_cur = clamp.(_statcom_flatten_thermal(T_target0), 290.0, 450.0)

    out_proj0 = deepcopy(initial_out)
    _statcom_pin_periodic_pi_integrals!(out_proj0, u_star[1], u_star[2])
    x_cur = _statcom_pack_elec_ctrl_vector(out_proj0)
    seq_cur = _statcom_pack_sequence_vec(out_proj0.runtime.control_state.sequence)
    chamber_scales = max.(abs.(x_cur), 1.0e-3)
    template = deepcopy(out_proj0)
    ticks_prev = initial_ticks

    F_w_hist = Vector{Vector{Float64}}()
    G_w_hist = Vector{Vector{Float64}}()
    S_w_hist = Vector{Vector{Float64}}()

    converged = false
    maps_used = initial_maps_used
    iterations_used = initial_iterations_used
    max_kcl_a = initial_max_kcl_a
    last_abs_residual = initial_best_abs_residual
    last_scaled_residual = initial_best_scaled_residual
    last_flips = initial_best_flips
    converged_state = initial_out
    best_start = initial_best_start
    best_stop = initial_best_stop
    best_flips = initial_best_flips
    best_obs_th_score = best_flips == 0 ?
        _statcom_observer_thermal_native_score(best_start, best_stop) : Inf
    best_non_obs_score = best_flips == 0 ?
        _statcom_non_observer_native_score(best_start, best_stop) : Inf
    best_full_score = max(best_obs_th_score, best_non_obs_score)
    best_abs_residual = initial_best_abs_residual
    best_scaled_residual = initial_best_scaled_residual
    best_iteration = initial_best_iteration

    anchor_cand = deepcopy(initial_cand)
    anchor_out = deepcopy(initial_out)
    anchor_ticks = initial_ticks
    direct_cand = remaining_iterations == 1 ? _statcom_build_exact_floquet_closure_candidate(
        anchor_cand, anchor_out, period_s, props_period, group_of_device, policy,
    ) : nothing

    for sub_iter in 1:remaining_iterations
        iterations_used = initial_iterations_used + sub_iter
        cand = if direct_cand !== nothing
            c_use = direct_cand
            direct_cand = nothing
            c_use
        else
            c_tmp = deepcopy(template)
            _statcom_unpack_elec_ctrl_vector!(c_tmp, x_cur)
            _statcom_unpack_sequence_vec!(c_tmp.runtime.control_state.sequence, seq_cur)
            T_in_tmp = _statcom_unflatten_thermal(T_flat_cur, T_seed)
            _statcom_unpack_thermal!(c_tmp.runtime, T_in_tmp)
            _statcom_pin_periodic_pi_integrals!(c_tmp, u_star[1], u_star[2])
            c_tmp
        end
        T_in = _statcom_pack_thermal(cand.runtime)
        T_flat_in = _statcom_flatten_thermal(T_in)

        out, ticks_out, kcl_it = _statcom_eval_exact_pwm_period(cand, period_ticks, period_s, carrier_ticks)
        maps_used += 1
        max_kcl_a = max(max_kcl_a, kcl_it)
        flips = ticks_prev === nothing ? typemax(Int) :
            sum(sum(ticks_prev[c][l] != ticks_out[c][l] for l in 1:3) for c in eachindex(ticks_out))
        last_flips = flips

        x_in_nat = _statcom_pack_elec_ctrl_vector(cand)
        x_next = _statcom_pack_elec_ctrl_vector(out)
        seq_next = _statcom_pack_sequence_vec(out.runtime.control_state.sequence)
        T_out = _statcom_pack_thermal(out.runtime)
        T_flat_out = _statcom_flatten_thermal(T_out)
        T_target = policy.thermal_anderson_acceleration ?
            _statcom_cauer_exact_closure(T_in, T_out, props_period, group_of_device) :
            T_out
        T_flat_target = _statcom_flatten_thermal(T_target)

        f_elec = x_next .- x_in_nat
        elec_abs = maximum(abs, f_elec)
        elec_scaled = maximum(abs.(f_elec ./ scales))
        th_abs = maximum(abs, T_flat_out .- T_flat_in)
        th_scaled = maximum(abs.((T_flat_out .- T_flat_in) ./ max.(abs.(T_flat_in), 1.0)))
        last_abs_residual = max(elec_abs, th_abs)
        last_scaled_residual = max(elec_scaled, th_scaled)
        obs_th_score = _statcom_observer_thermal_native_score(cand, out)
        non_obs_score = _statcom_non_observer_native_score(cand, out)
        full_score = max(obs_th_score, non_obs_score)
        converged_state = out

        if flips == 0 && sub_iter < remaining_iterations
            anchor_cand = deepcopy(cand)
            anchor_out = deepcopy(out)
            anchor_ticks = ticks_out
        end

        # Bound the selected aggregate infinity-norm shortlist merits
        # (full_score, non_obs_score, obs_th_score) rather than per-row
        # coordinate dominance; full four-family release scoring remains external.
        better_candidate = if flips == 0 && best_flips > 0
            true
        elseif flips > 0 && best_flips == 0
            false
        elseif flips > 0
            last_abs_residual < best_abs_residual
        elseif full_score < best_full_score * (1.0 - 1.0e-12)
            true
        elseif full_score <= best_full_score * (1.0 + 1.0e-12) &&
               non_obs_score <= best_non_obs_score * (1.0 + 1.0e-12)
            obs_th_score < best_obs_th_score
        else
            false
        end
        if better_candidate
            best_start = deepcopy(cand)
            best_stop = deepcopy(out)
            best_flips = flips
            best_obs_th_score = obs_th_score
            best_non_obs_score = non_obs_score
            best_full_score = full_score
            best_abs_residual = last_abs_residual
            best_scaled_residual = last_scaled_residual
            best_iteration = iterations_used
        end

        if last_abs_residual <= policy.absolute_state_tolerance &&
           last_scaled_residual <= policy.relative_state_tolerance &&
           flips == 0
            polish, ticks_pol, kcl_pol = _statcom_eval_exact_pwm_period(out, period_ticks, period_s, carrier_ticks)
            maps_used += 1
            max_kcl_a = max(max_kcl_a, kcl_pol)
            pol_flips = sum(sum(ticks_out[c][l] != ticks_pol[c][l] for l in 1:3) for c in eachindex(ticks_pol))
            x_pol = _statcom_pack_elec_ctrl_vector(polish)
            T_pol = _statcom_flatten_thermal(_statcom_pack_thermal(polish.runtime))
            pol_abs = max(maximum(abs, x_pol .- x_next), maximum(abs, T_pol .- T_flat_out))
            pol_scaled = max(
                maximum(abs.((x_pol .- x_next) ./ scales)),
                maximum(abs.((T_pol .- T_flat_out) ./ max.(abs.(T_flat_out), 1.0))),
            )
            if pol_flips == 0 &&
               pol_abs <= policy.absolute_state_tolerance &&
               pol_scaled <= policy.relative_state_tolerance
                last_abs_residual = pol_abs
                last_scaled_residual = pol_scaled
                converged_state = polish
                best_start = deepcopy(out)
                best_stop = deepcopy(polish)
                best_flips = 0
                best_obs_th_score = _statcom_observer_thermal_native_score(out, polish)
                best_non_obs_score = _statcom_non_observer_native_score(out, polish)
                best_full_score = max(best_obs_th_score, best_non_obs_score)
                best_abs_residual = pol_abs
                best_scaled_residual = pol_scaled
                best_iteration = iterations_used
                converged = true
                break
            end
        end

        sub_iter == remaining_iterations && break

        if remaining_iterations >= 2 && sub_iter == remaining_iterations - 2
            km_cand = deepcopy(anchor_cand)
            cs_a = anchor_cand.runtime.control_state
            cs_b = anchor_out.runtime.control_state
            da_km = atan(sin(cs_b.angle_rad - cs_a.angle_rad), cos(cs_b.angle_rad - cs_a.angle_rad))
            km_cand.runtime.control_state.angle_rad = mod(cs_a.angle_rad + 0.5 * da_km, 2pi)
            km_cand.runtime.control_state.pll_integral_rad_per_s =
                0.5 * (cs_a.pll_integral_rad_per_s + cs_b.pll_integral_rad_per_s)
            km_cand.runtime.control_state.frequency_rad_per_s =
                0.5 * (cs_a.frequency_rad_per_s + cs_b.frequency_rad_per_s)
            seq_a = _statcom_pack_sequence_vec(cs_a.sequence)
            seq_b = _statcom_pack_sequence_vec(cs_b.sequence)
            _statcom_unpack_sequence_vec!(km_cand.runtime.control_state.sequence, 0.5 .* (seq_a .+ seq_b))
            if policy.thermal_anderson_acceleration
                T_km = _statcom_cauer_exact_closure(
                    _statcom_pack_thermal(anchor_cand.runtime),
                    _statcom_pack_thermal(anchor_out.runtime),
                    props_period,
                    group_of_device,
                )
                _statcom_unpack_thermal!(
                    km_cand.runtime,
                    _statcom_unflatten_thermal(clamp.(_statcom_flatten_thermal(T_km), 290.0, 450.0), T_seed),
                )
            end
            if _statcom_observer_lpf_is_open_loop(km_cand.runtime)
                _statcom_set_observer_lpf4!(km_cand, _statcom_observer_lpf_fixed_point4(anchor_cand, anchor_out, period_s))
            end
            _statcom_pin_periodic_pi_integrals!(km_cand, u_star[1], u_star[2])
            ticks_prev = anchor_ticks
            direct_cand = km_cand
            continue
        elseif sub_iter == remaining_iterations - 1
            ticks_prev = anchor_ticks
            direct_cand = _statcom_build_exact_floquet_closure_candidate(
                anchor_cand, anchor_out, period_s, props_period, group_of_device, policy,
            )
            continue
        end

        out_proj = deepcopy(out)
        _statcom_pin_periodic_pi_integrals!(out_proj, u_star[1], u_star[2])
        x_in_pinned = _statcom_pack_elec_ctrl_vector(cand)
        x_next_pinned = _statcom_pack_elec_ctrl_vector(out_proj)
        f_w = (x_next_pinned .- x_in_pinned) ./ chamber_scales
        template = deepcopy(out_proj)
        ticks_prev = ticks_out
        T_flat_cur = clamp.(T_flat_target, 290.0, 450.0)

        if flips > 0 || !policy.slow_state_anderson_acceleration
            empty!(F_w_hist)
            empty!(G_w_hist)
            empty!(S_w_hist)
            x_cur = x_next_pinned
            seq_cur = seq_next
            continue
        end

        push!(F_w_hist, f_w)
        push!(G_w_hist, copy(x_next_pinned))
        push!(S_w_hist, copy(seq_next))
        if length(F_w_hist) > 3
            popfirst!(F_w_hist)
            popfirst!(G_w_hist)
            popfirst!(S_w_hist)
        end
        m_w = length(F_w_hist) - 1
        if m_w == 0
            x_cur = x_next_pinned
            seq_cur = seq_next
        else
            dFw = hcat([F_w_hist[j + 1] .- F_w_hist[j] for j in 1:m_w]...)
            dGw = hcat([G_w_hist[j + 1] .- G_w_hist[j] for j in 1:m_w]...)
            dSw = hcat([S_w_hist[j + 1] .- S_w_hist[j] for j in 1:m_w]...)
            col_norms_w = [max(norm(dFw[:, j]), 1.0e-30) for j in 1:m_w]
            dFws = dFw ./ col_norms_w'
            Fw_svd = svd(dFws)
            smax_w = isempty(Fw_svd.S) ? 0.0 : Fw_svd.S[1]
            reg_w = m_w == 1 ? 0.0 : 5.0e-3 * smax_w
            gamma_ws = zeros(m_w)
            for j in eachindex(Fw_svd.S)
                s = Fw_svd.S[j]
                if s > 1.0e-11 * smax_w
                    w = s / (s^2 + reg_w^2)
                    gamma_ws .+= (dot(Fw_svd.U[:, j], f_w) * w) .* Fw_svd.Vt[j, :]
                end
            end
            gamma_w = gamma_ws ./ col_norms_w
            x_cand = x_next_pinned .- dGw * gamma_w
            if norm((x_cand .- x_in_pinned) ./ chamber_scales) > 8.0 * norm(f_w) || !all(isfinite, x_cand)
                x_cur = x_next_pinned
                seq_cur = seq_next
            else
                beta_w = m_w == 1 ? 1.0 : 0.6
                x_cur = (1.0 - beta_w) .* x_next_pinned .+ beta_w .* x_cand
                seq_cand = seq_next .- dSw * gamma_w
                seq_cur = (1.0 - beta_w) .* seq_next .+ beta_w .* seq_cand
            end
        end
    end

    state_dim = length(x_cur) + length(T_flat_cur) + length(seq_cur)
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

function _statcom_boundary_modes_match(a::STATCOMIntegrator, b::STATCOMIntegrator)::Bool
    rta, rtb = a.runtime, b.runtime
    rta.post_event_damping_pending == rtb.post_event_damping_pending || return false
    for (va, vb) in zip(_statcom_devices(rta), _statcom_devices(rtb))
        (va.closed == vb.closed &&
         va.reverse_diode_conducting == vb.reverse_diode_conducting &&
         va.conduction_direction == vb.conduction_direction) || return false
        da, db = va.gate_driver, vb.gate_driver
        if da !== nothing && db !== nothing
            (da.commanded_on == db.commanded_on &&
             da.applied_on == db.applied_on &&
             da.pending_state == db.pending_state) || return false
        end
    end
    for (la, lb) in zip(rta.bridge_legs, rtb.bridge_legs)
        (la.requested_upper_on == lb.requested_upper_on &&
         la.requested_lower_on == lb.requested_lower_on &&
         la.blocked == lb.blocked) || return false
    end
    for (ta, tb) in zip(a.pwm_tasks, b.pwm_tasks)
        (ta.next_carrier_tick == tb.next_carrier_tick &&
         ta.next_edge_tick == tb.next_edge_tick &&
         ta.gate_high == tb.gate_high &&
         ta.last_edge_tick == tb.last_edge_tick) || return false
    end
    return true
end

function _statcom_full_periodic_merit(
    cand_in::STATCOMIntegrator,
    out_raw::STATCOMIntegrator,
    ang_indices::Tuple{Int,Int},
    policy::FACTSLCCSystems.FACTSLCCPeriodicInitializationPolicy,
)
    mode_closed = _statcom_boundary_modes_match(cand_in, out_raw)
    atol = policy.absolute_state_tolerance
    rtol = policy.relative_state_tolerance
    x0 = _statcom_pack_elec_ctrl_vector(cand_in)
    x1 = _statcom_pack_elec_ctrl_vector(out_raw)
    s0 = _statcom_pack_sequence_vec(cand_in.runtime.control_state.sequence)
    s1 = _statcom_pack_sequence_vec(out_raw.runtime.control_state.sequence)
    T0 = _statcom_flatten_thermal(_statcom_pack_thermal(cand_in.runtime))
    T1 = _statcom_flatten_thermal(_statcom_pack_thermal(out_raw.runtime))
    max_ratio = 0.0
    max_abs = 0.0
    for i in eachindex(x0, x1)
        d = (i == ang_indices[1] || i == ang_indices[2]) ?
            rem(x1[i] - x0[i], 2pi, RoundNearest) : (x1[i] - x0[i])
        ad = abs(d)
        allow = (i == ang_indices[1] || i == ang_indices[2]) ? (atol + rtol) :
            (atol + rtol * max(abs(x0[i]), abs(x1[i]), 1.0))
        max_abs = max(max_abs, ad)
        max_ratio = max(max_ratio, ad / allow)
    end
    for i in eachindex(s0, s1)
        ad = abs(s1[i] - s0[i])
        allow = atol + rtol * max(abs(s0[i]), abs(s1[i]), 1.0)
        max_abs = max(max_abs, ad)
        max_ratio = max(max_ratio, ad / allow)
    end
    for i in eachindex(T0, T1)
        r0 = T0[i] - cand_in.runtime.controlled_valves[1].extended_fidelity.thermal.ambient_temperature_k
        r1 = T1[i] - out_raw.runtime.controlled_valves[1].extended_fidelity.thermal.ambient_temperature_k
        ad = abs(T1[i] - T0[i])
        allow = atol + rtol * max(abs(r0), abs(r1), 1.0)
        max_abs = max(max_abs, ad)
        max_ratio = max(max_ratio, ad / allow)
    end
    return mode_closed, max_ratio, max_abs
end

function _statcom_solve_subtick_periodic_orbit(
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
    ang_indices, slow_indices = _statcom_elec_ctrl_angle_And_slow_indices(seed)
    thermal_group_params, group_of_device = _statcom_thermal_groups(seed.runtime)
    props_period = [_cauer_stage_propagator(C, R, dt)^period_ticks for (C, R) in thermal_group_params]
    T_seed = _statcom_pack_thermal(seed.runtime)

    cur, ticks_prev, max_kcl_a = _statcom_eval_exact_pwm_period(seed, period_ticks, period_s, carrier_ticks)
    maps_used = 1

    cur_closed = _statcom_build_exact_floquet_closure_candidate(
        seed, cur, period_s, props_period, group_of_device, policy,
    )
    # Use cur's electrical/control states with analytically closed thermal and open-loop observer states
    x_cur = _statcom_pack_elec_ctrl_vector(cur)
    if _statcom_observer_lpf_is_open_loop(cur.runtime)
        cur_obs = deepcopy(cur)
        _statcom_set_observer_lpf4!(cur_obs, _statcom_observer_lpf_fixed_point4(seed, cur, period_s))
        _statcom_sync_non_causal_held_diagnostics!(cur_obs, cur)
        x_cur = _statcom_pack_elec_ctrl_vector(cur_obs)
    end
    seq_cur = _statcom_pack_sequence_vec(cur.runtime.control_state.sequence)
    T_flat_cur = _statcom_flatten_thermal(_statcom_pack_thermal(cur_closed.runtime))

    nx = length(x_cur)
    ns = length(seq_cur)
    nT = length(T_flat_cur)
    atol = policy.absolute_state_tolerance
    rtol = policy.relative_state_tolerance
    aa_scales = Vector{Float64}(undef, nx + ns + nT)
    for i in 1:nx
        aa_scales[i] = (i == ang_indices[1] || i == ang_indices[2]) ? (atol + rtol) :
            (atol + rtol * max(abs(x_cur[i]), 1.0))
    end
    for idx_slow in slow_indices
        aa_scales[idx_slow] *= 0.2
    end
    for i in 1:ns
        aa_scales[nx + i] = atol + rtol * max(abs(seq_cur[i]), 1.0)
    end
    amb_k = seed.runtime.controlled_valves[1].extended_fidelity.thermal.ambient_temperature_k
    for i in 1:nT
        aa_scales[nx + ns + i] = atol + rtol * max(abs(T_flat_cur[i] - amb_k), 1.0)
    end

    template = deepcopy(cur)
    Z_hist = Vector{Vector{Float64}}()
    F_hist = Vector{Vector{Float64}}()
    G_hist = Vector{Vector{Float64}}()
    aa_depth = policy.slow_state_anderson_acceleration ? 11 : 0

    converged = false
    iterations_used = 0
    last_abs_residual = Inf
    last_scaled_residual = Inf
    last_flips = typemax(Int)
    converged_state = cur
    best_start = seed
    best_stop = cur
    best_flips = typemax(Int)
    best_merit_ratio = Inf
    best_mode_closed = false
    best_abs_residual = Inf
    best_scaled_residual = Inf
    best_iteration = 0

    for iter in 1:policy.maximum_iterations
        iterations_used = iter
        cand = deepcopy(template)
        _statcom_unpack_elec_ctrl_vector!(cand, x_cur)
        _statcom_unpack_sequence_vec!(cand.runtime.control_state.sequence, seq_cur)
        T_in = _statcom_unflatten_thermal(T_flat_cur, T_seed)
        _statcom_unpack_thermal!(cand.runtime, T_in)

        out, ticks_out, kcl_it = _statcom_eval_exact_pwm_period(cand, period_ticks, period_s, carrier_ticks)
        maps_used += 1
        max_kcl_a = max(max_kcl_a, kcl_it)
        flips = sum(sum(ticks_prev[c][l] != ticks_out[c][l] for l in 1:3) for c in eachindex(ticks_out))
        last_flips = flips
        ticks_prev = ticks_out

        mode_closed, merit_ratio, abs_res = _statcom_full_periodic_merit(cand, out, ang_indices, policy)
        last_abs_residual = abs_res
        last_scaled_residual = merit_ratio * rtol
        converged_state = out

        better = (mode_closed && !best_mode_closed) ||
            (mode_closed == best_mode_closed && merit_ratio < best_merit_ratio)
        if better
            best_start = deepcopy(cand)
            best_stop = deepcopy(out)
            best_flips = flips
            best_mode_closed = mode_closed
            best_merit_ratio = merit_ratio
            best_abs_residual = last_abs_residual
            best_scaled_residual = last_scaled_residual
            best_iteration = iter
        end

        early_target = iter >= policy.maximum_iterations ? 0.85 : 0.25
        if mode_closed && merit_ratio <= early_target
            polish, ticks_pol, kcl_pol = _statcom_eval_exact_pwm_period(out, period_ticks, period_s, carrier_ticks)
            maps_used += 1
            max_kcl_a = max(max_kcl_a, kcl_pol)
            pol_flips = sum(sum(ticks_out[c][l] != ticks_pol[c][l] for l in 1:3) for c in eachindex(ticks_pol))
            pol_closed, pol_ratio, pol_abs = _statcom_full_periodic_merit(out, polish, ang_indices, policy)
            if pol_closed && pol_ratio <= 0.85
                last_abs_residual = pol_abs
                last_scaled_residual = pol_ratio * rtol
                last_flips = pol_flips
                converged_state = polish
                best_start = deepcopy(out)
                best_stop = deepcopy(polish)
                best_flips = pol_flips
                best_mode_closed = true
                best_merit_ratio = pol_ratio
                best_abs_residual = pol_abs
                best_scaled_residual = last_scaled_residual
                best_iteration = iter
                converged = true
                break
            end
        end

        iter == policy.maximum_iterations && break

        out_closed = deepcopy(out)
        T_out = _statcom_pack_thermal(out.runtime)
        T_target = policy.thermal_anderson_acceleration ?
            _statcom_cauer_exact_closure(T_in, T_out, props_period, group_of_device) :
            T_out
        T_flat_target = clamp.(_statcom_flatten_thermal(T_target), 290.0, 450.0)
        _statcom_unpack_thermal!(out_closed.runtime, _statcom_unflatten_thermal(T_flat_target, T_seed))
        if _statcom_observer_lpf_is_open_loop(out_closed.runtime)
            _statcom_set_observer_lpf4!(out_closed, _statcom_observer_lpf_fixed_point4(cand, out, period_s))
            _statcom_sync_non_causal_held_diagnostics!(out_closed, out)
        end

        x_in_nat = _statcom_pack_elec_ctrl_vector(cand)
        seq_in = _statcom_pack_sequence_vec(cand.runtime.control_state.sequence)
        T_flat_in = _statcom_flatten_thermal(T_in)
        z_in = vcat(x_in_nat, seq_in, T_flat_in)

        x_next_closed = _statcom_pack_elec_ctrl_vector(out_closed)
        seq_next = _statcom_pack_sequence_vec(out_closed.runtime.control_state.sequence)
        if !isempty(Z_hist)
            z_ref = Z_hist[1]
            for ai in ang_indices
                z_in[ai] = z_ref[ai] + rem(z_in[ai] - z_ref[ai], 2pi, RoundNearest)
            end
        end
        for ai in ang_indices
            x_next_closed[ai] = z_in[ai] + rem(x_next_closed[ai] - z_in[ai], 2pi, RoundNearest)
        end
        g_z = vcat(x_next_closed, seq_next, T_flat_target)
        template = deepcopy(out_closed)

        if aa_depth == 0
            x_cur = g_z[1:nx]
            seq_cur = g_z[(nx + 1):(nx + ns)]
            T_flat_cur = clamp.(g_z[(nx + ns + 1):end], 290.0, 450.0)
            continue
        end

        f_z = (g_z .- z_in) ./ aa_scales
        push!(Z_hist, z_in)
        push!(F_hist, f_z)
        push!(G_hist, g_z)
        if length(F_hist) > aa_depth + 1
            popfirst!(Z_hist)
            popfirst!(F_hist)
            popfirst!(G_hist)
        end
        m_k = length(F_hist) - 1
        if m_k == 0
            x_cur = g_z[1:nx]
            seq_cur = g_z[(nx + 1):(nx + ns)]
            T_flat_cur = clamp.(g_z[(nx + ns + 1):end], 290.0, 450.0)
        else
            dF = hcat([F_hist[j + 1] .- F_hist[j] for j in 1:m_k]...)
            dG = hcat([G_hist[j + 1] .- G_hist[j] for j in 1:m_k]...)
            col_norms = [max(norm(dF[:, j]), 1.0e-30) for j in 1:m_k]
            dFs = dF ./ col_norms'
            Fsvd = svd(dFs)
            smax = isempty(Fsvd.S) ? 0.0 : Fsvd.S[1]
            reg = 1.0e-11 * smax
            gamma_s = zeros(m_k)
            for j in eachindex(Fsvd.S)
                s = Fsvd.S[j]
                if s > 1.0e-12 * smax
                    w = s / (s^2 + reg^2)
                    gamma_s .+= (dot(Fsvd.U[:, j], f_z) * w) .* Fsvd.Vt[j, :]
                end
            end
            gamma = gamma_s ./ col_norms
            if sum(abs, gamma) > 20.0
                gamma .*= (20.0 / sum(abs, gamma))
            end
            z_aa = g_z .- dG * gamma
            step_norm = norm((z_aa .- z_in) ./ aa_scales)
            res_norm = max(norm(f_z), 1.0e-30)
            z_new = if !all(isfinite, z_aa)
                g_z
            elseif step_norm > 25.0 * res_norm
                alpha_damp = (25.0 * res_norm) / step_norm
                (1.0 - alpha_damp) .* g_z .+ alpha_damp .* z_aa
            else
                z_aa
            end
            x_cur = z_new[1:nx]
            seq_cur = z_new[(nx + 1):(nx + ns)]
            T_flat_cur = clamp.(z_new[(nx + ns + 1):end], 290.0, 450.0)
        end
    end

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
        state_dim=nx + ns + nT,
    )
end

function _statcom_solve_clean_periodic_orbit(
    study::FACTSLCCSystems.SwitchingDetailedSTATCOMStudy,
    policy::FACTSLCCSystems.FACTSLCCPeriodicInitializationPolicy,
)
    p = study.vsc_parameters
    sc = p.scenario
    if sc.island_start_s <= study.start_time_s < sc.reconnect_time_s ||
       sc.block_time_s <= study.start_time_s < sc.restart_time_s
        throw(ArgumentError(
            "STATCOM periodic initialization requires an active grid-connected operating point at start_time_s",
        ))
    end
    dt = study.specification.timing.fixed_step_s
    period_s = inv(p.frequency_hz)
    period_ticks_real = period_s / dt
    period_ticks = round(Int, period_ticks_real)
    isapprox(period_ticks_real, period_ticks; atol=1.0e-9, rtol=1.0e-9) ||
        throw(ArgumentError(
            "STATCOM periodic initialization requires an integer number of fixed steps per fundamental period",
        ))
    carrier_ticks = round(Int, inv(p.carrier_frequency_hz * dt))
    if policy.subtick_pwm_resolution
        return _solve_general_vsc_subspace_periodic_orbit(
            study, policy, period_s, period_ticks, carrier_ticks,
        )
    end
    clean_study = _statcom_build_clean_periodic_study(study, period_s)
    seed = prepare_switching_detailed_statcom(clean_study; periodic_operating_point=true)
    seed isa parentmodule(@__MODULE__).SolverUnavailableResult && return seed

    thermal_group_params, group_of_device = _statcom_thermal_groups(seed.runtime)
    props_period = [_cauer_stage_propagator(C, R, dt)^period_ticks for (C, R) in thermal_group_params]
    T_seed = _statcom_pack_thermal(seed.runtime)

    cur, ticks_prev, max_kcl_a = _statcom_eval_exact_pwm_period(seed, period_ticks, period_s, carrier_ticks)
    maps_used = 1
    T_after1 = _statcom_pack_thermal(cur.runtime)
    T_star = policy.thermal_anderson_acceleration ?
        _statcom_cauer_exact_closure(T_seed, T_after1, props_period, group_of_device) :
        T_after1
    T_flat_cur = clamp.(_statcom_flatten_thermal(T_star), 290.0, 450.0)
    x_cur = _statcom_pack_elec_ctrl_vector(cur)
    seq_cur = _statcom_pack_sequence_vec(cur.runtime.control_state.sequence)
    scales = max.(abs.(x_cur), 1.0e-3)
    template = deepcopy(cur)

    F_hist = Vector{Vector{Float64}}()
    G_hist = Vector{Vector{Float64}}()
    S_hist = Vector{Vector{Float64}}()
    aa_depth = policy.slow_state_anderson_acceleration ? 8 : 0
    nx = length(x_cur)
    u_star = (
        cur.runtime.control_state.direct_current_integral_v,
        cur.runtime.control_state.quadrature_current_integral_v,
    )

    converged = false
    iterations_used = 0
    last_abs_residual = Inf
    last_scaled_residual = Inf
    last_flips = typemax(Int)
    converged_state = cur
    best_start = seed
    best_stop = cur
    best_flips = typemax(Int)
    best_abs_residual = Inf
    best_scaled_residual = Inf
    best_iteration = 0

    for iter in 1:policy.maximum_iterations
        iterations_used = iter
        cand = deepcopy(template)
        _statcom_unpack_elec_ctrl_vector!(cand, x_cur)
        _statcom_unpack_sequence_vec!(cand.runtime.control_state.sequence, seq_cur)
        T_in = _statcom_unflatten_thermal(T_flat_cur, T_seed)
        _statcom_unpack_thermal!(cand.runtime, T_in)

        out, ticks_out, kcl_it = _statcom_eval_exact_pwm_period(cand, period_ticks, period_s, carrier_ticks)
        maps_used += 1
        max_kcl_a = max(max_kcl_a, kcl_it)
        flips = sum(sum(ticks_prev[c][l] != ticks_out[c][l] for l in 1:3) for c in eachindex(ticks_out))
        last_flips = flips

        x_in_nat = _statcom_pack_elec_ctrl_vector(cand)
        x_next = _statcom_pack_elec_ctrl_vector(out)
        seq_next = _statcom_pack_sequence_vec(out.runtime.control_state.sequence)
        T_out = _statcom_pack_thermal(out.runtime)
        T_flat_out = _statcom_flatten_thermal(T_out)
        T_target = policy.thermal_anderson_acceleration ?
            _statcom_cauer_exact_closure(T_in, T_out, props_period, group_of_device) :
            T_out
        T_flat_target = _statcom_flatten_thermal(T_target)

        f_elec = x_next .- x_in_nat
        elec_abs = maximum(abs, f_elec)
        elec_scaled = maximum(abs.(f_elec ./ scales))
        th_abs = maximum(abs, T_flat_out .- T_flat_cur)
        th_scaled = maximum(abs.((T_flat_out .- T_flat_cur) ./ max.(abs.(T_flat_cur), 1.0)))
        last_abs_residual = max(elec_abs, th_abs)
        last_scaled_residual = max(elec_scaled, th_scaled)
        converged_state = out

        better_candidate = (flips == 0 && best_flips > 0) ||
            ((flips == 0) == (best_flips == 0) && last_abs_residual < best_abs_residual)
        if better_candidate
            best_start = deepcopy(cand)
            best_stop = deepcopy(out)
            best_flips = flips
            best_abs_residual = last_abs_residual
            best_scaled_residual = last_scaled_residual
            best_iteration = iter
        end

        if last_abs_residual <= policy.absolute_state_tolerance &&
           last_scaled_residual <= policy.relative_state_tolerance &&
           flips == 0
            polish, ticks_pol, kcl_pol = _statcom_eval_exact_pwm_period(out, period_ticks, period_s, carrier_ticks)
            maps_used += 1
            max_kcl_a = max(max_kcl_a, kcl_pol)
            pol_flips = sum(sum(ticks_out[c][l] != ticks_pol[c][l] for l in 1:3) for c in eachindex(ticks_pol))
            x_pol = _statcom_pack_elec_ctrl_vector(polish)
            T_pol = _statcom_flatten_thermal(_statcom_pack_thermal(polish.runtime))
            pol_abs = max(maximum(abs, x_pol .- x_next), maximum(abs, T_pol .- T_flat_out))
            pol_scaled = max(
                maximum(abs.((x_pol .- x_next) ./ scales)),
                maximum(abs.((T_pol .- T_flat_out) ./ max.(abs.(T_flat_out), 1.0))),
            )
            if pol_flips == 0 &&
               pol_abs <= policy.absolute_state_tolerance &&
               pol_scaled <= policy.relative_state_tolerance
                last_abs_residual = pol_abs
                last_scaled_residual = pol_scaled
                converged_state = polish
                best_start = deepcopy(out)
                best_stop = deepcopy(polish)
                best_flips = 0
                best_abs_residual = pol_abs
                best_scaled_residual = pol_scaled
                best_iteration = iter
                converged = true
                break
            end
        end

        if flips == 0 && aa_depth > 0 && iter < policy.maximum_iterations
            u_star = (
                cand.runtime.control_state.direct_current_integral_v,
                cand.runtime.control_state.quadrature_current_integral_v,
            )
            return _statcom_polish_fixed_chamber_orbit!(
                cand,
                out,
                ticks_out,
                u_star,
                policy.maximum_iterations - iter,
                period_ticks,
                period_s,
                carrier_ticks,
                props_period,
                group_of_device,
                scales,
                policy;
                initial_maps_used=maps_used,
                initial_iterations_used=iter,
                initial_max_kcl_a=max_kcl_a,
                initial_best_start=best_start,
                initial_best_stop=best_stop,
                initial_best_flips=best_flips,
                initial_best_abs_residual=best_abs_residual,
                initial_best_scaled_residual=best_scaled_residual,
                initial_best_iteration=best_iteration,
            )
        end

        template = deepcopy(out)
        ticks_prev = ticks_out
        dT_target = clamp.(T_flat_target .- T_flat_cur, -30.0, 30.0)
        if aa_depth == 0
            x_cur = x_next
            seq_cur = seq_next
            T_flat_cur = clamp.(T_flat_cur .+ 0.7 .* dT_target, 290.0, 450.0)
            continue
        end
        f_slow = _statcom_slow_mode_residual(cand, out, T_flat_cur, T_flat_target)
        z_cur = vcat(x_cur, T_flat_cur)
        g_z = vcat(x_next, T_flat_cur .+ dT_target)
        push!(F_hist, f_slow)
        push!(G_hist, g_z)
        push!(S_hist, copy(seq_next))
        if length(F_hist) > aa_depth + 1
            popfirst!(F_hist)
            popfirst!(G_hist)
            popfirst!(S_hist)
        end
        m_k = length(F_hist) - 1
        if m_k == 0
            x_cur = x_next
            seq_cur = seq_next
            T_flat_cur = clamp.(T_flat_cur .+ 0.7 .* dT_target, 290.0, 450.0)
        else
            dF = hcat([F_hist[j + 1] .- F_hist[j] for j in 1:m_k]...)
            dG = hcat([G_hist[j + 1] .- G_hist[j] for j in 1:m_k]...)
            dS = hcat([S_hist[j + 1] .- S_hist[j] for j in 1:m_k]...)
            col_norms = [max(norm(dF[:, j]), 1.0e-30) for j in 1:m_k]
            dFs = dF ./ col_norms'
            Fsvd = svd(dFs)
            smax = isempty(Fsvd.S) ? 0.0 : Fsvd.S[1]
            reg = flips > 0 ? 5.0e-3 * smax : 1.0e-12 * smax
            gamma_s = zeros(m_k)
            for j in eachindex(Fsvd.S)
                s = Fsvd.S[j]
                if s > 1.0e-12 * smax
                    w = s / (s^2 + reg^2)
                    gamma_s .+= (dot(Fsvd.U[:, j], f_slow) * w) .* Fsvd.Vt[j, :]
                end
            end
            gamma = gamma_s ./ col_norms
            if sum(abs, gamma) > 15.0
                gamma .*= (15.0 / sum(abs, gamma))
            end
            z_aa = g_z .- dG * gamma
            seq_aa = seq_next .- dS * gamma
            dz_T = clamp.(z_aa[(nx + 1):end] .- T_flat_cur, -25.0, 25.0)
            z_aa = vcat(z_aa[1:nx], T_flat_cur .+ dz_T)
            beta = flips > 0 ? 0.85 : 1.0
            z_new = (1.0 - beta) .* z_cur .+ beta .* z_aa
            seq_new = (1.0 - beta) .* seq_cur .+ beta .* seq_aa
            if !all(isfinite, z_new)
                z_new = 0.5 .* z_cur .+ 0.5 .* g_z
                seq_new = 0.5 .* seq_cur .+ 0.5 .* seq_next
            end
            x_cur = z_new[1:nx]
            T_flat_cur = clamp.(z_new[(nx + 1):end], 290.0, 450.0)
            seq_cur = seq_new
        end
    end

    state_dim = length(x_cur) + length(T_flat_cur) + length(seq_cur)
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

"""Initialize a switching-detailed STATCOM onto its energized periodic steady state
using the exact sampled-PWM period map, multi-stage Cauer thermal Floquet closure,
and slow-mode coupled Anderson acceleration with mode-closed fixed-chamber polish.
"""
function prepare_switching_detailed_statcom(
    study::FACTSLCCSystems.SwitchingDetailedSTATCOMStudy,
    policy::FACTSLCCSystems.FACTSLCCPeriodicInitializationPolicy,
)
    orbit = _statcom_solve_clean_periodic_orbit(study, policy)
    orbit isa parentmodule(@__MODULE__).SolverUnavailableResult && return orbit
    orbit.converged || throw(ArgumentError(
        "STATCOM periodic initialization did not converge within $(policy.maximum_iterations) iterations on the exact sampled-PWM map (abs=$(orbit.last_abs_residual), scaled=$(orbit.last_scaled_residual), pwm_edge_flips=$(orbit.last_flips), best_scaled=$(orbit.best_scaled_residual), best_flips=$(orbit.best_flips))",
    ))

    converged_state = orbit.converged_state
    period_s = orbit.period_s
    period_ticks = orbit.period_ticks
    carrier_ticks = orbit.carrier_ticks

    # Independent first-step phase discontinuity probe on the converged orbit
    probe_a = deepcopy(converged_state)
    advance_switching_detailed_statcom!(probe_a, 1)
    probe_b, _, _ = _statcom_eval_exact_pwm_period(converged_state, period_ticks, period_s, carrier_ticks)
    advance_switching_detailed_statcom!(probe_b, 1)
    xa = _statcom_pack_elec_ctrl_vector(probe_a)
    xb = _statcom_pack_elec_ctrl_vector(probe_b)
    Ta = _statcom_flatten_thermal(_statcom_pack_thermal(probe_a.runtime))
    Tb = _statcom_flatten_thermal(_statcom_pack_thermal(probe_b.runtime))
    first_step_disc = max(
        maximum(abs.((xb .- xa) ./ max.(abs.(xa), 1.0e-3))),
        maximum(abs.((Tb .- Ta) ./ max.(abs.(Ta), 1.0))),
    )
    first_step_disc <= policy.first_step_scaled_discontinuity_tolerance || throw(ArgumentError(
        "STATCOM periodic initialization failed independent first-step phase probe (scaled discontinuity=$(first_step_disc) > $(policy.first_step_scaled_discontinuity_tolerance))",
    ))

    seeded = _statcom_transfer_periodic_state_to_study(converged_state, study)
    seeded isa parentmodule(@__MODULE__).SolverUnavailableResult && return seeded
    inventory = _statcom_periodic_state_inventory(seeded.runtime)
    state_sig = bytes2hex(sha256(join((
        study.specification.signature_sha256,
        repr(period_s),
        repr(_statcom_pack_elec_ctrl_vector(seeded)),
        repr(_statcom_pack_thermal(seeded.runtime)),
    ), '\n')))
    seeded.initialization_report = FACTSLCCSystems.FACTSLCCInitializationReport(
        :aimora_facts_lcc_initialization_report_v1,
        :converged,
        :periodic_anderson_cauer_exact_pwm,
        period_s,
        orbit.iterations_used,
        orbit.state_dim,
        orbit.last_abs_residual,
        orbit.last_scaled_residual,
        first_step_disc,
        orbit.max_kcl_a,
        inventory,
        state_sig,
        String[],
    )
    return seeded
end

