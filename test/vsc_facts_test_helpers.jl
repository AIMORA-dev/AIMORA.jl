using LinearAlgebra
using Serialization

if !@isdefined(_vsc_facts_test_shared_dc_study)

function _vsc_facts_test_statcom_transformer(provenance, fixed_step_s)
    transformers = AIMORA.TransformerApparatus
    phases = [:phase_a, :phase_b, :phase_c]
    source = transformers.TransformerSourceRecord(
        :aimora_generic_statcom_coupling_transformer,
        repeat("8", 64),
        provenance,
    )
    connection = transformers.TransformerConnectionTopology(
        node_order=[
            :converter_a, :converter_b, :converter_c,
            :grid_a, :grid_b, :grid_c,
        ],
        node_phase=vcat(phases, phases),
        coil_order=[
            :converter_coil_a, :converter_coil_b, :converter_coil_c,
            :grid_coil_a, :grid_coil_b, :grid_coil_c,
        ],
        winding_order=[:converter_winding, :grid_winding],
        phase_order=phases,
        coil_winding=vcat(fill(:converter_winding, 3), fill(:grid_winding, 3)),
        coil_phase=vcat(phases, phases),
        incidence=Matrix{Float64}(I, 6, 6),
        vector_group="Yy0",
    )
    inductance_h = 20.0e-3 .* Matrix{Float64}(I, 6, 6)
    for phase in 1:3
        inductance_h[phase, phase + 3] = 18.0e-3
        inductance_h[phase + 3, phase] = 18.0e-3
    end
    model = transformers.LowFrequencyTransformerModel(
        transformers.TransformerTerminalMatrices(
            0.20 .* Matrix{Float64}(I, 6, 6),
            inductance_h;
            capacitance_f=1.0e-9 .* Matrix{Float64}(I, 6, 6),
            conductance_s=1.0e-6 .* Matrix{Float64}(I, 6, 6),
        ),
    )
    specification = transformers.TransformerApparatusSpecification(
        :statcom_coupling_transformer,
        transformers.LowFrequencyTerminalTier,
        connection,
        model,
        transformers.TransformerRuntimeSettings(
            timestep_s=fixed_step_s,
            initialization_frequency_hz=50.0,
        );
        phase_count=3,
        rated_power_va=50_000.0,
        rated_voltage_v=400.0,
        rated_frequency_hz=50.0,
        sources=[source],
        uncertainty="exact AIMORA-authored generic coupling matrix",
        validity_domain="finite three-phase switching-detailed STATCOM test apparatus",
    )
    source_peak = 400.0 * sqrt(2.0 / 3.0)
    voltage = [source_peak * cos(-2pi * (phase - 1) / 3) for phase in 1:3]
    derivative = [
        -2pi * 50.0 * source_peak * sin(-2pi * (phase - 1) / 3)
        for phase in 1:3
    ]
    node_voltage = vcat(voltage, voltage)
    node_voltage_derivative = vcat(derivative, derivative)
    return transformers.prepare_transformer_apparatus(
        specification;
        initial_node_voltage_v=node_voltage,
        initial_node_voltage_derivative_v_per_s=node_voltage_derivative,
        initial_coil_current_derivative_a_per_s=inductance_h \ node_voltage,
    )
end

function _vsc_facts_test_statcom_study(;
    stop_time_s=1.0e-3,
    fixed_step_s=5.0e-6,
    with_events=false,
    periodic_equilibrium=false,
)
    systems = AIMORA.FACTSLCCSystems
    core = AIMORA.StudyCore
    vsc = AIMORA.SwitchDetailedVSC
    provenance = core.ParameterProvenance(
        "AIMORA generic switching-detailed STATCOM",
        "SI",
        "identity",
        "synthetic bounded parameters",
        "finite three-phase transformer-coupled STATCOM domain",
        core.PhysicalModelParameter,
    )
    semiconductor = AIMORA.ConverterSystems.DetailedConverterSemiconductorParameters(;
        controlled_on_conductance_s=20.0,
        freewheel_on_conductance_s=20.0,
        recovered_charge_lifetime_s=100.0e-6,
        turn_off_tail_time_s=100.0e-6,
        switching_energy_current_domain_maximum_a=20_000.0,
        switching_energy_blocking_voltage_domain_maximum_v=1_000.0,
        thermal_resistance_k_per_w=(0.001, 0.004),
        provenance,
    )
    parameters = vsc.ExtendedVSCParameters(
        controller=vsc.ExtendedVSCControlParameters(
            control_period_s=50.0e-6,
            control_delay_s=5.0e-6,
            provenance=provenance,
        ),
        filter=vsc.ExtendedVSCFilterParameters(
            family=vsc.SeriesLFilter,
            converter_resistance_ohm=0.10,
            converter_inductance_h=2.0e-3,
            provenance=provenance,
        ),
        wire_form=vsc.ThreeWireForm,
        protection=vsc.ExtendedVSCProtectionParameters(
            ac_overcurrent_a=500.0,
            dc_undervoltage_v=300.0,
            dc_overvoltage_v=1_200.0,
            minimum_phase_rms_voltage_v=100.0,
            maximum_phase_rms_voltage_v=500.0,
            provenance=provenance,
        ),
        scenario=vsc.ExtendedVSCScenarioParameters(
            negative_sequence_voltage_ratio=0.0,
            harmonic_orders=(),
            harmonic_voltage_ratios=(),
            fault_start_s=0.1e-3,
            fault_end_s=0.2e-3,
            fault_voltage_factor=1.0,
            dc_sag_start_s=0.3e-3,
            dc_sag_end_s=0.4e-3,
            dc_sag_factor=1.0,
            block_time_s=0.5e-3,
            restart_time_s=0.6e-3,
            island_start_s=0.7e-3,
            reconnect_time_s=0.8e-3,
            end_time_s=stop_time_s,
            provenance=provenance,
        ),
        frequency_hz=50.0,
        rated_power_va=50_000.0,
        grid_line_line_rms_v=400.0,
        grid_source_resistance_ohm=0.20,
        grid_load_resistance_ohm=40.0,
        dc_source_voltage_v=800.0,
        dc_source_resistance_ohm=0.50,
        dc_link_capacitance_f=5.0e-3,
        current_limit_a=250.0,
        carrier_frequency_hz=5.0e3,
        scheduler_tick_s=5.0e-6,
        timestep_s=fixed_step_s,
        commutation_dead_time_s=5.0e-6,
        minimum_gate_pulse_width_s=5.0e-6,
    )
    request = vsc.ExtendedVSCPlantRequest(
        valid_until_s=stop_time_s,
        available_active_power_w=50_000.0,
        active_power_reference_w=periodic_equilibrium ? 0.0 : 2_000.0,
        reactive_power_reference_var=periodic_equilibrium ? 0.0 : 8_000.0,
        voltage_reference_v=400.0 * sqrt(2.0 / 3.0),
        active_power_ramp_w_per_s=1.0e9,
        reactive_power_ramp_var_per_s=1.0e9,
        provenance=provenance,
    )
    transformer = _vsc_facts_test_statcom_transformer(provenance, fixed_step_s)
    events = with_events ? (
        systems.FACTSLCCEventCommand(
            :statcom_q_step,
            systems.FACTSLCCReferenceStep,
            0.4e-3,
            :reactive_power_reference;
            value=-4_000.0,
        ),
        systems.FACTSLCCEventCommand(
            :statcom_block,
            systems.FACTSLCCBlock,
            0.6e-3,
            :statcom,
        ),
        systems.FACTSLCCEventCommand(
            :statcom_deblock,
            systems.FACTSLCCDeblock,
            0.8e-3,
            :statcom;
            reference_identity=:statcom_block,
        ),
    ) : ()
    signatures = systems.detailed_statcom_constituent_signatures(
        semiconductor,
        parameters,
        transformer,
    )
    specification = systems.FACTSLCCSystemSpecification(
        :generic_switching_detailed_statcom,
        systems.FACTSLCCSystemSelection(
            systems.TwoLevelStaticSynchronousCompensatorSystem,
        ),
        (
            systems.FACTSLCCPortDefinition(
                :ac_bus,
                systems.AlternatingCurrentSystemPort,
                (1, 2, 3, 0);
                voltage_orientation="phase to neutral in a-b-c order",
            ),
        ),
        signatures,
        systems.FACTSLCCRatedBases(400.0, 800.0, 250.0, 50_000.0, 50.0),
        systems.FACTSLCCTimingParameters(
            fixed_step_s=fixed_step_s,
            control_period_s=parameters.controller.control_period_s,
            firing_frequency_hz=parameters.frequency_hz,
            carrier_frequency_hz=parameters.carrier_frequency_hz,
            command_delay_s=parameters.controller.control_delay_s,
            minimum_pulse_s=parameters.minimum_gate_pulse_width_s,
        ),
        (),
        (provenance,),
        core.ModelValidityDomain(
            :generic_switching_detailed_statcom;
            description="finite transformer-coupled switching-detailed STATCOM domain",
        );
        event_commands=events,
    )
    return systems.SwitchingDetailedSTATCOMStudy(
        specification;
        source_phase_peak_voltage_v=400.0 * sqrt(2.0 / 3.0),
        source_resistance_ohm=0.20,
        background_load_resistance_ohm=40.0,
        vsc_parameters=parameters,
        plant_request=request,
        coupling_transformer=transformer,
        detailed_semiconductor=semiconductor,
        stop_time_s,
    )
end

function _vsc_facts_test_sssc_transformer(
    provenance,
    fixed_step_s;
    identity=:sssc_injection_transformer,
)
    transformers = AIMORA.TransformerApparatus
    phases = [:phase_a, :phase_b, :phase_c]
    source = transformers.TransformerSourceRecord(
        Symbol(:aimora_generic_, identity),
        repeat("a", 64),
        provenance,
    )
    connection = transformers.TransformerConnectionTopology(
        node_order=[
            :converter_a, :converter_b, :converter_c,
            :sending_a, :sending_b, :sending_c,
            :receiving_a, :receiving_b, :receiving_c,
        ],
        node_phase=vcat(phases, phases, phases),
        coil_order=[
            :converter_coil_a, :converter_coil_b, :converter_coil_c,
            :series_coil_a, :series_coil_b, :series_coil_c,
        ],
        winding_order=[:converter_winding, :series_winding],
        phase_order=phases,
        coil_winding=vcat(fill(:converter_winding, 3), fill(:series_winding, 3)),
        coil_phase=vcat(phases, phases),
        incidence=[
            1.0 0.0 0.0 0.0 0.0 0.0
            0.0 1.0 0.0 0.0 0.0 0.0
            0.0 0.0 1.0 0.0 0.0 0.0
            0.0 0.0 0.0 1.0 0.0 0.0
            0.0 0.0 0.0 0.0 1.0 0.0
            0.0 0.0 0.0 0.0 0.0 1.0
            0.0 0.0 0.0 -1.0 0.0 0.0
            0.0 0.0 0.0 0.0 -1.0 0.0
            0.0 0.0 0.0 0.0 0.0 -1.0
        ],
        vector_group="Yy0_series",
    )
    inductance_h = 20.0e-3 .* Matrix{Float64}(I, 6, 6)
    for phase in 1:3
        inductance_h[phase, phase + 3] = 18.0e-3
        inductance_h[phase + 3, phase] = 18.0e-3
    end
    model = transformers.LowFrequencyTransformerModel(
        transformers.TransformerTerminalMatrices(
            0.20 .* Matrix{Float64}(I, 6, 6),
            inductance_h;
            capacitance_f=1.0e-9 .* Matrix{Float64}(I, 6, 6),
            conductance_s=1.0e-6 .* Matrix{Float64}(I, 6, 6),
        ),
    )
    specification = transformers.TransformerApparatusSpecification(
        identity,
        transformers.LowFrequencyTerminalTier,
        connection,
        model,
        transformers.TransformerRuntimeSettings(
            timestep_s=fixed_step_s,
            initialization_frequency_hz=50.0,
        );
        phase_count=3,
        rated_power_va=50_000.0,
        rated_voltage_v=400.0,
        rated_frequency_hz=50.0,
        sources=[source],
        uncertainty="exact AIMORA-authored generic series-injection coupling matrix",
        validity_domain="finite three-phase switching-detailed series-injection test apparatus",
    )
    source_peak = 400.0 * sqrt(2.0 / 3.0)
    voltage = [source_peak * cos(-2pi * (phase - 1) / 3) for phase in 1:3]
    derivative = [
        -2pi * 50.0 * source_peak * sin(-2pi * (phase - 1) / 3)
        for phase in 1:3
    ]
    node_voltage = vcat(zeros(3), voltage, voltage)
    node_voltage_derivative = vcat(zeros(3), derivative, derivative)
    return transformers.prepare_transformer_apparatus(
        specification;
        initial_node_voltage_v=node_voltage,
        initial_node_voltage_derivative_v_per_s=node_voltage_derivative,
        initial_coil_current_derivative_a_per_s=zeros(6),
    )
end

function _vsc_facts_test_sssc_study(;
    stop_time_s=1.0e-3,
    fixed_step_s=5.0e-6,
    island_start_s=0.7e-3,
    reconnect_time_s=0.8e-3,
    scenario_end_time_s=stop_time_s,
    scheduler_tick_s=fixed_step_s,
    control_period_s=max(50.0e-6, 5.0 * scheduler_tick_s),
    control_delay_s=scheduler_tick_s,
    carrier_frequency_hz=min(5.0e3, 1.0 / (40.0 * scheduler_tick_s)),
    commutation_dead_time_s=scheduler_tick_s,
    minimum_gate_pulse_width_s=scheduler_tick_s,
)
    systems = AIMORA.FACTSLCCSystems
    core = AIMORA.StudyCore
    vsc = AIMORA.SwitchDetailedVSC
    provenance = core.ParameterProvenance(
        "AIMORA generic switching-detailed SSSC",
        "SI",
        "identity",
        "synthetic bounded parameters",
        "finite three-phase transformer-coupled SSSC domain",
        core.PhysicalModelParameter,
    )
    semiconductor = AIMORA.ConverterSystems.DetailedConverterSemiconductorParameters(;
        controlled_on_conductance_s=20.0,
        freewheel_on_conductance_s=20.0,
        recovered_charge_lifetime_s=100.0e-6,
        turn_off_tail_time_s=100.0e-6,
        switching_energy_current_domain_maximum_a=20_000.0,
        switching_energy_blocking_voltage_domain_maximum_v=1_000.0,
        thermal_resistance_k_per_w=(0.001, 0.004),
        provenance,
    )
    parameters = vsc.ExtendedVSCParameters(
        controller=vsc.ExtendedVSCControlParameters(
            control_period_s=control_period_s,
            control_delay_s=control_delay_s,
            provenance=provenance,
        ),
        filter=vsc.ExtendedVSCFilterParameters(
            family=vsc.SeriesLFilter,
            converter_resistance_ohm=0.10,
            converter_inductance_h=2.0e-3,
            provenance=provenance,
        ),
        wire_form=vsc.ThreeWireForm,
        protection=vsc.ExtendedVSCProtectionParameters(
            ac_overcurrent_a=500.0,
            dc_undervoltage_v=300.0,
            dc_overvoltage_v=1_200.0,
            minimum_phase_rms_voltage_v=100.0,
            maximum_phase_rms_voltage_v=500.0,
            provenance=provenance,
        ),
        scenario=vsc.ExtendedVSCScenarioParameters(
            negative_sequence_voltage_ratio=0.0,
            harmonic_orders=(),
            harmonic_voltage_ratios=(),
            fault_start_s=0.1e-3,
            fault_end_s=0.2e-3,
            fault_voltage_factor=1.0,
            dc_sag_start_s=0.3e-3,
            dc_sag_end_s=0.4e-3,
            dc_sag_factor=1.0,
            block_time_s=0.5e-3,
            restart_time_s=0.6e-3,
            island_start_s=island_start_s,
            reconnect_time_s=reconnect_time_s,
            end_time_s=scenario_end_time_s,
            provenance=provenance,
        ),
        frequency_hz=50.0,
        rated_power_va=50_000.0,
        grid_line_line_rms_v=400.0,
        grid_source_resistance_ohm=0.20,
        grid_load_resistance_ohm=10.0,
        dc_source_voltage_v=800.0,
        dc_source_resistance_ohm=0.50,
        dc_link_capacitance_f=5.0e-3,
        current_limit_a=250.0,
        carrier_frequency_hz=carrier_frequency_hz,
        scheduler_tick_s=scheduler_tick_s,
        timestep_s=fixed_step_s,
        commutation_dead_time_s=commutation_dead_time_s,
        minimum_gate_pulse_width_s=minimum_gate_pulse_width_s,
    )
    request = vsc.ExtendedVSCPlantRequest(
        valid_until_s=stop_time_s,
        available_active_power_w=50_000.0,
        active_power_reference_w=2_000.0,
        reactive_power_reference_var=6_000.0,
        voltage_reference_v=400.0 * sqrt(2.0 / 3.0),
        active_power_ramp_w_per_s=1.0e9,
        reactive_power_ramp_var_per_s=1.0e9,
        provenance=provenance,
    )
    transformer = _vsc_facts_test_sssc_transformer(provenance, fixed_step_s)
    signatures = systems.detailed_sssc_constituent_signatures(
        semiconductor,
        parameters,
        transformer,
    )
    specification = systems.FACTSLCCSystemSpecification(
        :generic_switching_detailed_sssc,
        systems.FACTSLCCSystemSelection(
            systems.TwoLevelStaticSynchronousSeriesCompensatorSystem,
        ),
        (
            systems.FACTSLCCPortDefinition(
                :sending_ac,
                systems.AlternatingCurrentSystemPort,
                (1, 2, 3, 0);
                voltage_orientation="sending phase to neutral in a-b-c order",
            ),
            systems.FACTSLCCPortDefinition(
                :receiving_ac,
                systems.AlternatingCurrentSystemPort,
                (4, 5, 6, 0);
                voltage_orientation="receiving phase to neutral in a-b-c order",
            ),
        ),
        signatures,
        systems.FACTSLCCRatedBases(400.0, 800.0, 250.0, 50_000.0, 50.0),
        systems.FACTSLCCTimingParameters(
            fixed_step_s=fixed_step_s,
            control_period_s=parameters.controller.control_period_s,
            firing_frequency_hz=parameters.frequency_hz,
            carrier_frequency_hz=parameters.carrier_frequency_hz,
            command_delay_s=parameters.controller.control_delay_s,
            minimum_pulse_s=parameters.minimum_gate_pulse_width_s,
        ),
        (),
        (provenance,),
        core.ModelValidityDomain(
            :generic_switching_detailed_sssc;
            description="finite transformer-coupled switching-detailed SSSC domain",
        ),
    )
    return systems.SwitchingDetailedSSSCStudy(
        specification;
        source_phase_peak_voltage_v=400.0 * sqrt(2.0 / 3.0),
        source_resistance_ohm=0.20,
        load_resistance_ohm=10.0,
        load_inductance_h=20.0e-3,
        vsc_parameters=parameters,
        plant_request=request,
        injection_transformer=transformer,
        detailed_semiconductor=semiconductor,
        stop_time_s,
    )
end

function _vsc_facts_test_shared_dc_study(
    family;
    stop_time_s=1.0e-3,
    fixed_step_s=5.0e-6,
    island_start_s=0.7e-3,
    reconnect_time_s=0.8e-3,
    scenario_end_time_s=stop_time_s,
    scheduler_tick_s=fixed_step_s,
    control_period_s=max(50.0e-6, 5.0 * scheduler_tick_s),
    control_delay_s=scheduler_tick_s,
    carrier_frequency_hz=min(5.0e3, 1.0 / (40.0 * scheduler_tick_s)),
    commutation_dead_time_s=scheduler_tick_s,
    minimum_gate_pulse_width_s=scheduler_tick_s,
)
    systems = AIMORA.FACTSLCCSystems
    core = AIMORA.StudyCore
    vsc = AIMORA.SwitchDetailedVSC
    provenance = core.ParameterProvenance(
        "AIMORA generic shared-DC switching-detailed VSC FACTS system",
        "SI",
        "identity",
        "synthetic bounded parameters",
        "finite three-phase transformer-coupled shared-DC VSC FACTS domain",
        core.PhysicalModelParameter,
    )
    parameters = vsc.ExtendedVSCParameters(
        controller=vsc.ExtendedVSCControlParameters(
            control_period_s=control_period_s,
            control_delay_s=control_delay_s,
            provenance=provenance,
        ),
        filter=vsc.ExtendedVSCFilterParameters(
            family=vsc.SeriesLFilter,
            converter_resistance_ohm=0.10,
            converter_inductance_h=2.0e-3,
            provenance=provenance,
        ),
        wire_form=vsc.ThreeWireForm,
        protection=vsc.ExtendedVSCProtectionParameters(
            ac_overcurrent_a=1_000.0,
            dc_undervoltage_v=200.0,
            dc_overvoltage_v=1_400.0,
            minimum_phase_rms_voltage_v=50.0,
            maximum_phase_rms_voltage_v=600.0,
            provenance=provenance,
        ),
        scenario=vsc.ExtendedVSCScenarioParameters(
            negative_sequence_voltage_ratio=0.0,
            harmonic_orders=(),
            harmonic_voltage_ratios=(),
            fault_start_s=0.1e-3,
            fault_end_s=0.2e-3,
            fault_voltage_factor=1.0,
            dc_sag_start_s=0.3e-3,
            dc_sag_end_s=0.4e-3,
            dc_sag_factor=1.0,
            block_time_s=0.5e-3,
            restart_time_s=0.6e-3,
            island_start_s=island_start_s,
            reconnect_time_s=reconnect_time_s,
            end_time_s=scenario_end_time_s,
            provenance=provenance,
        ),
        frequency_hz=50.0,
        rated_power_va=50_000.0,
        grid_line_line_rms_v=400.0,
        grid_source_resistance_ohm=0.20,
        grid_load_resistance_ohm=10.0,
        dc_source_voltage_v=800.0,
        dc_source_resistance_ohm=0.50,
        dc_link_capacitance_f=5.0e-3,
        current_limit_a=500.0,
        carrier_frequency_hz=carrier_frequency_hz,
        scheduler_tick_s=scheduler_tick_s,
        timestep_s=fixed_step_s,
        commutation_dead_time_s=commutation_dead_time_s,
        minimum_gate_pulse_width_s=minimum_gate_pulse_width_s,
    )
    semiconductor = AIMORA.ConverterSystems.DetailedConverterSemiconductorParameters(;
        controlled_on_conductance_s=20.0,
        freewheel_on_conductance_s=20.0,
        recovered_charge_lifetime_s=100.0e-6,
        turn_off_tail_time_s=100.0e-6,
        snubber_resistance_ohm=parameters.snubber_resistance_ohm,
        snubber_capacitance_f=parameters.snubber_capacitance_f,
        switching_energy_current_domain_maximum_a=40_000.0,
        switching_energy_blocking_voltage_domain_maximum_v=1_000.0,
        thermal_resistance_k_per_w=(0.001, 0.004),
        provenance,
    )
    make_unit(id, placement, xfmr, p_ref, q_ref) = systems.SwitchingDetailedVSCFACTSUnit(
        id,
        placement;
        vsc_parameters=parameters,
        plant_request=vsc.ExtendedVSCPlantRequest(
            valid_until_s=stop_time_s,
            available_active_power_w=50_000.0,
            active_power_reference_w=p_ref,
            reactive_power_reference_var=q_ref,
            voltage_reference_v=400.0 * sqrt(2.0 / 3.0),
            active_power_ramp_w_per_s=1.0e9,
            reactive_power_ramp_var_per_s=1.0e9,
            provenance=provenance,
        ),
        transformer=xfmr,
        detailed_semiconductor=semiconductor,
    )
    if family === systems.TwoLevelUnifiedPowerFlowControllerSystem
        units = (
            make_unit(:upfc_shunt_vsc, systems.ShuntVSCFACTSPlacement,
                _vsc_facts_test_statcom_transformer(provenance, fixed_step_s), 1_000.0, 3_000.0),
            make_unit(:upfc_series_vsc, systems.SeriesVSCFACTSPlacement,
                _vsc_facts_test_sssc_transformer(provenance, fixed_step_s; identity=:upfc_series_injection_transformer), 2_000.0, 4_000.0),
        )
        ports = (
            systems.FACTSLCCPortDefinition(:sending_ac, systems.AlternatingCurrentSystemPort, (1, 2, 3, 0); voltage_orientation="sending phase to neutral in a-b-c order"),
            systems.FACTSLCCPortDefinition(:receiving_ac, systems.AlternatingCurrentSystemPort, (4, 5, 6, 0); voltage_orientation="receiving phase to neutral in a-b-c order"),
        )
        signatures = systems.detailed_upfc_constituent_signatures(units)
        identity = :generic_switching_detailed_upfc
    else
        units = (
            make_unit(:ipfc_line_1_series_vsc, systems.SeriesVSCFACTSPlacement,
                _vsc_facts_test_sssc_transformer(provenance, fixed_step_s; identity=:ipfc_line_1_injection_transformer), 1_500.0, 3_000.0),
            make_unit(:ipfc_line_2_series_vsc, systems.SeriesVSCFACTSPlacement,
                _vsc_facts_test_sssc_transformer(provenance, fixed_step_s; identity=:ipfc_line_2_injection_transformer), -1_500.0, -3_000.0),
        )
        ports = (
            systems.FACTSLCCPortDefinition(:sending_ac, systems.AlternatingCurrentSystemPort, (1, 2, 3, 0); voltage_orientation="common sending phase to neutral in a-b-c order"),
            systems.FACTSLCCPortDefinition(:receiving_ac_line_1, systems.AlternatingCurrentSystemPort, (4, 5, 6, 0); voltage_orientation="line-1 receiving phase to neutral in a-b-c order"),
            systems.FACTSLCCPortDefinition(:receiving_ac_line_2, systems.AlternatingCurrentSystemPort, (7, 8, 9, 0); voltage_orientation="line-2 receiving phase to neutral in a-b-c order"),
        )
        signatures = systems.detailed_ipfc_constituent_signatures(units)
        identity = :generic_switching_detailed_two_line_ipfc
    end
    specification = systems.FACTSLCCSystemSpecification(
        identity,
        systems.FACTSLCCSystemSelection(family),
        ports,
        signatures,
        systems.FACTSLCCRatedBases(400.0, 800.0, 500.0, 50_000.0, 50.0),
        systems.FACTSLCCTimingParameters(
            fixed_step_s=fixed_step_s,
            control_period_s=parameters.controller.control_period_s,
            firing_frequency_hz=parameters.frequency_hz,
            carrier_frequency_hz=parameters.carrier_frequency_hz,
            command_delay_s=parameters.controller.control_delay_s,
            minimum_pulse_s=parameters.minimum_gate_pulse_width_s,
        ),
        (),
        (provenance,),
        core.ModelValidityDomain(
            identity;
            description="finite transformer-coupled switching-detailed shared-DC VSC FACTS domain",
        ),
    )
    if family === systems.TwoLevelUnifiedPowerFlowControllerSystem
        return systems.SwitchingDetailedUPFCStudy(
            specification;
            source_phase_peak_voltage_v=400.0 * sqrt(2.0 / 3.0),
            source_resistance_ohm=0.20,
            load_resistance_ohm=10.0,
            load_inductance_h=20.0e-3,
            units,
            stop_time_s,
        )
    end
    return systems.SwitchingDetailedIPFCStudy(
        specification;
        source_phase_peak_voltage_v=400.0 * sqrt(2.0 / 3.0),
        source_resistance_ohm=0.20,
        line_load_resistance_ohm=(10.0, 12.0),
        line_load_inductance_h=(20.0e-3, 25.0e-3),
        units,
        stop_time_s,
    )
end

end # !@isdefined(_vsc_facts_test_shared_dc_study)
