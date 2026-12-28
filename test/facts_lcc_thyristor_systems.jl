function _facts_lcc_test_provenance(description::AbstractString="AIMORA FACTS/LCC test parameters")
    return AIMORA.StudyCore.ParameterProvenance(
        String(description),
        "SI",
        "identity",
        "synthetic deterministic test data",
        "finite three-phase switching-detailed FACTS/LCC test domain",
        AIMORA.StudyCore.PhysicalModelParameter,
    )
end

function _facts_lcc_test_semiconductor(provenance)
    return AIMORA.ConverterSystems.DetailedConverterSemiconductorParameters(;
        recovered_charge_lifetime_s=100.0e-6,
        turn_off_tail_time_s=100.0e-6,
        switching_energy_blocking_voltage_domain_maximum_v=1_200.0,
        provenance,
    )
end

function _facts_lcc_test_shunt_study(
    family;
    fixed_step_s=10.0e-6,
    stop_time_s=15.0e-3,
    event_commands=(),
)
    facts = AIMORA.FACTSLCCSystems
    core = AIMORA.StudyCore
    provenance = _facts_lcc_test_provenance("AIMORA shunt compensator test")
    semiconductor = _facts_lcc_test_semiconductor(provenance)
    has_tcr = family in (
        facts.ThyristorControlledReactorSystem,
        facts.StaticVarCompensatorSystem,
    )
    has_tsc = family in (
        facts.ThyristorSwitchedCapacitorSystem,
        facts.StaticVarCompensatorSystem,
    )
    tcr = has_tcr ? facts.ThyristorControlledReactorParameters(
        resistance_ohm=1.0,
        inductance_h=50.0e-3,
        firing_angle_rad=2pi / 3,
        provenance=provenance,
    ) : nothing
    tsc = has_tsc ? facts.ThyristorSwitchedCapacitorParameters(
        resistance_ohm=1.0,
        damping_inductance_h=1.0e-3,
        capacitance_f=100.0e-6,
        connection_angle_rad=pi / 2,
        provenance=provenance,
    ) : nothing
    signatures = String[
        facts.detailed_shunt_compensator_valve_signatures(semiconductor, family)...,
    ]
    has_tcr && push!(signatures, "three_phase_series_reactor")
    has_tsc && push!(signatures, "three_phase_series_capacitor")
    specification = facts.FACTSLCCSystemSpecification(
        Symbol("test_shunt_", lowercase(string(family))),
        facts.FACTSLCCSystemSelection(family),
        (
            facts.FACTSLCCPortDefinition(
                :ac_bus,
                facts.AlternatingCurrentSystemPort,
                (1, 2, 3, 0);
                voltage_orientation="phase to neutral in a-b-c order",
            ),
        ),
        Tuple(signatures),
        facts.FACTSLCCRatedBases(400.0, 1.0, 100.0, 40_000.0, 50.0),
        facts.FACTSLCCTimingParameters(
            fixed_step_s=fixed_step_s,
            control_period_s=100.0e-6,
            firing_frequency_hz=50.0,
            minimum_pulse_s=20.0e-6,
        ),
        (),
        (provenance,),
        core.ModelValidityDomain(
            :test_facts_shunt_domain;
            description="finite three-phase switching-detailed shunt compensator test domain",
        );
        event_commands=event_commands,
    )
    return facts.SwitchingDetailedShuntCompensatorStudy(
        specification;
        source_phase_peak_voltage_v=400.0 * sqrt(2.0 / 3.0),
        source_frequency_hz=50.0,
        source_resistance_ohm=0.5,
        tcr,
        tsc,
        detailed_semiconductor=semiconductor,
        stop_time_s=stop_time_s,
    )
end

function _facts_lcc_test_tcsc_study(;
    fixed_step_s=10.0e-6,
    stop_time_s=20.0e-3,
    event_commands=(),
    uncertainty_alternative=nothing,
)
    facts = AIMORA.FACTSLCCSystems
    core = AIMORA.StudyCore
    provenance = _facts_lcc_test_provenance("AIMORA TCSC test")
    semiconductor = _facts_lcc_test_semiconductor(provenance)
    capacitance_f = uncertainty_alternative === nothing ? 200.0e-6 :
        facts.facts_lcc_uncertain_parameter_value(
            uncertainty_alternative,
            :tcsc,
            :capacitance_f,
        )
    tcsc = facts.ThyristorControlledSeriesCapacitorParameters(
        capacitance_f=capacitance_f,
        reactor_resistance_ohm=0.2,
        reactor_inductance_h=2.0e-3,
        firing_angle_rad=2pi / 3,
        provenance=provenance,
    )
    signatures = facts.detailed_series_compensator_valve_signatures(semiconductor)
    specification = facts.FACTSLCCSystemSpecification(
        :test_switching_detailed_tcsc,
        facts.FACTSLCCSystemSelection(
            facts.ThyristorControlledSeriesCapacitorSystem,
        ),
        (
            facts.FACTSLCCPortDefinition(
                :sending_ac,
                facts.AlternatingCurrentSystemPort,
                (1, 2, 3, 0);
                voltage_orientation="sending phase to neutral in a-b-c order",
            ),
            facts.FACTSLCCPortDefinition(
                :receiving_ac,
                facts.AlternatingCurrentSystemPort,
                (4, 5, 6, 0);
                voltage_orientation="receiving phase to neutral in a-b-c order",
            ),
        ),
        (signatures..., "three_phase_series_capacitor", "three_phase_tcsc_reactor"),
        facts.FACTSLCCRatedBases(400.0, 1.0, 100.0, 40_000.0, 50.0),
        facts.FACTSLCCTimingParameters(
            fixed_step_s=fixed_step_s,
            control_period_s=100.0e-6,
            firing_frequency_hz=50.0,
            minimum_pulse_s=20.0e-6,
        ),
        (),
        (provenance,),
        core.ModelValidityDomain(
            :test_facts_tcsc_domain;
            description="finite three-phase switching-detailed TCSC test domain",
        );
        event_commands=event_commands,
        uncertainty_alternatives=uncertainty_alternative === nothing ? () :
            (uncertainty_alternative,),
    )
    return facts.SwitchingDetailedSeriesCompensatorStudy(
        specification;
        source_phase_peak_voltage_v=400.0 * sqrt(2.0 / 3.0),
        source_frequency_hz=50.0,
        source_resistance_ohm=0.5,
        load_resistance_ohm=10.0,
        load_inductance_h=20.0e-3,
        tcsc=tcsc,
        detailed_semiconductor=semiconductor,
        stop_time_s=stop_time_s,
    )
end

function _facts_lcc_test_phase_shifter_transformers(provenance, fixed_step_s)
    ta = AIMORA.TransformerApparatus
    phases = [:phase_a, :phase_b, :phase_c]
    source_peak = 400.0 * sqrt(2.0 / 3.0)
    omega = 2pi * 50.0
    sending_v = [source_peak * sin(-2pi * (phase - 1) / 3) for phase in 1:3]
    sending_dv = [omega * source_peak * cos(-2pi * (phase - 1) / 3) for phase in 1:3]

    exc_source = ta.TransformerSourceRecord(:test_qps_excitation, repeat("a", 64), provenance)
    exc_conn = ta.TransformerConnectionTopology(
        node_order=[
            :send_a, :send_b, :send_c,
            :lead_a, :lead_b, :lead_c,
            :lag_a, :lag_b, :lag_c,
        ],
        node_phase=vcat(phases, phases, phases),
        coil_order=[
            :send_coil_a, :send_coil_b, :send_coil_c,
            :lead_coil_a, :lead_coil_b, :lead_coil_c,
            :lag_coil_a, :lag_coil_b, :lag_coil_c,
        ],
        winding_order=[:sending_winding, :lead_tap_winding, :lag_tap_winding],
        phase_order=phases,
        coil_winding=vcat(
            fill(:sending_winding, 3),
            fill(:lead_tap_winding, 3),
            fill(:lag_tap_winding, 3),
        ),
        coil_phase=vcat(phases, phases, phases),
        incidence=Matrix{Float64}(I, 9, 9),
        vector_group="Yy0d1",
    )
    exc_L = zeros(Float64, 9, 9)
    for phase in 1:3
        exc_L[phase, phase] = 40.0e-3
        exc_L[3 + phase, 3 + phase] = 10.0e-3
        exc_L[6 + phase, 6 + phase] = 10.0e-3
        b_phase = mod1(phase + 1, 3)
        c_phase = mod1(phase + 2, 3)
        m_quad = 0.15 * 0.90 * sqrt(40.0e-3 * 10.0e-3) / sqrt(3.0)
        exc_L[c_phase, 3 + phase] = m_quad
        exc_L[3 + phase, c_phase] = m_quad
        exc_L[b_phase, 3 + phase] = -m_quad
        exc_L[3 + phase, b_phase] = -m_quad
        exc_L[c_phase, 6 + phase] = -m_quad
        exc_L[6 + phase, c_phase] = -m_quad
        exc_L[b_phase, 6 + phase] = m_quad
        exc_L[6 + phase, b_phase] = m_quad
    end
    exc_spec = ta.TransformerApparatusSpecification(
        :test_qps_excitation,
        ta.LowFrequencyTerminalTier,
        exc_conn,
        ta.LowFrequencyTransformerModel(
            ta.TransformerTerminalMatrices(
                0.20 .* Matrix{Float64}(I, 9, 9),
                exc_L;
                capacitance_f=1.0e-9 .* Matrix{Float64}(I, 9, 9),
                conductance_s=1.0e-6 .* Matrix{Float64}(I, 9, 9),
            ),
        ),
        ta.TransformerRuntimeSettings(
            timestep_s=fixed_step_s,
            initialization_frequency_hz=50.0,
        );
        phase_count=3,
        rated_power_va=50_000.0,
        rated_voltage_v=400.0,
        rated_frequency_hz=50.0,
        sources=[exc_source],
        uncertainty="exact quadrature excitation coupling matrix",
        validity_domain="finite three-phase quadrature phase-shifter excitation domain",
    )
    lead_v = [0.15 * (sending_v[mod1(p - 1, 3)] - sending_v[mod1(p + 1, 3)]) / sqrt(3.0) for p in 1:3]
    lead_dv = [0.15 * (sending_dv[mod1(p - 1, 3)] - sending_dv[mod1(p + 1, 3)]) / sqrt(3.0) for p in 1:3]
    exc_node_v = vcat(sending_v, lead_v, -lead_v)
    exc_node_dv = vcat(sending_dv, lead_dv, -lead_dv)
    exc_prep = ta.prepare_transformer_apparatus(
        exc_spec;
        initial_node_voltage_v=exc_node_v,
        initial_node_voltage_derivative_v_per_s=exc_node_dv,
        initial_coil_current_derivative_a_per_s=exc_L \ exc_node_v,
    )

    inj_source = ta.TransformerSourceRecord(:test_qps_injection, repeat("b", 64), provenance)
    inj_incidence = zeros(Float64, 9, 6)
    for phase in 1:3
        inj_incidence[phase, phase] = 1.0
        inj_incidence[3 + phase, 3 + phase] = 1.0
        inj_incidence[6 + phase, 3 + phase] = -1.0
    end
    inj_conn = ta.TransformerConnectionTopology(
        node_order=[
            :ctrl_a, :ctrl_b, :ctrl_c,
            :send_a, :send_b, :send_c,
            :recv_a, :recv_b, :recv_c,
        ],
        node_phase=vcat(phases, phases, phases),
        coil_order=[
            :ctrl_coil_a, :ctrl_coil_b, :ctrl_coil_c,
            :series_coil_a, :series_coil_b, :series_coil_c,
        ],
        winding_order=[:control_winding, :series_winding],
        phase_order=phases,
        coil_winding=vcat(fill(:control_winding, 3), fill(:series_winding, 3)),
        coil_phase=vcat(phases, phases),
        incidence=inj_incidence,
        vector_group="Ii0",
    )
    inj_L = 20.0e-3 .* Matrix{Float64}(I, 6, 6)
    for phase in 1:3
        inj_L[phase, 3 + phase] = 18.0e-3
        inj_L[3 + phase, phase] = 18.0e-3
    end
    inj_spec = ta.TransformerApparatusSpecification(
        :test_qps_injection,
        ta.LowFrequencyTerminalTier,
        inj_conn,
        ta.LowFrequencyTransformerModel(
            ta.TransformerTerminalMatrices(
                0.20 .* Matrix{Float64}(I, 6, 6),
                inj_L;
                capacitance_f=1.0e-9 .* Matrix{Float64}(I, 6, 6),
                conductance_s=1.0e-6 .* Matrix{Float64}(I, 6, 6),
            ),
        ),
        ta.TransformerRuntimeSettings(
            timestep_s=fixed_step_s,
            initialization_frequency_hz=50.0,
        );
        phase_count=3,
        rated_power_va=50_000.0,
        rated_voltage_v=400.0,
        rated_frequency_hz=50.0,
        sources=[inj_source],
        uncertainty="exact series injection coupling matrix",
        validity_domain="finite three-phase quadrature phase-shifter injection domain",
    )
    inj_node_v = vcat(zeros(3), sending_v, sending_v)
    inj_node_dv = vcat(zeros(3), sending_dv, sending_dv)
    inj_prep = ta.prepare_transformer_apparatus(
        inj_spec;
        initial_node_voltage_v=inj_node_v,
        initial_node_voltage_derivative_v_per_s=inj_node_dv,
        initial_coil_current_derivative_a_per_s=inj_L \ (transpose(inj_incidence) * inj_node_v),
    )
    return exc_prep, inj_prep
end

function _facts_lcc_test_qps_study(
    initial_tap_identity;
    fixed_step_s=10.0e-6,
    stop_time_s=30.0e-3,
    event_commands=(),
)
    facts = AIMORA.FACTSLCCSystems
    core = AIMORA.StudyCore
    provenance = _facts_lcc_test_provenance("AIMORA quadrature phase-shifter test")
    semiconductor = _facts_lcc_test_semiconductor(provenance)
    exc_prep, inj_prep = _facts_lcc_test_phase_shifter_transformers(provenance, fixed_step_s)
    taps = (
        facts.ThyristorSwitchedQuadratureTap(:lead, 1; injection_ratio=0.15, provenance),
        facts.ThyristorSwitchedQuadratureTap(:lag, -1; injection_ratio=0.15, provenance),
    )
    signatures = facts.quadrature_phase_shifter_constituent_signatures(
        semiconductor,
        exc_prep,
        inj_prep,
    )
    specification = facts.FACTSLCCSystemSpecification(
        Symbol("test_qps_", initial_tap_identity),
        facts.FACTSLCCSystemSelection(
            facts.ThyristorSwitchedQuadraturePhaseShifterSystem,
        ),
        (
            facts.FACTSLCCPortDefinition(
                :sending_ac,
                facts.AlternatingCurrentSystemPort,
                (1, 2, 3, 0);
                voltage_orientation="sending phase to neutral in a-b-c order",
            ),
            facts.FACTSLCCPortDefinition(
                :receiving_ac,
                facts.AlternatingCurrentSystemPort,
                (4, 5, 6, 0);
                voltage_orientation="receiving phase to neutral in a-b-c order",
            ),
        ),
        signatures,
        facts.FACTSLCCRatedBases(400.0, 1.0, 100.0, 40_000.0, 50.0),
        facts.FACTSLCCTimingParameters(
            fixed_step_s=fixed_step_s,
            control_period_s=100.0e-6,
            firing_frequency_hz=50.0,
            minimum_pulse_s=20.0e-6,
        ),
        (),
        (provenance,),
        core.ModelValidityDomain(
            :test_facts_qps_domain;
            description="finite three-phase quadrature phase-shifter test domain",
        );
        event_commands=event_commands,
    )
    return facts.SwitchingDetailedQuadraturePhaseShifterStudy(
        specification;
        source_phase_peak_voltage_v=400.0 * sqrt(2.0 / 3.0),
        source_frequency_hz=50.0,
        source_resistance_ohm=0.5,
        load_resistance_ohm=10.0,
        load_inductance_h=20.0e-3,
        excitation_transformer=exc_prep,
        injection_transformer=inj_prep,
        taps=taps,
        initial_tap_identity=initial_tap_identity,
        detailed_semiconductor=semiconductor,
        stop_time_s=stop_time_s,
    )
end

@testset "FACTS and LCC-HVDC public contracts and analytic equations" begin
    facts = AIMORA.FACTSLCCSystems
    provenance = _facts_lcc_test_provenance()

    @test facts.tcr_fundamental_susceptance_s(50.0e-3, 50.0, pi / 2) ≈
        -inv(2pi * 50.0 * 50.0e-3) rtol=1.0e-14
    @test facts.tcr_fundamental_susceptance_s(50.0e-3, 50.0, pi) == 0.0
    @test facts.tcr_fundamental_susceptance_s(50.0e-3, 50.0, 2pi / 3) < 0.0
    @test_throws ArgumentError facts.tcr_fundamental_susceptance_s(50.0e-3, 50.0, pi / 4)

    v_do = facts.lcc_six_pulse_no_load_voltage_v(400.0)
    @test v_do ≈ 3.0 * sqrt(2.0) * 400.0 / pi rtol=1.0e-15
    @test facts.lcc_six_pulse_average_voltage_v(400.0, 0.0, 0.0, 0.0, 50.0) ≈ v_do rtol=1.0e-15
    @test facts.lcc_extinction_angle_rad(5pi / 6, pi / 12) ≈ pi / 12 atol=1.0e-15
    @test_throws ArgumentError facts.lcc_extinction_angle_rad(5pi / 6, pi / 3)
    @test facts.shared_dc_energy_residual_w([100.0, -90.0], [2.0, 3.0], 15.0, 0.0) == 0.0

    alt_a1 = facts.FACTSLCCUncertaintyAlternative(
        :cap_draw_1, :tcsc, :capacitance_f;
        nominal_value_si=200.0e-6, lower_value_si=180.0e-6, upper_value_si=220.0e-6,
        stream_identity=:tcsc_cap_stream, seed=0x12345678, draw_index=1, provenance,
    )
    alt_a2 = facts.FACTSLCCUncertaintyAlternative(
        :cap_draw_1, :tcsc, :capacitance_f;
        nominal_value_si=200.0e-6, lower_value_si=180.0e-6, upper_value_si=220.0e-6,
        stream_identity=:tcsc_cap_stream, seed=0x12345678, draw_index=1, provenance,
    )
    alt_b = facts.FACTSLCCUncertaintyAlternative(
        :cap_draw_2, :tcsc, :capacitance_f;
        nominal_value_si=200.0e-6, lower_value_si=180.0e-6, upper_value_si=220.0e-6,
        stream_identity=:tcsc_cap_stream, seed=0x12345678, draw_index=2, provenance,
    )
    @test alt_a1.selected_value_si == alt_a2.selected_value_si
    @test alt_a1.selected_value_si != alt_b.selected_value_si
    @test 180.0e-6 <= alt_a1.selected_value_si <= 220.0e-6

    policy = facts.FACTSLCCPeriodicInitializationPolicy()
    @test policy.maximum_iterations >= 3
    @test_throws ArgumentError facts.FACTSLCCPeriodicInitializationPolicy(maximum_iterations=2)

    dt = 100.0e-6
    t = collect(0.0:dt:(20.0e-3 - dt))
    sig = zeros(Float64, 3, length(t))
    for p in 1:3, k in eachindex(t)
        theta = 2pi * 50.0 * t[k] - 2pi * (p - 1) / 3
        sig[p, k] = 100.0 * sqrt(2.0) * sin(theta) + 10.0 * sqrt(2.0) * sin(5.0 * theta)
    end
    harm = facts.facts_lcc_three_phase_harmonic_metrics(t, sig, 50.0; prefix=:test_sig)
    @test harm[:test_sig_harmonic_window_complete] == 1.0
    @test harm[:test_sig_phase_a_fundamental_rms] ≈ 100.0 rtol=1.0e-12
    @test harm[:test_sig_phase_a_thd_ratio] ≈ 0.1 rtol=1.0e-12
    @test harm[:test_sig_negative_sequence_unbalance_ratio] < 1.0e-12
    @test harm[:test_sig_zero_sequence_unbalance_ratio] < 1.0e-12

    dc_vals = [500.0 + 5.0 * sqrt(2.0) * cos(2pi * 300.0 * tk) for tk in t]
    ripple = facts.facts_lcc_dc_ripple_metrics(t, dc_vals, 50.0; prefix=:dc_bus)
    @test ripple[:dc_bus_harmonic_window_complete] == 1.0
    @test ripple[:dc_bus_mean] ≈ 500.0 rtol=1.0e-12
    @test ripple[:dc_bus_ripple_rms] ≈ 5.0 rtol=1.0e-12
    @test ripple[:dc_bus_ripple_harmonic_6_rms] ≈ 5.0 rtol=1.0e-12

    short_harm = facts.facts_lcc_three_phase_harmonic_metrics(
        t[1:10], sig[:, 1:10], 50.0; prefix=:short_sig,
    )
    @test short_harm[:short_sig_harmonic_window_complete] == 0.0

    tcr_study = _facts_lcc_test_shunt_study(facts.ThyristorControlledReactorSystem)
    tcsc_study = _facts_lcc_test_tcsc_study()
    qps_study = _facts_lcc_test_qps_study(:lead)
    @test facts.facts_lcc_system_is_ready(
        facts.facts_lcc_system_readiness(tcr_study.specification),
    )
    @test facts.facts_lcc_system_is_ready(
        facts.facts_lcc_system_readiness(tcsc_study.specification),
    )
    @test facts.facts_lcc_system_is_ready(
        facts.facts_lcc_system_readiness(qps_study.specification),
    )

    if !AIMORA.solver_available()
        unavailable = AIMORA.prepare_facts_lcc_system(tcr_study)
        @test unavailable isa AIMORA.SolverUnavailableResult
        @test unavailable.operation === :prepare_facts_lcc_system
        @test unavailable.required_capability === :facts_lcc_hvdc_systems
    end
end

if AIMORA.solver_available()
    @testset "thyristor shunt compensators (TCR, TSC, SVC) execution and sub-step localization" begin
        facts = AIMORA.FACTSLCCSystems
        for family in (
            facts.ThyristorControlledReactorSystem,
            facts.ThyristorSwitchedCapacitorSystem,
            facts.StaticVarCompensatorSystem,
        )
            study = _facts_lcc_test_shunt_study(family; fixed_step_s=10.0e-6, stop_time_s=15.0e-3)
            trace = AIMORA.execute_facts_lcc_system!(AIMORA.prepare_facts_lcc_system(study))
            @test trace.result.accepted
            @test trace.result.status === :ok
            @test any(trace.conducting_state)
            @test trace.result.maximum_kcl_residual_a < 1.0e-8
            @test trace.result.relative_flux_residual < 1.0e-11
            @test trace.result.relative_energy_residual < 1.0e-8
        end

        # Analytical sub-step firing localization hits identical continuous angle across dt=10us and dt=5us.
        tcr_10 = AIMORA.execute_facts_lcc_system!(AIMORA.prepare_facts_lcc_system(
            _facts_lcc_test_shunt_study(
                facts.ThyristorControlledReactorSystem;
                fixed_step_s=10.0e-6,
                stop_time_s=10.0e-3,
            ),
        ))
        tcr_5 = AIMORA.execute_facts_lcc_system!(AIMORA.prepare_facts_lcc_system(
            _facts_lcc_test_shunt_study(
                facts.ThyristorControlledReactorSystem;
                fixed_step_s=5.0e-6,
                stop_time_s=10.0e-3,
            ),
        ))
        expected_phase1_fire_s = (2pi / 3) / (2pi * 50.0)
        p1_fire_10 = only([
            e.time_s for e in tcr_10.result.events
            if e.kind === :forward_turn_on && e.owner === :tcr_thyristor_1
        ])
        p1_fire_5 = only([
            e.time_s for e in tcr_5.result.events
            if e.kind === :forward_turn_on && e.owner === :tcr_thyristor_1
        ])
        @test isapprox(p1_fire_10, expected_phase1_fire_s; atol=1.0e-10, rtol=0.0)
        @test isapprox(p1_fire_5, expected_phase1_fire_s; atol=1.0e-10, rtol=0.0)

        # Chunked advance matches uninterrupted execution deterministically.
        study = _facts_lcc_test_shunt_study(
            facts.ThyristorControlledReactorSystem;
            fixed_step_s=10.0e-6,
            stop_time_s=10.0e-3,
        )
        full = AIMORA.execute_facts_lcc_system!(AIMORA.prepare_facts_lcc_system(study))
        chunked_integrator = AIMORA.prepare_facts_lcc_system(study)
        AIMORA.advance_facts_lcc_system!(chunked_integrator, 400)
        chunked = AIMORA.execute_facts_lcc_system!(chunked_integrator)
        @test chunked.result.state.deterministic_signature_sha256 ==
            full.result.state.deterministic_signature_sha256
        @test chunked.tcr_current_a == full.tcr_current_a

        # Typed block/deblock event calendar prevents firing while blocked.
        block_commands = (
            facts.FACTSLCCEventCommand(:block_tcr, facts.FACTSLCCBlock, 6.0e-3, :tcr),
            facts.FACTSLCCEventCommand(
                :deblock_tcr,
                facts.FACTSLCCDeblock,
                7.5e-3,
                :tcr;
                reference_identity=:block_tcr,
            ),
        )
        blocked_study = _facts_lcc_test_shunt_study(
            facts.ThyristorControlledReactorSystem;
            fixed_step_s=10.0e-6,
            stop_time_s=10.0e-3,
            event_commands=block_commands,
        )
        blocked_trace = AIMORA.execute_facts_lcc_system!(
            AIMORA.prepare_facts_lcc_system(blocked_study),
        )
        @test blocked_trace.result.accepted
        @test blocked_trace.result.relative_energy_residual < 1.0e-8
        @test isempty([
            e for e in blocked_trace.result.events
            if e.kind === :forward_turn_on && e.owner === :tcr_thyristor_1 &&
            6.0e-3 <= e.time_s <= 7.5e-3
        ])
    end

    @testset "thyristor-controlled series capacitor (TCSC) execution and uncertainty propagation" begin
        facts = AIMORA.FACTSLCCSystems
        provenance = _facts_lcc_test_provenance("AIMORA TCSC uncertainty test")
        study = _facts_lcc_test_tcsc_study(; fixed_step_s=10.0e-6, stop_time_s=20.0e-3)
        trace = AIMORA.execute_facts_lcc_system!(AIMORA.prepare_facts_lcc_system(study))
        @test trace.result.accepted
        @test any(trace.conducting_state)
        @test trace.result.maximum_kcl_residual_a < 1.0e-8
        @test trace.result.relative_charge_residual < 1.0e-11
        @test trace.result.relative_flux_residual < 1.0e-11
        @test trace.result.relative_energy_residual < 1.0e-8
        @test trace.result.harmonic_metrics[:line_current_harmonic_window_complete] == 1.0

        alt1 = facts.FACTSLCCUncertaintyAlternative(
            :tcsc_c1, :tcsc, :capacitance_f;
            nominal_value_si=200.0e-6, lower_value_si=180.0e-6, upper_value_si=220.0e-6,
            stream_identity=:tcsc_test_uncertainty, seed=0x5a17c5c, draw_index=1, provenance,
        )
        alt2 = facts.FACTSLCCUncertaintyAlternative(
            :tcsc_c2, :tcsc, :capacitance_f;
            nominal_value_si=200.0e-6, lower_value_si=180.0e-6, upper_value_si=220.0e-6,
            stream_identity=:tcsc_test_uncertainty, seed=0x5a17c5c, draw_index=2, provenance,
        )
        t1 = AIMORA.execute_facts_lcc_system!(AIMORA.prepare_facts_lcc_system(
            _facts_lcc_test_tcsc_study(; stop_time_s=10.0e-3, uncertainty_alternative=alt1),
        ))
        t2 = AIMORA.execute_facts_lcc_system!(AIMORA.prepare_facts_lcc_system(
            _facts_lcc_test_tcsc_study(; stop_time_s=10.0e-3, uncertainty_alternative=alt2),
        ))
        @test t1.result.accepted && t2.result.accepted
        @test t1.capacitor_voltage_v != t2.capacitor_voltage_v
        @test t1.result.relative_energy_residual < 1.0e-8
        @test t2.result.relative_energy_residual < 1.0e-8
    end

    @testset "thyristor-switched quadrature phase shifter execution and interlock" begin
        facts = AIMORA.FACTSLCCSystems
        lead = AIMORA.execute_facts_lcc_system!(AIMORA.prepare_facts_lcc_system(
            _facts_lcc_test_qps_study(:lead; fixed_step_s=10.0e-6, stop_time_s=30.0e-3),
        ))
        lag = AIMORA.execute_facts_lcc_system!(AIMORA.prepare_facts_lcc_system(
            _facts_lcc_test_qps_study(:lag; fixed_step_s=10.0e-6, stop_time_s=30.0e-3),
        ))
        for trace in (lead, lag)
            @test trace.result.accepted
            @test any(trace.conducting_state)
            @test maximum(abs, trace.inserted_voltage_v) > 0.0
            @test trace.result.maximum_kcl_residual_a < 1.0e-8
            @test trace.result.relative_flux_residual < 1.0e-11
            @test trace.result.relative_energy_residual < 1.0e-8
        end
        @test Int8(1) in lead.tap_polarity
        @test Int8(-1) in lag.tap_polarity
        @test all(p -> p in (Int8(0), Int8(1)), lead.tap_polarity)
        @test all(p -> p in (Int8(0), Int8(-1)), lag.tap_polarity)
        tail = findall(>=(15.0e-3), lead.time_s)
        @test sum(lead.line_active_power_w[tail]) > sum(lag.line_active_power_w[tail])

        reversal_commands = (
            facts.FACTSLCCEventCommand(
                :reverse_to_lag,
                facts.FACTSLCCReferenceStep,
                10.0e-3,
                :phase_shifter_tap;
                value=-1.0,
            ),
        )
        reversed = AIMORA.execute_facts_lcc_system!(AIMORA.prepare_facts_lcc_system(
            _facts_lcc_test_qps_study(
                :lead;
                fixed_step_s=10.0e-6,
                stop_time_s=25.0e-3,
                event_commands=reversal_commands,
            ),
        ))
        @test reversed.result.accepted
        @test Int8(1) in reversed.tap_polarity
        @test Int8(-1) in reversed.tap_polarity
        @test reversed.result.relative_energy_residual < 1.0e-8
    end

    @testset "general model initialization on thyristor SVC, TCSC, and QPS" begin
        svc_study = _facts_lcc_test_shunt_study(
            AIMORA.FACTSLCCSystems.StaticVarCompensatorSystem;
            fixed_step_s=10.0e-6,
            stop_time_s=20.0e-3,
        )
        @test AIMORA.periodic_initialization_supported(svc_study)
        @test AIMORA.select_initialization_strategy(svc_study).selected_strategy ===
            AIMORA.PeriodicInitialization
        pol = AIMORA.ModelInitializationPolicy(
            strategy=:automatic,
            maximum_iterations=12,
            relative_state_tolerance=5.0e-3,
            first_step_scaled_discontinuity_tolerance=1.0e-2,
        )
        svc_init = AIMORA.initialize_model(svc_study, pol)
        @test svc_init.report !== nothing && svc_init.report.status === :converged

        tcsc_study = _facts_lcc_test_tcsc_study(; fixed_step_s=10.0e-6, stop_time_s=20.0e-3)
        tcsc_init = AIMORA.initialize_model(tcsc_study, pol)
        @test tcsc_init.report !== nothing && tcsc_init.report.status === :converged

        qps_study = _facts_lcc_test_qps_study(:lead; fixed_step_s=10.0e-6, stop_time_s=20.0e-3)
        qps_pol = AIMORA.ModelInitializationPolicy(
            strategy=:automatic,
            maximum_iterations=14,
            relative_state_tolerance=1.0e-2,
            first_step_scaled_discontinuity_tolerance=2.0e-2,
        )
        qps_init = AIMORA.initialize_model(qps_study, qps_pol)
        @test qps_init.report !== nothing && qps_init.report.status === :converged
    end
end
