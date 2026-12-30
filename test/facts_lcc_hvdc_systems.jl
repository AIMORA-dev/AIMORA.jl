using SHA
using Serialization

function _lcc_hvdc_test_transformer(
    provenance,
    fixed_step_s,
    identity,
    displacement_rad,
)
    transformers = AIMORA.TransformerApparatus
    phases = [:phase_a, :phase_b, :phase_c]
    source = transformers.TransformerSourceRecord(
        Symbol(:aimora_generic_, identity),
        bytes2hex(SHA.sha256(String(identity))),
        provenance,
    )
    connection = transformers.TransformerConnectionTopology(
        node_order=[
            :primary_a, :primary_b, :primary_c,
            :secondary_a, :secondary_b, :secondary_c,
        ],
        node_phase=vcat(phases, phases),
        coil_order=[
            :primary_coil_a, :primary_coil_b, :primary_coil_c,
            :secondary_coil_a, :secondary_coil_b, :secondary_coil_c,
        ],
        winding_order=[:primary_winding, :secondary_winding],
        phase_order=phases,
        coil_winding=vcat(fill(:primary_winding, 3), fill(:secondary_winding, 3)),
        coil_phase=vcat(phases, phases),
        incidence=Matrix{Float64}(I, 6, 6),
        vector_group=iszero(displacement_rad) ? "Yy0" : "Yd1",
    )
    phase_rotation = (2.0 / 3.0) .* [
        cos(displacement_rad - 2pi * (row - column) / 3)
        for row in 1:3, column in 1:3
    ]
    self_inductance_h = 20.0e-3
    mutual_inductance_h = 18.0e-3
    inductance_h = [
        self_inductance_h .* Matrix{Float64}(I, 3, 3) mutual_inductance_h .* phase_rotation
        mutual_inductance_h .* transpose(phase_rotation) self_inductance_h .* Matrix{Float64}(I, 3, 3)
    ]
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
        uncertainty="exact AIMORA-authored generic LCC converter-transformer matrix",
        validity_domain="finite three-phase switching-detailed LCC converter transformer",
    )
    source_peak = 400.0 * sqrt(2.0 / 3.0)
    primary = [source_peak * sin(-2pi * (phase - 1) / 3) for phase in 1:3]
    secondary = [source_peak * sin(displacement_rad - 2pi * (phase - 1) / 3) for phase in 1:3]
    omega = 2pi * 50.0
    primary_derivative = [omega * source_peak * cos(-2pi * (phase - 1) / 3) for phase in 1:3]
    secondary_derivative = [omega * source_peak * cos(displacement_rad - 2pi * (phase - 1) / 3) for phase in 1:3]
    initial_voltage = vcat(primary, secondary)
    initial_derivative = vcat(primary_derivative, secondary_derivative)
    return transformers.prepare_transformer_apparatus(
        specification;
        initial_node_voltage_v=initial_voltage,
        initial_node_voltage_derivative_v_per_s=initial_derivative,
        initial_coil_current_derivative_a_per_s=inductance_h \ initial_voltage,
    )
end

function _lcc_hvdc_test_study(
    pulse_count,
    pole_mode;
    stop_time_s=0.5e-3,
    fixed_step_s=10.0e-6,
)
    systems = AIMORA.FACTSLCCSystems
    core = AIMORA.StudyCore
    provenance = core.ParameterProvenance(
        "AIMORA generic switching-detailed LCC-HVDC",
        "SI",
        "identity",
        "synthetic bounded parameters",
        "finite point-to-point LCC-HVDC test domain",
        core.PhysicalModelParameter,
    )
    selection = systems.FACTSLCCSystemSelection(
        systems.LineCommutatedConverterHVDCSystem;
        pulse_count,
        pole_mode,
    )
    semiconductor = AIMORA.ConverterSystems.DetailedConverterSemiconductorParameters(;
        controlled_on_conductance_s=20.0,
        controlled_off_conductance_s=1.0e-6,
        controlled_forward_voltage_v=1.0,
        recovered_charge_lifetime_s=100.0e-6,
        turn_off_tail_time_s=100.0e-6,
        switching_energy_current_domain_maximum_a=10_000.0,
        switching_energy_blocking_voltage_domain_maximum_v=2_000.0,
        provenance,
    )
    group_count = pulse_count ÷ 6
    pole_count = pole_mode === systems.MetallicReturnMonopole ? 1 : 2
    poles = map(1:pole_count) do pole_index
        polarity = pole_index == 1 ? 1 : -1
        groups = map(1:group_count) do group_index
            displacement = group_index == 1 ? 0.0 : pi / 6
            systems.LCCHVDCTransformerGroup(
                Symbol(:pole_, pole_index, :_group_, group_index),
                displacement,
                _lcc_hvdc_test_transformer(
                    provenance,
                    fixed_step_s,
                    Symbol(:rectifier_pole_, pole_index, :_group_, group_index),
                    displacement,
                ),
                _lcc_hvdc_test_transformer(
                    provenance,
                    fixed_step_s,
                    Symbol(:inverter_pole_, pole_index, :_group_, group_index),
                    displacement,
                );
                provenance,
            )
        end
        systems.LCCHVDCPoleParameters(
            pole_index == 1 ? :positive_pole : :negative_pole,
            polarity,
            Tuple(groups);
            rectifier_firing_angle_rad=20pi / 180.0,
            inverter_firing_angle_rad=145pi / 180.0,
            commutating_inductance_h=2.0e-3,
            smoothing_resistance_ohm=0.25,
            smoothing_inductance_h=20.0e-3,
            dc_line_resistance_ohm=2.0,
            dc_line_inductance_h=20.0e-3,
            initial_current_a=0.0,
            provenance,
        )
    end
    valve_signatures = systems.lcc_hvdc_valve_signatures(semiconductor, selection)
    transformer_signatures = String[]
    for pole in poles, group in pole.transformer_groups
        push!(transformer_signatures, group.rectifier_transformer.preparation_signature_sha256)
        push!(transformer_signatures, group.inverter_transformer.preparation_signature_sha256)
    end
    controls = (
        systems.FACTSLCCControlLoop(
            :rectifier_current_control,
            :dc_current_a,
            :dc_current_order_a;
            reference=20.0,
            proportional_gain=1.0e-3,
            integral_gain_per_s=0.0,
            lower_limit=0.0,
            upper_limit=100.0,
            provenance,
        ),
        systems.FACTSLCCControlLoop(
            :inverter_gamma_control,
            :extinction_angle_rad,
            :extinction_angle_order_rad;
            reference=20pi / 180.0,
            proportional_gain=0.05,
            integral_gain_per_s=0.0,
            lower_limit=10pi / 180.0,
            upper_limit=40pi / 180.0,
            provenance,
        ),
    )
    dc_ports = pole_mode === systems.MetallicReturnMonopole ?
        (systems.FACTSLCCPortDefinition(
            :positive_pole,
            systems.DirectCurrentPolePort,
            (7, 8);
            voltage_orientation="positive pole to metallic return",
            current_orientation="rectifier to inverter",
        ),) :
        (
            systems.FACTSLCCPortDefinition(
                :positive_pole,
                systems.DirectCurrentPolePort,
                (7, 8);
                voltage_orientation="positive pole to metallic return",
                current_orientation="rectifier to inverter",
            ),
            systems.FACTSLCCPortDefinition(
                :negative_pole,
                systems.DirectCurrentPolePort,
                (9, 10);
                voltage_orientation="negative pole to metallic return",
                current_orientation="inverter to rectifier",
            ),
        )
    specification = systems.FACTSLCCSystemSpecification(
        Symbol(:generic_, pulse_count, :_pulse_, pole_mode),
        selection,
        (
            systems.FACTSLCCPortDefinition(
                :rectifier_ac,
                systems.AlternatingCurrentSystemPort,
                (1, 2, 3, 0);
                voltage_orientation="rectifier phase to neutral in a-b-c order",
            ),
            systems.FACTSLCCPortDefinition(
                :inverter_ac,
                systems.AlternatingCurrentSystemPort,
                (4, 5, 6, 0);
                voltage_orientation="inverter phase to neutral in a-b-c order",
            ),
            dc_ports...,
            systems.FACTSLCCPortDefinition(
                :metallic_return,
                systems.MetallicReturnPort,
                (11, 12);
                voltage_orientation="rectifier neutral to inverter neutral",
                current_orientation="rectifier neutral to inverter neutral",
            ),
        ),
        (
            valve_signatures...,
            transformer_signatures...,
            "explicit smoothing reactors",
            "explicit metallic return",
            "explicit point-to-point DC pole conductors",
        ),
        systems.FACTSLCCRatedBases(400.0, 500.0, 20.0, 50_000.0, 50.0),
        systems.FACTSLCCTimingParameters(
            fixed_step_s=fixed_step_s,
            control_period_s=100.0e-6,
            firing_frequency_hz=50.0,
            minimum_pulse_s=20.0e-6,
        ),
        controls,
        (provenance,),
        core.ModelValidityDomain(
            :generic_switching_detailed_lcc_hvdc;
            description="finite point-to-point switching-detailed LCC-HVDC domain",
        ),
    )
    vdcol = systems.LCCHVDCVDCOLCharacteristic(
        [0.0, 100.0, 500.0],
        [5.0, 10.0, 20.0];
        provenance,
    )
    return systems.SwitchingDetailedLCCHVDCStudy(
        specification;
        poles=Tuple(poles),
        rectifier_source_phase_peak_voltage_v=400.0 * sqrt(2.0 / 3.0),
        inverter_source_phase_peak_voltage_v=400.0 * sqrt(2.0 / 3.0),
        inverter_source_angle_rad=-5pi / 180.0,
        source_frequency_hz=50.0,
        rectifier_source_resistance_ohm=1.0,
        inverter_source_resistance_ohm=1.0,
        detailed_semiconductor=semiconductor,
        vdcol,
        metallic_return_resistance_ohm=0.5,
        metallic_return_inductance_h=10.0e-3,
        extinction_margin_rad=10pi / 180.0,
        stop_time_s,
    )
end

@testset "LCC-HVDC public contracts" begin
    systems = AIMORA.FACTSLCCSystems
    for pulse_count in (6, 12), pole_mode in (
        systems.MetallicReturnMonopole,
        systems.SymmetricBipole,
    )
        study = _lcc_hvdc_test_study(pulse_count, pole_mode; stop_time_s=0.2e-3)
        @test study isa systems.SwitchingDetailedLCCHVDCStudy
        if !AIMORA.solver_available()
            @test AIMORA.prepare_facts_lcc_system(study) isa AIMORA.SolverUnavailableResult
        end
    end
end

if AIMORA.solver_available()
    @testset "LCC-HVDC event transition times and control invariants" begin
        emt = AIMORA.EMTStudy
        systems = AIMORA.FACTSLCCSystems
        valves = [
            AIMORA.Nonlinear.ThyristorValveSwitch(1, 0),
            AIMORA.Nonlinear.ThyristorValveSwitch(2, 0),
        ]
        valves[1].closed = true
        valves[1].last_transition_time_s = 7.5e-6
        valves[2].closed = false
        valves[2].last_transition_time_s = 9.25e-6
        runtime = (; valves, events=systems.FACTSLCCEventRecord[])
        emt._lcc_record_topology_events!(runtime, BitVector([false, true]), 10.0e-6)
        @test getfield.(runtime.events, :time_s) == [7.5e-6, 9.25e-6]
        @test getfield.(runtime.events, :kind) == [:forward_turn_on, :forward_extinction]
        @test getfield.(runtime.events, :owner) == [:lcc_thyristor_1, :lcc_thyristor_2]

        study = _lcc_hvdc_test_study(6, systems.MetallicReturnMonopole)
        prepared = AIMORA.prepare_facts_lcc_system(study)
        rt = prepared.runtime
        period_s = study.specification.timing.control_period_s
        initial_integral = copy(rt.control_integral)
        emt._lcc_update_controls!(rt, study.start_time_s + period_s)
        first_firing = copy(rt.firing_angle_rad)
        emt._lcc_update_controls!(rt, study.start_time_s + 2 * period_s)
        @test rt.firing_angle_rad == first_firing
        @test rt.control_integral == initial_integral
        @test rt.network.solve_count == 0
    end

    @testset "LCC-HVDC initial passive and semiconductor histories" begin
        emt = AIMORA.EMTStudy
        nonlinear = AIMORA.Nonlinear
        systems = AIMORA.FACTSLCCSystems
        for pulse_count in (6, 12), pole_mode in (
            systems.MetallicReturnMonopole,
            systems.SymmetricBipole,
        )
            study = _lcc_hvdc_test_study(pulse_count, pole_mode)
            prepared = AIMORA.prepare_facts_lcc_system(study)
            rt = prepared.runtime
            linear = emt.nonlinear_linear_system(rt.network)
            @test prepared.accepted_step_index == 0
            @test rt.network.solve_count == 0
            for branch in linear.elements
                branch isa AIMORA.Branches.SeriesRLBranch || continue
                @test branch.v_prev == AIMORA.Branches.branch_voltage(linear.v, branch.a, branch.b)
                @test branch.i_prev == branch.i_last
            end
            for valve in rt.valves
                voltage = AIMORA.Branches.branch_voltage(linear.v, valve.a, valve.b)
                @test valve.last_voltage == voltage
                before = nonlinear.power_semiconductor_terminal_state(valve)
                nonlinear.reconstruct_power_semiconductor_boundary_state!(
                    valve,
                    study.start_time_s,
                    voltage,
                )
                @test nonlinear.power_semiconductor_terminal_state(valve) == before
            end
        end
    end

    @testset "switching-detailed six-pulse metallic-return LCC-HVDC execution and save/restart" begin
        systems = AIMORA.FACTSLCCSystems
        study = _lcc_hvdc_test_study(6, systems.MetallicReturnMonopole)
        prepared = AIMORA.prepare_facts_lcc_system(study)
        @test prepared isa AIMORA.EMTStudy.LCCHVDCIntegrator
        @test AIMORA.advance_facts_lcc_system!(prepared, 2) === prepared
        trace = AIMORA.execute_facts_lcc_system!(prepared)
        @test trace isa systems.SwitchingDetailedLCCHVDCTrace
        @test trace.result.accepted
        @test trace.result.pulse_count == 6
        @test trace.result.pole_mode === systems.MetallicReturnMonopole
        @test size(trace.conducting_state, 1) == 12
        @test any(trace.requested_firing_state)
        @test any(trace.applied_firing_state)
        @test any(trace.conducting_state)
        @test all(isfinite, trace.pole_current_a)
        @test maximum(trace.kcl_residual_a) < 1.0e-6
        @test minimum(trace.inverter_extinction_angle_rad) >= study.extinction_margin_rad
        @test !any(trace.commutation_failure)

        half = AIMORA.prepare_facts_lcc_system(study)
        AIMORA.advance_facts_lcc_system!(half, 25)
        restarted = mktempdir() do dir
            path = joinpath(dir, "lcc_restart.bin")
            serialize(path, half)
            AIMORA.execute_facts_lcc_system!(deserialize(path))
        end
        @test restarted.result.state.deterministic_signature_sha256 ==
            trace.result.state.deterministic_signature_sha256
        @test restarted.pole_current_a == trace.pole_current_a
        @test restarted.conducting_state == trace.conducting_state

        # Source-resistor resistive loss accounting must forward supplied substep time_s
        # to both rectifier and inverter stations while preserving default runtime.time_s.
        short_prep = AIMORA.prepare_facts_lcc_system(study)
        rt_short = short_prep.runtime
        @test AIMORA.EMTStudy._lcc_resistive_loss(rt_short) ==
            AIMORA.EMTStudy._lcc_resistive_loss(rt_short, rt_short.time_s)
        t_probe = rt_short.time_s + 2.5e-6
        i_rec_0 = AIMORA.EMTStudy._lcc_source_currents(rt_short, :rectifier, rt_short.time_s)
        i_inv_0 = AIMORA.EMTStudy._lcc_source_currents(rt_short, :inverter, rt_short.time_s)
        i_rec_p = AIMORA.EMTStudy._lcc_source_currents(rt_short, :rectifier, t_probe)
        i_inv_p = AIMORA.EMTStudy._lcc_source_currents(rt_short, :inverter, t_probe)
        expected_delta =
            study.rectifier_source_resistance_ohm * (sum(abs2, i_rec_p) - sum(abs2, i_rec_0)) +
            study.inverter_source_resistance_ohm * (sum(abs2, i_inv_p) - sum(abs2, i_inv_0))
        actual_delta =
            AIMORA.EMTStudy._lcc_resistive_loss(rt_short, t_probe) -
            AIMORA.EMTStudy._lcc_resistive_loss(rt_short, rt_short.time_s)
        @test isapprox(actual_delta, expected_delta; rtol=1.0e-12, atol=1.0e-12)
        @test abs(study.rectifier_source_resistance_ohm * (sum(abs2, i_rec_p) - sum(abs2, i_rec_0))) > 0.0
        @test abs(study.inverter_source_resistance_ohm * (sum(abs2, i_inv_p) - sum(abs2, i_inv_0))) > 0.0

        # Accepted split-step first 10 us macro step (subdivided at 5 us, 9.0343505193 us, and 10 us)
        AIMORA.advance_facts_lcc_system!(short_prep, 1)
        @test short_prep.accepted_step_index == 1
        @test isapprox(short_prep.runtime.time_s, 10.0e-6; atol=1.0e-15)
        @test isapprox(short_prep.runtime.source_energy_j, 1.403164331e-3; rtol=1.0e-6)
        @test isapprox(short_prep.runtime.dissipated_energy_j, 52.124956e-6; rtol=1.0e-5)
    end

    @testset "switching-detailed LCC-HVDC pulse and pole matrix" begin
        systems = AIMORA.FACTSLCCSystems
        for (pulse_count, pole_mode, expected_valves) in (
            (6, systems.SymmetricBipole, 24),
            (12, systems.MetallicReturnMonopole, 24),
            (12, systems.SymmetricBipole, 48),
        )
            study = _lcc_hvdc_test_study(pulse_count, pole_mode; stop_time_s=0.2e-3)
            trace = AIMORA.execute_facts_lcc_system!(AIMORA.prepare_facts_lcc_system(study))
            @test trace.result.accepted
            @test trace.result.pulse_count == pulse_count
            @test trace.result.pole_mode === pole_mode
            @test size(trace.conducting_state, 1) == expected_valves
            @test size(trace.pole_current_a, 1) ==
                (pole_mode === systems.MetallicReturnMonopole ? 1 : 2)
            @test any(trace.requested_firing_state)
            @test any(trace.conducting_state)
            @test all(isfinite, trace.rectifier_ac_current_a)
            @test all(isfinite, trace.inverter_ac_current_a)
            @test maximum(trace.kcl_residual_a) < 1.0e-6
            @test !any(trace.commutation_failure)
        end
    end

    @testset "general model initialization and checkpoint restart on LCC-HVDC" begin
        systems = AIMORA.FACTSLCCSystems
        lcc_study = _lcc_hvdc_test_study(
            6,
            systems.MetallicReturnMonopole;
            fixed_step_s=10.0e-6,
            stop_time_s=20.0e-3,
        )
        @test AIMORA.periodic_initialization_supported(lcc_study)
        @test AIMORA.select_initialization_strategy(lcc_study).selected_strategy ===
            AIMORA.PeriodicInitialization
        lcc_roles = AIMORA.discover_model_state_roles(lcc_study)
        @test :lcc_firing_and_pi_integrals in lcc_roles.inventory.differential
        lcc_pol = AIMORA.ModelInitializationPolicy(
            strategy=:automatic,
            maximum_iterations=16,
            relative_state_tolerance=2.0e-2,
            first_step_scaled_discontinuity_tolerance=2.0e-2,
        )
        lcc_init = AIMORA.initialize_model(lcc_study, lcc_pol)
        @test lcc_init.report !== nothing && lcc_init.report.status === :converged

        lcc_full = deepcopy(lcc_init.prepared)
        lcc_half = deepcopy(lcc_init.prepared)
        AIMORA.advance_facts_lcc_system!(lcc_half, 100)
        lcc_restarted = mktempdir() do dir
            p = joinpath(dir, "lcc_periodic_half.bin")
            serialize(p, lcc_half)
            AIMORA.execute_facts_lcc_system!(deserialize(p))
        end
        lcc_unint = AIMORA.execute_facts_lcc_system!(lcc_full)
        @test lcc_unint.result.initialization !== nothing
        @test lcc_restarted.result.state.deterministic_signature_sha256 ==
            lcc_unint.result.state.deterministic_signature_sha256
    end
end
