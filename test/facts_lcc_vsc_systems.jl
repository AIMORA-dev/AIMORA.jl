using Test
using LinearAlgebra
using Serialization
using AIMORA

include("vsc_facts_test_helpers.jl")

@testset "VSC FACTS public contracts and inductive cutset admission" begin
    systems = AIMORA.FACTSLCCSystems
    statcom = _vsc_facts_test_statcom_study()
    @test statcom isa systems.SwitchingDetailedSTATCOMStudy

    # SSSC source isolation during active horizon creates an unmitigated inductive current cutset
    cutset_failure = try
        _vsc_facts_test_sssc_study()
        nothing
    catch error
        error
    end
    @test cutset_failure isa ArgumentError
    @test occursin("inductive current cutset", sprint(showerror, cutset_failure))
    @test_throws ArgumentError _vsc_facts_test_sssc_study(;
        island_start_s=1.0e-3, reconnect_time_s=1.1e-3, scenario_end_time_s=1.2e-3,
    )
    sssc = _vsc_facts_test_sssc_study(;
        island_start_s=1.5e-3, reconnect_time_s=1.6e-3, scenario_end_time_s=2.0e-3,
    )
    @test sssc isa systems.SwitchingDetailedSSSCStudy
    upfc = _vsc_facts_test_shared_dc_study(systems.TwoLevelUnifiedPowerFlowControllerSystem)
    @test upfc isa systems.SwitchingDetailedUPFCStudy
    ipfc = _vsc_facts_test_shared_dc_study(systems.TwoLineInterlinePowerFlowControllerSystem)
    @test ipfc isa systems.SwitchingDetailedIPFCStudy

    if !AIMORA.solver_available()
        @test AIMORA.prepare_facts_lcc_system(statcom) isa AIMORA.SolverUnavailableResult
        @test AIMORA.prepare_facts_lcc_system(
            statcom,
            systems.FACTSLCCPeriodicInitializationPolicy(),
        ) isa AIMORA.SolverUnavailableResult
        @test AIMORA.prepare_facts_lcc_system(sssc) isa AIMORA.SolverUnavailableResult
        @test AIMORA.prepare_facts_lcc_system(upfc) isa AIMORA.SolverUnavailableResult
        @test AIMORA.prepare_facts_lcc_system(ipfc) isa AIMORA.SolverUnavailableResult
    end
end

if AIMORA.solver_available()
    @testset "STATCOM committed origin and restart at a rounded digital boundary" begin
        step = 5.0e-6
        for equilibrium in (false, true)
            study = _vsc_facts_test_statcom_study(;
                fixed_step_s=step, stop_time_s=20.0e-3, periodic_equilibrium=equilibrium,
            )
            direct = AIMORA.prepare_facts_lcc_system(study)
            AIMORA.advance_facts_lcc_system!(direct, 35)
            origin = direct.runtime.time_s
            @test origin == 35 * step
            @test prevfloat(origin) == 36 * step - step
            @test direct.runtime.coupling_transformer.accepted_state.accepted_time_s == origin
            buffer = IOBuffer()
            serialize(buffer, direct)
            seekstart(buffer)
            restarted = deserialize(buffer)
            for run in (direct, restarted)
                @test AIMORA.advance_facts_lcc_system!(run, 1) === run
                @test run.accepted_step_index == 36
                @test run.recorder.time_s[37] == run.runtime.time_s == 36 * step
                state = run.runtime.coupling_transformer.accepted_state
                @test state.accepted_time_s == run.runtime.time_s
                @test run.runtime.last_kcl_residual_a < 1.0e-5
                @test run.recorder.applied_gate_state[:, 37] ==
                    [valve.gate_driver.applied_on for valve in run.runtime.controlled_valves]
            end
            @test direct.runtime.coupling_transformer.accepted_state.coil_current_a ==
                restarted.runtime.coupling_transformer.accepted_state.coil_current_a
            for field in (:requested_gate_state, :applied_gate_state, :bus_voltage_v,
                          :converter_current_a, :controlled_conducting_state, :diode_conducting_state)
                @test getproperty(direct.recorder, field)[:, 37] ==
                    getproperty(restarted.recorder, field)[:, 37]
            end
        end
    end

    @testset "transformer-coupled switching-detailed STATCOM prepare, advance, save and restart" begin
        systems = AIMORA.FACTSLCCSystems
        study = _vsc_facts_test_statcom_study(; fixed_step_s=5.0e-6, stop_time_s=1.0e-3)
        prepared = AIMORA.prepare_facts_lcc_system(study)
        @test prepared isa AIMORA.EMTStudy.STATCOMIntegrator
        @test AIMORA.advance_facts_lcc_system!(prepared, 20) === prepared
        trace = AIMORA.execute_facts_lcc_system!(prepared)
        @test trace isa systems.SwitchingDetailedSTATCOMTrace
        @test trace.result.accepted
        @test trace.result.family === systems.TwoLevelStaticSynchronousCompensatorSystem
        @test any(trace.requested_gate_state)
        @test any(trace.applied_gate_state)
        @test any(trace.controlled_conducting_state)
        @test any(trace.diode_conducting_state)
        @test maximum(abs, trace.converter_current_a) > 1.0e-3
        @test maximum(abs, trace.reactive_power_var) > 1.0
        @test minimum(trace.dc_link_voltage_v) > 0.0
        @test maximum(abs, trace.dc_link_current_a) > 1.0
        @test trace.dc_link_energy_j ==
            0.5 .* study.vsc_parameters.dc_link_capacitance_f .*
            trace.dc_link_voltage_v .^ 2
        @test maximum(trace.kcl_residual_a) < 1.0e-5
        @test trace.result.relative_charge_residual < 1.0e-8
        @test trace.result.relative_flux_residual < 1.0e-8
        @test trace.result.relative_energy_residual < 1.0e-2
        @test length(trace.result.state.capacitor_charge_c) == 1
        @test length(trace.result.state.thermal_energy_j) == 12

        # Save halfway, restart from serialized integrator, and verify exact bitwise match
        half = AIMORA.prepare_facts_lcc_system(study)
        AIMORA.advance_facts_lcc_system!(half, 100)
        restarted_trace = mktempdir() do dir
            path = joinpath(dir, "statcom_restart.bin")
            serialize(path, half)
            loaded = deserialize(path)
            AIMORA.execute_facts_lcc_system!(loaded)
        end
        @test restarted_trace.result.state.deterministic_signature_sha256 ==
            trace.result.state.deterministic_signature_sha256
        @test restarted_trace.bus_voltage_v == trace.bus_voltage_v
        @test restarted_trace.converter_current_a == trace.converter_current_a
        @test restarted_trace.dc_link_voltage_v == trace.dc_link_voltage_v
        @test restarted_trace.controlled_conducting_state == trace.controlled_conducting_state
        @test restarted_trace.diode_conducting_state == trace.diode_conducting_state

        # Islanding-to-reconnection conduction chronology and atomic boundary selection
        chronology = AIMORA.prepare_facts_lcc_system(study)
        emt_mod = AIMORA.EMTStudy
        spurious_valve_resets = 0
        for step_idx in 1:161
            rt_c = chronology.runtime
            devs_c = emt_mod._statcom_devices(rt_c)
            in_closed = ntuple(i -> devs_c[i].closed, 6)
            in_tr = ntuple(i -> devs_c[i].last_transition_time_s, 6)
            t_left = rt_c.time_s
            AIMORA.advance_facts_lcc_system!(chronology, 1)
            for i in 1:6
                if in_closed[i] && devs_c[i].closed &&
                   devs_c[i].last_transition_time_s == t_left && in_tr[i] < t_left
                    spurious_valve_resets += 1
                end
            end
            if step_idx in (159, 160)
                @test devs_c[6].closed
                @test devs_c[6].last_forward_current_a > 0.0
                @test !devs_c[12].closed
                @test devs_c[12].last_forward_current_a == 0.0
            elseif step_idx == 161
                @test !devs_c[6].closed
                @test devs_c[6].last_transition_time_s ≈ 0.8e-3 atol=1.0e-12
                @test devs_c[12].closed
                @test devs_c[12].last_transition_time_s > 0.8e-3
                @test devs_c[12].last_forward_current_a > 0.0
            end
        end
        @test spurious_valve_resets == 0
        @test any(
            b -> b.name === :grid_reconnects && isapprox(b.time_s, 0.8e-3; atol=1.0e-12),
            chronology.runtime.boundary_occurrences,
        )

        # Typed event commands (reactive reference step, block, deblock)
        event_trace = AIMORA.execute_facts_lcc_system!(AIMORA.prepare_facts_lcc_system(
            _vsc_facts_test_statcom_study(; with_events=true),
        ))
        @test event_trace.result.accepted
        @test count(event -> event.owner === :statcom, event_trace.result.events) == 3
        @test any(event -> event.kind === Symbol(string(systems.FACTSLCCBlock)), event_trace.result.events)
        @test maximum(event_trace.kcl_residual_a) < 1.0e-5
        @test event_trace.result.relative_charge_residual < 1.0e-8
        @test event_trace.result.relative_flux_residual < 1.0e-8
        @test event_trace.result.relative_energy_residual < 1.0e-2
    end

    @testset "STATCOM constant DC forcing checkpoint and passive operating-point seed" begin
        emt = AIMORA.EMTStudy
        transformer = AIMORA.TransformerApparatus
        study = _vsc_facts_test_statcom_study(; periodic_equilibrium=true)
        prepared = AIMORA.prepare_facts_lcc_system(study)
        runtime = prepared.runtime
        @test runtime.dc_source.value isa emt.ConstantDCVoltageSignal
        for time_s in (0.0, 5.0e-6, 0.02, 1.0)
            @test runtime.dc_source.value(time_s) == runtime.parameters.dc_source_voltage_v
        end
        buffer = IOBuffer()
        serialize(buffer, prepared)
        seekstart(buffer)
        restored = deserialize(buffer)
        @test restored.runtime.dc_source.value isa emt.ConstantDCVoltageSignal
        @test restored.runtime.dc_source.value.voltage_v == runtime.parameters.dc_source_voltage_v
        @test restored.runtime.parameters == runtime.parameters
        @test emt.nonlinear_linear_system(restored.runtime.network).v ==
            emt.nonlinear_linear_system(runtime.network).v
        @test restored.accepted_step_index == prepared.accepted_step_index == 0
        @test restored.runtime.network.solve_count == runtime.network.solve_count == 0

        passive = emt._statcom_periodic_passive_operating_point(study)
        @test passive !== nothing
        @test passive.preparation.initialization_mode ===
            transformer.SinusoidalTransformerOperatingPoint
        @test passive.preparation.specification === study.coupling_transformer.specification
        @test passive.preparation.operating_point_electrical_residual_v < 1.0e-10
        @test maximum(abs, passive.filter_current_a) > 1.0
        @test maximum(abs, passive.filter_voltage_drop_v) > 1.0
        @test maximum(abs, passive.pole_voltage_v) <
            0.95 * study.vsc_parameters.dc_source_voltage_v / sqrt(3.0)

        periodic_seed = emt.prepare_switching_detailed_statcom(
            study;
            periodic_operating_point=true,
        )
        prt = periodic_seed.runtime
        plin = emt.nonlinear_linear_system(prt.network)
        @test prt.coupling_transformer.preparation.preparation_signature_sha256 ==
            passive.preparation.preparation_signature_sha256
        @test all(phase -> prt.filter_branches[phase].i_prev == passive.filter_current_a[phase], 1:3)
        @test all(phase -> prt.filter_branches[phase].v_prev == passive.filter_voltage_drop_v[phase], 1:3)
        @test maximum(abs, [branch.i_last for branch in prt.filter_branches] .-
            prt.coupling_transformer.accepted_state.terminal_current_a[1:3]) < 1.0e-10
        source_voltage = emt._statcom_source_values(study, study.start_time_s)
        bus_voltage = plin.v[collect(prt.bus_nodes)]
        source_current = (source_voltage .- bus_voltage) ./ study.source_resistance_ohm
        load_current = bus_voltage ./ study.background_load_resistance_ohm
        grid_transformer_current =
            prt.coupling_transformer.accepted_state.terminal_current_a[4:6]
        @test maximum(abs, source_current .- load_current .- grid_transformer_current) < 1.0e-10
        @test isapprox(prt.control_state.direct_current_integral_v, passive.current_integral_dq_v[1]; atol=1.0e-8)
        @test isapprox(prt.control_state.quadrature_current_integral_v, passive.current_integral_dq_v[2]; atol=1.0e-8)
        @test periodic_seed.accepted_step_index == 0
        @test isempty(periodic_seed.controller_task.pending)
        @test periodic_seed.controller_task.next_tick == 0
        @test all(task -> task.next_carrier_tick == 0, periodic_seed.pwm_tasks)
        @test emt._statcom_periodic_passive_operating_point(
            _vsc_facts_test_statcom_study(; periodic_equilibrium=false),
        ) === nothing
    end

    @testset "original 5 us / 20 ms STATCOM prepare, advance, save and restart" begin
        systems = AIMORA.FACTSLCCSystems
        study = _vsc_facts_test_statcom_study(; fixed_step_s=5.0e-6, stop_time_s=20.0e-3)
        prepared = AIMORA.prepare_facts_lcc_system(study)
        @test prepared isa AIMORA.EMTStudy.STATCOMIntegrator
        @test prepared.accepted_step_index == 0
        @test AIMORA.advance_facts_lcc_system!(prepared, 40) === prepared
        @test prepared.accepted_step_index == 40
        uninterrupted = AIMORA.execute_facts_lcc_system!(prepared)
        @test uninterrupted isa systems.SwitchingDetailedSTATCOMTrace
        @test uninterrupted.result.accepted
        @test length(uninterrupted.time_s) == 4001
        @test uninterrupted.time_s[end] ≈ 20.0e-3 atol=1.0e-12
        @test any(uninterrupted.requested_gate_state)
        @test any(uninterrupted.applied_gate_state)
        @test any(uninterrupted.controlled_conducting_state)
        @test any(uninterrupted.diode_conducting_state)
        @test minimum(uninterrupted.dc_link_voltage_v) > 0.0
        @test maximum(uninterrupted.kcl_residual_a) < 1.0e-5
        @test uninterrupted.result.relative_charge_residual < 1.0e-8
        @test uninterrupted.result.relative_flux_residual < 1.0e-8

        # Advance halfway (10 ms = 2000 steps), serialize to disk, reload, and verify exact bitwise reproduction
        half = AIMORA.prepare_facts_lcc_system(study)
        @test AIMORA.advance_facts_lcc_system!(half, 2000) === half
        @test half.accepted_step_index == 2000
        restarted = mktempdir() do dir
            checkpoint_path = joinpath(dir, "statcom_20ms_halfway.bin")
            serialize(checkpoint_path, half)
            loaded = deserialize(checkpoint_path)
            @test loaded.accepted_step_index == 2000
            AIMORA.execute_facts_lcc_system!(loaded)
        end
        @test restarted.result.accepted
        @test restarted.result.state.deterministic_signature_sha256 ==
            uninterrupted.result.state.deterministic_signature_sha256
        @test restarted.bus_voltage_v == uninterrupted.bus_voltage_v
        @test restarted.converter_current_a == uninterrupted.converter_current_a
        @test restarted.dc_link_voltage_v == uninterrupted.dc_link_voltage_v
        @test restarted.active_power_w == uninterrupted.active_power_w
        @test restarted.reactive_power_var == uninterrupted.reactive_power_var
        @test restarted.controlled_conducting_state == uninterrupted.controlled_conducting_state
        @test restarted.diode_conducting_state == uninterrupted.diode_conducting_state
        @test restarted.result.relative_charge_residual == uninterrupted.result.relative_charge_residual
        @test restarted.result.relative_flux_residual == uninterrupted.result.relative_flux_residual

        # Explicit initialization-policy overload dispatches cleanly through the public API
        blocked_base = _vsc_facts_test_statcom_study(; fixed_step_s=5.0e-6, stop_time_s=1.0e-3)
        blocked_sc = blocked_base.vsc_parameters.scenario
        blocked_params = AIMORA.SwitchDetailedVSC.ExtendedVSCParameters(
            controller=blocked_base.vsc_parameters.controller,
            filter=blocked_base.vsc_parameters.filter,
            wire_form=blocked_base.vsc_parameters.wire_form,
            protection=blocked_base.vsc_parameters.protection,
            scenario=AIMORA.SwitchDetailedVSC.ExtendedVSCScenarioParameters(
                negative_sequence_voltage_ratio=blocked_sc.negative_sequence_voltage_ratio,
                zero_sequence_voltage_ratio=blocked_sc.zero_sequence_voltage_ratio,
                harmonic_orders=blocked_sc.harmonic_orders,
                harmonic_voltage_ratios=blocked_sc.harmonic_voltage_ratios,
                fault_start_s=blocked_sc.fault_start_s,
                fault_end_s=blocked_sc.fault_end_s,
                fault_voltage_factor=blocked_sc.fault_voltage_factor,
                dc_sag_start_s=blocked_sc.dc_sag_start_s,
                dc_sag_end_s=blocked_sc.dc_sag_end_s,
                dc_sag_factor=blocked_sc.dc_sag_factor,
                block_time_s=0.0,
                restart_time_s=0.1e-3,
                island_start_s=blocked_sc.island_start_s,
                reconnect_time_s=blocked_sc.reconnect_time_s,
                end_time_s=blocked_sc.end_time_s,
                provenance=blocked_sc.provenance,
            ),
            frequency_hz=blocked_base.vsc_parameters.frequency_hz,
            rated_power_va=blocked_base.vsc_parameters.rated_power_va,
            grid_line_line_rms_v=blocked_base.vsc_parameters.grid_line_line_rms_v,
            grid_source_resistance_ohm=blocked_base.vsc_parameters.grid_source_resistance_ohm,
            grid_load_resistance_ohm=blocked_base.vsc_parameters.grid_load_resistance_ohm,
            dc_source_voltage_v=blocked_base.vsc_parameters.dc_source_voltage_v,
            dc_source_resistance_ohm=blocked_base.vsc_parameters.dc_source_resistance_ohm,
            dc_link_capacitance_f=blocked_base.vsc_parameters.dc_link_capacitance_f,
            current_limit_a=blocked_base.vsc_parameters.current_limit_a,
            carrier_frequency_hz=blocked_base.vsc_parameters.carrier_frequency_hz,
            scheduler_tick_s=blocked_base.vsc_parameters.scheduler_tick_s,
            timestep_s=blocked_base.vsc_parameters.timestep_s,
            commutation_dead_time_s=blocked_base.vsc_parameters.commutation_dead_time_s,
            minimum_gate_pulse_width_s=blocked_base.vsc_parameters.minimum_gate_pulse_width_s,
        )
        blocked_spec = systems.FACTSLCCSystemSpecification(
            blocked_base.specification.identity,
            blocked_base.specification.selection,
            blocked_base.specification.ports,
            systems.detailed_statcom_constituent_signatures(
                blocked_base.detailed_semiconductor,
                blocked_params,
                blocked_base.coupling_transformer,
            ),
            blocked_base.specification.rated_bases,
            blocked_base.specification.timing,
            blocked_base.specification.controls,
            blocked_base.specification.provenance,
            blocked_base.specification.validity_domain,
        )
        blocked_study = systems.SwitchingDetailedSTATCOMStudy(
            blocked_spec;
            source_phase_peak_voltage_v=blocked_base.source_phase_peak_voltage_v,
            source_resistance_ohm=blocked_base.source_resistance_ohm,
            background_load_resistance_ohm=blocked_base.background_load_resistance_ohm,
            vsc_parameters=blocked_params,
            plant_request=blocked_base.plant_request,
            coupling_transformer=blocked_base.coupling_transformer,
            detailed_semiconductor=blocked_base.detailed_semiconductor,
            stop_time_s=blocked_base.stop_time_s,
        )
        policy_err = try
            AIMORA.prepare_facts_lcc_system(
                blocked_study,
                systems.FACTSLCCPeriodicInitializationPolicy(; maximum_iterations=3),
            )
            nothing
        catch error
            error
        end
        @test policy_err isa ArgumentError
        @test occursin("active grid-connected operating point", sprint(showerror, policy_err))
    end

    @testset "transformer-coupled switching-detailed SSSC" begin
        systems = AIMORA.FACTSLCCSystems
        study = _vsc_facts_test_sssc_study(;
            island_start_s=1.5e-3, reconnect_time_s=1.6e-3, scenario_end_time_s=2.0e-3,
        )
        prepared = AIMORA.prepare_facts_lcc_system(study)
        @test prepared isa AIMORA.EMTStudy.SSSCIntegrator
        @test AIMORA.advance_facts_lcc_system!(prepared, 20) === prepared
        trace = AIMORA.execute_facts_lcc_system!(prepared)
        @test trace isa systems.SwitchingDetailedSSSCTrace
        @test trace.result.accepted
        @test trace.result.family === systems.TwoLevelStaticSynchronousSeriesCompensatorSystem
        @test any(trace.requested_gate_state)
        @test any(trace.applied_gate_state)
        @test any(trace.controlled_conducting_state)
        @test any(trace.diode_conducting_state)
        @test maximum(abs, trace.line_current_a) > 1.0e-3
        @test maximum(abs, trace.converter_current_a) > 1.0e-3
        @test maximum(abs, trace.injected_voltage_v) > 1.0
        @test maximum(abs, trace.series_reactive_power_var) > 1.0
        @test minimum(trace.dc_link_voltage_v) > 0.0
        @test maximum(trace.kcl_residual_a) < 1.0e-5
        @test trace.result.relative_charge_residual < 1.0e-8
        @test trace.result.relative_flux_residual < 1.0e-8
        @test trace.result.relative_energy_residual < 1.0e-2
        @test length(trace.result.state.capacitor_charge_c) == 1
        @test length(trace.result.state.thermal_energy_j) == 12
    end

    @testset "transformer-coupled switching-detailed UPFC and two-line IPFC" begin
        systems = AIMORA.FACTSLCCSystems
        upfc_study = _vsc_facts_test_shared_dc_study(
            systems.TwoLevelUnifiedPowerFlowControllerSystem,
        )
        upfc_prepared = AIMORA.prepare_facts_lcc_system(upfc_study)
        @test upfc_prepared isa AIMORA.EMTStudy.SharedDCVSCFACTSIntegrator
        @test AIMORA.advance_facts_lcc_system!(upfc_prepared, 20) === upfc_prepared
        upfc_trace = AIMORA.execute_facts_lcc_system!(upfc_prepared)
        @test upfc_trace isa systems.SwitchingDetailedSharedDCVSCFACTSTrace
        @test upfc_trace.result.accepted
        @test upfc_trace.result.family === systems.TwoLevelUnifiedPowerFlowControllerSystem
        @test size(upfc_trace.receiving_voltage_v, 2) == 1
        @test size(upfc_trace.converter_voltage_v, 2) == 2
        @test maximum(upfc_trace.kcl_residual_a) < 2.0e-5
        @test upfc_trace.result.relative_charge_residual < 1.0e-8
        @test upfc_trace.result.relative_flux_residual < 1.0e-8
        @test upfc_trace.result.relative_energy_residual < 2.0e-2
        @test length(upfc_trace.result.state.thermal_energy_j) == 24

        ipfc_study = _vsc_facts_test_shared_dc_study(
            systems.TwoLineInterlinePowerFlowControllerSystem,
        )
        ipfc_trace = AIMORA.execute_facts_lcc_system!(
            AIMORA.prepare_facts_lcc_system(ipfc_study),
        )
        @test ipfc_trace.result.accepted
        @test ipfc_trace.result.family === systems.TwoLineInterlinePowerFlowControllerSystem
        @test size(ipfc_trace.receiving_voltage_v, 2) == 2
        @test size(ipfc_trace.line_current_a, 2) == 2
        @test size(ipfc_trace.converter_voltage_v, 2) == 2
        @test all(line -> maximum(abs, ipfc_trace.line_current_a[:, line, :]) > 1.0e-3, 1:2)
        @test all(line -> maximum(abs, ipfc_trace.injected_voltage_v[:, line, :]) > 1.0, 1:2)
        @test maximum(ipfc_trace.kcl_residual_a) < 2.0e-5
        @test ipfc_trace.result.relative_charge_residual < 1.0e-8
        @test ipfc_trace.result.relative_flux_residual < 1.0e-8
        @test ipfc_trace.result.relative_energy_residual < 2.0e-2
        @test length(ipfc_trace.result.state.thermal_energy_j) == 24
    end

    @testset "STATCOM periodic diagnostic sync preserves timestamp, first command, restart, and family guard" begin
        emt = AIMORA.EMTStudy
        vsc = AIMORA.SwitchDetailedVSC
        study = _vsc_facts_test_statcom_study(; periodic_equilibrium=true)
        integ = emt.prepare_switching_detailed_statcom(study; periodic_operating_point=true)
        @test emt._statcom_observer_lpf_is_open_loop(integ.runtime)
        @test emt._statcom_measurement_due_before_control(integ)

        ref_out = deepcopy(integ)
        AIMORA.advance_facts_lcc_system!(ref_out, 10)
        initial_duties = integ.runtime.held_command.duties
        initial_vref = integ.runtime.held_command.pole_voltage_reference_v
        initial_hm_time = integ.runtime.held_measurement.time_s

        synced = deepcopy(integ)
        emt._statcom_sync_non_causal_held_diagnostics!(synced, ref_out)
        @test synced.runtime.held_measurement.time_s == initial_hm_time
        @test synced.runtime.held_command.duties == initial_duties
        @test synced.runtime.held_command.pole_voltage_reference_v == initial_vref
        @test synced.controller_task.held_output.duties == initial_duties

        # Fresh restart at t = 0 immediately after diagnostic sync overwrites held_measurement before first control read
        restarted_t0 = mktempdir() do dir
            ckpt0 = joinpath(dir, "statcom_t0.bin")
            serialize(ckpt0, synced)
            deserialize(ckpt0)
        end
        @test emt._statcom_measurement_due_before_control(restarted_t0)

        # Scheduled measurement (-20) overwrites held_measurement before first control read (-10), matching unsynced trajectory
        unsynced = deepcopy(integ)
        AIMORA.advance_facts_lcc_system!(unsynced, 10)
        AIMORA.advance_facts_lcc_system!(synced, 10)
        AIMORA.advance_facts_lcc_system!(restarted_t0, 10)
        @test synced.runtime.held_measurement == unsynced.runtime.held_measurement
        @test restarted_t0.runtime.held_measurement == unsynced.runtime.held_measurement
        @test synced.runtime.held_command.duties == unsynced.runtime.held_command.duties
        @test restarted_t0.runtime.held_command == unsynced.runtime.held_command
        @test synced.runtime.control_state.direct_current_integral_v ==
            unsynced.runtime.control_state.direct_current_integral_v
        @test synced.recorder.converter_current_a[:, 1:11] ==
            unsynced.recorder.converter_current_a[:, 1:11]
        @test restarted_t0.recorder.converter_current_a[:, 1:11] ==
            unsynced.recorder.converter_current_a[:, 1:11]

        # Mid-run checkpoint restart at 50 us (step 10 -> 20) preserves scheduled measurement overwrite and exact suffix
        restarted = mktempdir() do dir
            ckpt = joinpath(dir, "statcom_10.bin")
            serialize(ckpt, synced)
            deserialize(ckpt)
        end
        @test emt._statcom_measurement_due_before_control(restarted)
        AIMORA.advance_facts_lcc_system!(synced, 10)
        AIMORA.advance_facts_lcc_system!(restarted, 10)
        @test restarted.runtime.held_measurement == synced.runtime.held_measurement
        @test restarted.runtime.held_command == synced.runtime.held_command
        @test restarted.recorder.converter_current_a[:, 1:21] ==
            synced.recorder.converter_current_a[:, 1:21]

        # Droop / VSM controller families where filtered power feeds into command skip observer shortcut
        droop_ctrl = vsc.ExtendedVSCControlParameters(
            family=vsc.PowerDroopGridForming,
            control_period_s=study.vsc_parameters.controller.control_period_s,
            control_delay_s=study.vsc_parameters.controller.control_delay_s,
            provenance=study.vsc_parameters.controller.provenance,
        )
        vsm_ctrl = vsc.ExtendedVSCControlParameters(
            family=vsc.VirtualSynchronousGridForming,
            control_period_s=study.vsc_parameters.controller.control_period_s,
            control_delay_s=study.vsc_parameters.controller.control_delay_s,
            provenance=study.vsc_parameters.controller.provenance,
        )
        @test !emt._statcom_observer_lpf_is_open_loop((; parameters=(; controller=droop_ctrl)))
        @test !emt._statcom_observer_lpf_is_open_loop((; parameters=(; controller=vsm_ctrl)))

        # Non-observer native score detects winding/PI worsening on periodic return pairs
        base_score = emt._statcom_non_observer_native_score(integ, integ)
        @test base_score == 0.0
        worsened = deepcopy(integ)
        worsened.runtime.coupling_transformer.accepted_state.coil_current_a[5] += 0.05
        @test emt._statcom_non_observer_native_score(integ, worsened) > 1.0e6
        worsened_pi = deepcopy(integ)
        worsened_pi.runtime.control_state.direct_current_integral_v += 0.05
        @test emt._statcom_non_observer_native_score(integ, worsened_pi) > 1.0e4
    end
end

@testset "series-converter receiving-line current and signed power measurements" begin
    if AIMORA.solver_available()
        emt = AIMORA.EMTStudy

        # SSSC regression at both 10-step (50 us) and 20-step (100 us) checkpoints
        sssc_study = _vsc_facts_test_sssc_study(
            island_start_s=1.5e-3,
            reconnect_time_s=1.6e-3,
            scenario_end_time_s=2.0e-3,
        )
        sssc_integ = AIMORA.prepare_facts_lcc_system(sssc_study)
        prev_sssc_rec_i = nothing
        for ckpt in 1:2
            AIMORA.advance_facts_lcc_system!(sssc_integ, 10)
            live = emt._extended_vsc_measurement(sssc_integ.runtime, sssc_integ.runtime.time_s)
            rec_idx = sssc_integ.recorder.write_index
            load_i = ntuple(p -> sssc_integ.runtime.load_branches[p].i_last, 3)
            rec_i = ntuple(p -> sssc_integ.recorder.line_current_a[p, rec_idx], 3)
            conv_i = ntuple(p -> sssc_integ.runtime.filter_branches[p].i_last, 3)
            @test all(isapprox.(live.grid_current_a, load_i; atol=1.0e-12, rtol=1.0e-12))
            @test all(isapprox.(live.grid_current_a, rec_i; atol=1.0e-12, rtol=1.0e-12))
            @test all(isapprox.(live.converter_current_a, conv_i; atol=1.0e-12, rtol=1.0e-12))
            @test maximum(abs.(collect(live.grid_current_a) .- collect(live.converter_current_a))) > 0.1
            p_grid = sum(live.phase_voltage_v .* live.grid_current_a)
            p_rec = sum(live.phase_voltage_v .* rec_i)
            p_conv = sum(live.phase_voltage_v .* live.converter_current_a)
            @test isapprox(p_grid, p_rec; atol=1.0e-9, rtol=1.0e-12)
            @test abs(p_grid - p_conv) > 10.0
            @test p_grid > 0.0
            @test p_conv < 0.0
            if ckpt == 2 && prev_sssc_rec_i !== nothing
                hm = sssc_integ.runtime.held_measurement
                @test all(isapprox.(hm.grid_current_a, prev_sssc_rec_i; atol=1.0e-12, rtol=1.0e-12))
                @test maximum(abs.(collect(hm.grid_current_a) .- collect(hm.converter_current_a))) > 0.1
                @test sum(hm.phase_voltage_v .* hm.grid_current_a) > 0.0
                @test sum(hm.phase_voltage_v .* hm.converter_current_a) < 0.0
            end
            prev_sssc_rec_i = rec_i
        end

        # Verify shared-DC series mapping on UPFC series unit and both IPFC series lines
        for kind in (
            AIMORA.FACTSLCCSystems.TwoLevelUnifiedPowerFlowControllerSystem,
            AIMORA.FACTSLCCSystems.TwoLineInterlinePowerFlowControllerSystem,
        )
            shared_study = _vsc_facts_test_shared_dc_study(
                kind;
                island_start_s=1.5e-3,
                reconnect_time_s=1.6e-3,
                scenario_end_time_s=2.0e-3,
            )
            shared_integ = AIMORA.prepare_facts_lcc_system(shared_study)
            prev_unit_rec_i = Dict{Int,NTuple{3,Float64}}()
            for ckpt in 1:2
                AIMORA.advance_facts_lcc_system!(shared_integ, 10)
                rec_idx = shared_integ.recorder.write_index
                for (uidx, unit) in enumerate(shared_integ.runtime.units)
                    live = emt._extended_vsc_measurement(unit, shared_integ.runtime.time_s)
                    conv_i = ntuple(p -> unit.filter_branches[p].i_last, 3)
                    @test all(isapprox.(live.converter_current_a, conv_i; atol=1.0e-12, rtol=1.0e-12))
                    if unit.placement === AIMORA.FACTSLCCSystems.SeriesVSCFACTSPlacement
                        line_i = ntuple(p -> unit.line_branches[p].i_last, 3)
                        rec_i = ntuple(p -> shared_integ.recorder.line_current_a[p, unit.line_index, rec_idx], 3)
                        @test all(isapprox.(live.grid_current_a, line_i; atol=1.0e-12, rtol=1.0e-12))
                        @test all(isapprox.(live.grid_current_a, rec_i; atol=1.0e-12, rtol=1.0e-12))
                        @test maximum(abs.(collect(live.grid_current_a) .- collect(live.converter_current_a))) > 0.1
                        p_grid = sum(live.phase_voltage_v .* live.grid_current_a)
                        p_rec = sum(live.phase_voltage_v .* rec_i)
                        @test isapprox(p_grid, p_rec; atol=1.0e-9, rtol=1.0e-12)
                        if ckpt == 2 && haskey(prev_unit_rec_i, uidx)
                            hm = unit.held_measurement
                            @test all(isapprox.(hm.grid_current_a, prev_unit_rec_i[uidx]; atol=1.0e-12, rtol=1.0e-12))
                            @test maximum(abs.(collect(hm.grid_current_a) .- collect(hm.converter_current_a))) > 0.1
                        end
                        prev_unit_rec_i[uidx] = rec_i
                    else
                        shunt_i = emt._shared_dc_vsc_facts_shunt_current(unit)
                        @test all(isapprox.(live.grid_current_a, shunt_i; atol=1.0e-12, rtol=1.0e-12))
                    end
                end
            end
        end
    end
end

