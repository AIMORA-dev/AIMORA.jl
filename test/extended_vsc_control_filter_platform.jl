const ExtendedVSC = AIMORA.SwitchDetailedVSC

struct _CertifiedFilterCapabilityTestBackend <: AIMORA.AbstractAIMORASolverBackend
    caps::Vector{AIMORA.SolverCapability}
end
AIMORA.solver_capabilities(b::_CertifiedFilterCapabilityTestBackend) = b.caps

function sequence_phase_sample(
    angle_rad;
    positive_magnitude_v=0.0,
    positive_angle_rad=0.0,
    negative_magnitude_v=0.0,
    negative_angle_rad=0.0,
    zero_magnitude_v=0.0,
    zero_angle_rad=0.0,
)
    positive_angle = angle_rad + positive_angle_rad
    negative_angle = angle_rad + negative_angle_rad
    zero = zero_magnitude_v * cos(angle_rad + zero_angle_rad)
    return (
        positive_magnitude_v * cos(positive_angle) +
            negative_magnitude_v * cos(negative_angle) + zero,
        positive_magnitude_v * cos(positive_angle - 2.0 * pi / 3.0) +
            negative_magnitude_v * cos(negative_angle + 2.0 * pi / 3.0) + zero,
        positive_magnitude_v * cos(positive_angle + 2.0 * pi / 3.0) +
            negative_magnitude_v * cos(negative_angle - 2.0 * pi / 3.0) + zero,
    )
end

@testset "extended VSC causal rotating sequence extraction" begin
    parameters = ExtendedVSC.ExtendedVSCParameters()
    sequence_state = ExtendedVSC.VSCRotatingSequenceState(parameters)
    sample_count = length(sequence_state.samples)
    omega = 2.0 * pi * parameters.frequency_hz
    extracted = nothing
    for sample_index in 0:(sample_count - 1)
        angle = omega * sample_index * parameters.controller.control_period_s
        phase_voltage = sequence_phase_sample(
            angle;
            positive_magnitude_v=325.0,
            positive_angle_rad=0.23,
            negative_magnitude_v=32.5,
            negative_angle_rad=-0.41,
            zero_magnitude_v=16.25,
            zero_angle_rad=0.67,
        )
        extracted = ExtendedVSC.advance_vsc_sequence_extractor!(
            sequence_state,
            phase_voltage,
            angle,
        )
    end
    @test !isnothing(extracted)
    @test extracted.settled
    @test extracted.positive_magnitude_v ≈ 325.0 atol=2.0e-12
    @test extracted.negative_magnitude_v ≈ 32.5 atol=2.0e-12
    @test extracted.zero_magnitude_v ≈ 16.25 atol=2.0e-12
    @test atan(extracted.positive.quadrature, extracted.positive.direct) ≈
        0.23 atol=2.0e-14
    @test atan(extracted.negative.quadrature, extracted.negative.direct) ≈
        0.41 atol=2.0e-14

    balanced_state = ExtendedVSC.VSCRotatingSequenceState(parameters)
    for sample_index in 0:(sample_count - 1)
        angle = omega * sample_index * parameters.controller.control_period_s
        extracted = ExtendedVSC.advance_vsc_sequence_extractor!(
            balanced_state,
            sequence_phase_sample(angle; positive_magnitude_v=325.0),
            angle,
        )
    end
    @test extracted.positive_magnitude_v ≈ 325.0 atol=2.0e-12
    @test extracted.negative_magnitude_v <= 2.0e-12
    @test extracted.zero_magnitude_v <= 2.0e-12

    reversed_state = ExtendedVSC.VSCRotatingSequenceState(parameters)
    for sample_index in 0:(sample_count - 1)
        angle = omega * sample_index * parameters.controller.control_period_s
        phase_voltage = sequence_phase_sample(angle; positive_magnitude_v=325.0)
        extracted = ExtendedVSC.advance_vsc_sequence_extractor!(
            reversed_state,
            (phase_voltage[1], phase_voltage[3], phase_voltage[2]),
            angle,
        )
    end
    @test extracted.positive_magnitude_v <= 2.0e-12
    @test extracted.negative_magnitude_v ≈ 325.0 atol=2.0e-12

    checkpoint_state = ExtendedVSC.VSCRotatingSequenceState(parameters)
    for sample_index in 0:(sample_count ÷ 2 - 1)
        angle = omega * sample_index * parameters.controller.control_period_s
        ExtendedVSC.advance_vsc_sequence_extractor!(
            checkpoint_state,
            sequence_phase_sample(
                angle;
                positive_magnitude_v=325.0,
                negative_magnitude_v=16.25,
            ),
            angle,
        )
    end
    restored_state = deepcopy(checkpoint_state)
    for sample_index in (sample_count ÷ 2):(sample_count + 10)
        angle = omega * sample_index * parameters.controller.control_period_s
        phase_voltage = sequence_phase_sample(
            angle;
            positive_magnitude_v=325.0,
            negative_magnitude_v=16.25,
        )
        original_result = ExtendedVSC.advance_vsc_sequence_extractor!(
            checkpoint_state,
            phase_voltage,
            angle,
        )
        restored_result = ExtendedVSC.advance_vsc_sequence_extractor!(
            restored_state,
            phase_voltage,
            angle,
        )
        @test original_result == restored_result
    end
    @test checkpoint_state.samples == restored_state.samples
    @test checkpoint_state.next_sample_index == restored_state.next_sample_index
end

@testset "extended VSC public control and refusal contracts" begin
    @test ExtendedVSC.extended_vsc_contract().id ==
        :extended_switch_detailed_vsc_platform

    active_priority = ExtendedVSC.project_vsc_current_reference(
        200.0,
        100.0,
        180.0,
        ExtendedVSC.ActiveCurrentPriority,
    )
    @test active_priority == (direct=180.0, quadrature=0.0, limited=true)
    reactive_priority = ExtendedVSC.project_vsc_current_reference(
        200.0,
        100.0,
        180.0,
        ExtendedVSC.ReactiveCurrentPriority,
    )
    @test reactive_priority.direct ≈ sqrt(180.0^2 - 100.0^2)
    @test reactive_priority.quadrature == 100.0
    vector_priority = ExtendedVSC.project_vsc_current_reference(
        200.0,
        100.0,
        180.0,
        ExtendedVSC.VectorMagnitudePriority,
    )
    @test hypot(vector_priority.direct, vector_priority.quadrature) ≈ 180.0
    @test vector_priority.direct / vector_priority.quadrature ≈ 2.0

    three_wire_duties = ExtendedVSC.extended_vsc_modulation_duties(
        (240.0, -120.0, -120.0),
        70.0,
        800.0,
        ExtendedVSC.ThreeWireForm,
    )
    @test collect(three_wire_duties) ≈ [0.725, 0.275, 0.275, 0.5]
    four_wire_duties = ExtendedVSC.extended_vsc_modulation_duties(
        (240.0, -120.0, -120.0),
        70.0,
        800.0,
        ExtendedVSC.FourWireForm,
    )
    @test all(0.02 .<= collect(four_wire_duties) .<= 0.98)
    @test four_wire_duties[1] - four_wire_duties[4] ≈ (240.0 - 70.0) / 800.0

    @test_throws ArgumentError ExtendedVSC.validate_extended_vsc_parameters(
        ExtendedVSC.ExtendedVSCParameters(
            scenario=ExtendedVSC.ExtendedVSCScenarioParameters(
                zero_sequence_voltage_ratio=0.05,
            ),
        ),
    )
    @test_throws ArgumentError ExtendedVSC.validate_extended_vsc_parameters(
        ExtendedVSC.ExtendedVSCParameters(
            controller=ExtendedVSC.ExtendedVSCControlParameters(
                selected_harmonic_orders=(1, 5, 5),
            ),
        ),
    )
    @test_throws ArgumentError ExtendedVSC.validate_extended_vsc_parameters(
        ExtendedVSC.ExtendedVSCParameters(
            controller=ExtendedVSC.ExtendedVSCControlParameters(
                virtual_inertia_w_s2_per_rad=0.0,
            ),
        ),
    )

    stale_parameters = ExtendedVSC.ExtendedVSCParameters()
    stale_state = ExtendedVSC.ExtendedVSCControlState(stale_parameters)
    stale_measurement = ExtendedVSC.ExtendedVSCMeasurement(
        (325.0, -162.5, -162.5),
        (0.0, 0.0, 0.0),
        (0.0, 0.0, 0.0),
        (325.0, -162.5, -162.5),
        0.0,
        800.0,
        2.0e-3,
    )
    stale_request = ExtendedVSC.ExtendedVSCPlantRequest(
        timestamp_s=0.0,
        valid_until_s=1.0e-3,
    )
    stale_command = ExtendedVSC.compute_extended_vsc_control!(
        stale_state,
        stale_measurement,
        stale_request,
        stale_parameters,
    )
    @test stale_command.mode === ExtendedVSC.VSCBlockedOperation
    @test stale_command.request_disposition === ExtendedVSC.VSCPlantRequestStale
    @test stale_command.duties == (0.5, 0.5, 0.5, 0.5)
    @test stale_state.refusal_count == 1
    @test stale_state.sequence.retained_sample_count == 0
end

@testset "extended VSC controller-family equations" begin
    request = ExtendedVSC.ExtendedVSCPlantRequest(
        active_power_reference_w=0.0,
        reactive_power_reference_var=0.0,
    )
    for family in (
        ExtendedVSC.SynchronousPLLGridFollowing,
        ExtendedVSC.StationaryResonantGridFollowing,
        ExtendedVSC.PowerDroopGridForming,
        ExtendedVSC.VirtualSynchronousGridForming,
    )
        parameters = ExtendedVSC.ExtendedVSCParameters(
            controller=ExtendedVSC.ExtendedVSCControlParameters(family=family),
        )
        state = ExtendedVSC.ExtendedVSCControlState(parameters)
        sample_count = length(state.sequence.samples)
        omega = 2.0 * pi * parameters.frequency_hz
        command = nothing
        for sample_index in 0:(sample_count - 1)
            angle = state.angle_rad
            phase_voltage = sequence_phase_sample(
                angle;
                positive_magnitude_v=325.0,
                negative_magnitude_v=16.25,
            )
            measurement = ExtendedVSC.ExtendedVSCMeasurement(
                phase_voltage,
                (0.0, 0.0, 0.0),
                (0.0, 0.0, 0.0),
                phase_voltage,
                0.0,
                800.0,
                sample_index * parameters.controller.control_period_s,
            )
            command = ExtendedVSC.compute_extended_vsc_control!(
                state,
                measurement,
                request,
                parameters,
            )
        end
        @test !isnothing(command)
        @test command.controller_family === family
        @test command.sequence_extractor_settled
        @test command.positive_sequence_voltage_v ≈ 325.0 atol=2.0e-10
        @test command.negative_sequence_voltage_v ≈ 16.25 atol=2.0e-10
        @test command.zero_sequence_voltage_v <= 2.0e-12
        @test all(isfinite, command.duties)
        @test all(parameters.minimum_duty .<= collect(command.duties) .<=
            parameters.maximum_duty)
        @test state.sample_count == sample_count
        if family in (
            ExtendedVSC.SynchronousPLLGridFollowing,
            ExtendedVSC.StationaryResonantGridFollowing,
        )
            @test command.frequency_hz ≈ parameters.frequency_hz atol=1.0e-11
            @test state.pll_locked
        else
            @test !state.pll_locked
        end
    end

    droop_control = ExtendedVSC.ExtendedVSCControlParameters(
        family=ExtendedVSC.PowerDroopGridForming,
    )
    droop_parameters = ExtendedVSC.ExtendedVSCParameters(controller=droop_control)
    droop_state = ExtendedVSC.ExtendedVSCControlState(droop_parameters)
    droop_request = ExtendedVSC.ExtendedVSCPlantRequest(
        active_power_reference_w=10.0e3,
        reactive_power_reference_var=0.0,
    )
    droop_measurement = ExtendedVSC.ExtendedVSCMeasurement(
        (325.0, -162.5, -162.5),
        (0.0, 0.0, 0.0),
        (0.0, 0.0, 0.0),
        (325.0, -162.5, -162.5),
        0.0,
        800.0,
        0.0,
    )
    droop_command = ExtendedVSC.compute_extended_vsc_control!(
        droop_state,
        droop_measurement,
        droop_request,
        droop_parameters,
    )
    expected_droop_frequency = droop_request.frequency_reference_hz +
        droop_control.active_power_frequency_droop_rad_per_ws *
        droop_request.active_power_reference_w / (2.0 * pi)
    @test droop_command.frequency_hz ≈ expected_droop_frequency atol=1.0e-12

    swing_control = ExtendedVSC.ExtendedVSCControlParameters(
        family=ExtendedVSC.VirtualSynchronousGridForming,
    )
    swing_parameters = ExtendedVSC.ExtendedVSCParameters(controller=swing_control)
    swing_state = ExtendedVSC.ExtendedVSCControlState(swing_parameters)
    swing_command = ExtendedVSC.compute_extended_vsc_control!(
        swing_state,
        droop_measurement,
        droop_request,
        swing_parameters,
    )
    expected_swing_frequency = droop_request.frequency_reference_hz +
        swing_control.control_period_s * droop_request.active_power_reference_w /
        swing_control.virtual_inertia_w_s2_per_rad / (2.0 * pi)
    @test swing_command.frequency_hz ≈ expected_swing_frequency atol=1.0e-12

    pr_parameters = ExtendedVSC.ExtendedVSCParameters(
        controller=ExtendedVSC.ExtendedVSCControlParameters(
            family=ExtendedVSC.StationaryResonantGridFollowing,
            selected_harmonic_orders=(1,),
        ),
    )
    pr_state = ExtendedVSC.ExtendedVSCControlState(pr_parameters)
    pr_request = ExtendedVSC.ExtendedVSCPlantRequest(active_power_reference_w=20.0e3)
    ExtendedVSC.compute_extended_vsc_control!(
        pr_state,
        droop_measurement,
        pr_request,
        pr_parameters,
    )
    @test pr_state.resonant_alpha[1].derivative_state != 0.0
    @test all(
        resonator -> resonator.derivative_state == 0.0 && resonator.integral_state == 0.0,
        pr_state.resonant_alpha[2:end],
    )

    four_wire_parameters = ExtendedVSC.ExtendedVSCParameters(
        wire_form=ExtendedVSC.FourWireForm,
        scenario=ExtendedVSC.ExtendedVSCScenarioParameters(
            zero_sequence_voltage_ratio=0.05,
        ),
    )
    four_wire_state = ExtendedVSC.ExtendedVSCControlState(four_wire_parameters)
    four_wire_voltage = sequence_phase_sample(
        0.0;
        positive_magnitude_v=325.0,
        zero_magnitude_v=16.25,
    )
    four_wire_command = ExtendedVSC.compute_extended_vsc_control!(
        four_wire_state,
        ExtendedVSC.ExtendedVSCMeasurement(
            four_wire_voltage,
            (0.0, 0.0, 0.0),
            (0.0, 0.0, 0.0),
            four_wire_voltage,
            0.0,
            800.0,
            0.0,
        ),
        request,
        four_wire_parameters,
    )
    @test abs(sum(four_wire_command.phase_current_reference_a)) > 0.0
    @test four_wire_command.duties[4] != 0.5

    if AIMORA.solver_available()
        vsc_params = ExtendedVSC.ExtendedVSCParameters(
            controller=ExtendedVSC.ExtendedVSCControlParameters(control_delay_s=5.0e-6),
            carrier_frequency_hz=5.0e3,
            scheduler_tick_s=5.0e-6,
            timestep_s=5.0e-6,
            commutation_dead_time_s=5.0e-6,
            minimum_gate_pulse_width_s=5.0e-6,
            scenario=ExtendedVSC.ExtendedVSCScenarioParameters(
                fault_start_s=0.3e-3,
                fault_end_s=0.4e-3,
                dc_sag_start_s=0.5e-3,
                dc_sag_end_s=0.6e-3,
                block_time_s=0.65e-3,
                restart_time_s=0.75e-3,
                island_start_s=0.8e-3,
                reconnect_time_s=0.9e-3,
                end_time_s=1.0e-3,
            ),
        )
        integrator = AIMORA.EMTStudy.configure_extended_vsc(vsc_params)
        rt = integrator.runtime
        txn = integrator.transaction
        AIMORA.EMTStudy._begin_extended_vsc_transaction!(txn)
        orig_v = copy(AIMORA.NonlinearNodal.nonlinear_linear_system(rt.nonlinear_system).v)
        orig_pll_int = rt.control_state.pll_integral_rad_per_s
        orig_id_int = rt.control_state.direct_current_integral_v
        orig_dispatch = rt.dispatch_count
        orig_occ_len = length(rt.boundary_occurrences)

        AIMORA.NonlinearNodal.nonlinear_linear_system(rt.nonlinear_system).v .+= 123.45
        rt.control_state.pll_integral_rad_per_s += 9.87
        rt.control_state.direct_current_integral_v -= 4.32
        rt.dispatch_count += 42
        rt.cumulative_energy_residual_j += 55.0

        AIMORA.EMTStudy._restore_extended_vsc_transaction!(txn)
        @test AIMORA.NonlinearNodal.nonlinear_linear_system(rt.nonlinear_system).v == orig_v
        @test rt.control_state.pll_integral_rad_per_s == orig_pll_int
        @test rt.control_state.direct_current_integral_v == orig_id_int
        @test rt.dispatch_count == orig_dispatch
        @test length(rt.boundary_occurrences) == orig_occ_len
        @test rt.cumulative_energy_residual_j == 0.0
        @test txn.checkpoint.control_state !== rt.control_state
        @test txn.checkpoint.protection !== rt.protection
        @test txn.checkpoint.boundary_occurrences !== rt.boundary_occurrences

        AIMORA.EMTStudy._begin_extended_vsc_transaction!(txn)
        AIMORA.EMTStudy._commit_extended_vsc_transaction!(txn)
        alloc_txn = @allocated begin
            AIMORA.EMTStudy._begin_extended_vsc_transaction!(txn)
            AIMORA.EMTStudy._commit_extended_vsc_transaction!(txn)
        end
        @test alloc_txn < 32_768
        @test (@allocated AIMORA.EMTStudy._extended_vsc_transaction_restorer!(txn)) == 0

        # Concurrent instance isolation and forced same-slot atomic cache safety across rollbacks
        integrators = [AIMORA.EMTStudy.configure_extended_vsc(vsc_params) for _ in 1:6]
        txns = [ig.transaction for ig in integrators]
        restorers = [AIMORA.EMTStudy._extended_vsc_transaction_restorer!(tx) for tx in txns]
        @test length(unique(objectid.(restorers))) == length(txns)

        # Force colliding atomic-slot updates across distinct transactions and verify strict identity binding
        shared_slot = AIMORA.EMTStudy._EXTENDED_VSC_RESTORER_SLOTS[1]
        for _ in 1:64
            for (idx, tx) in enumerate(txns)
                AIMORA.EMTStudy._extended_vsc_transaction_restorer_slow!(tx, shared_slot)
                @test AIMORA.EMTStudy._extended_vsc_transaction_restorer!(tx) === restorers[idx]
            end
        end

        baseline_id_ints = [ig.runtime.control_state.direct_current_integral_v for ig in integrators]
        @sync for (idx, ig) in enumerate(integrators)
            Threads.@spawn begin
                local_tx = ig.transaction
                local_rt = ig.runtime
                expected_restorer = restorers[idx]
                for step in 1:25
                    @test AIMORA.EMTStudy._extended_vsc_transaction_restorer!(local_tx) === expected_restorer
                    AIMORA.EMTStudy._begin_extended_vsc_transaction!(local_tx)
                    local_rt.control_state.direct_current_integral_v += 10.0 * idx + step
                    yield()
                    AIMORA.EMTStudy._restore_extended_vsc_transaction!(local_tx)
                    @test local_rt.control_state.direct_current_integral_v == baseline_id_ints[idx]
                end
            end
        end
        # Active-transaction guard: in-place capture must refuse before mutating destination
        # across both public nonlinear_system.transaction and solver-owned fast_transaction.
        guard_integrator = AIMORA.EMTStudy.configure_extended_vsc(vsc_params)
        guard_rt = guard_integrator.runtime
        guard_txn = guard_integrator.transaction
        guard_ns = guard_rt.nonlinear_system
        guard_restorer = AIMORA.EMTStudy._extended_vsc_transaction_restorer!(guard_txn)
        guard_cp = AIMORA.EMTStudy._extended_vsc_runtime_checkpoint(guard_rt)
        expected_cp_v = copy(guard_cp.nonlinear_network.accepted_state.linear_system.v)
        expected_cp_id_int = guard_cp.control_state.direct_current_integral_v
        expected_cp_dispatch = guard_cp.dispatch_count
        expected_cp_occ_len = length(guard_cp.boundary_occurrences)

        # 1. Public nonlinear_system.transaction active -> throw without mutating guard_cp
        AIMORA.OVER16TimestepIntegration.begin_timestep_transaction!(guard_ns.transaction)
        try
            AIMORA.NonlinearNodal.nonlinear_linear_system(guard_ns).v .+= 77.5
            guard_rt.control_state.direct_current_integral_v += 11.25
            guard_rt.dispatch_count += 9
            @test_throws ArgumentError AIMORA.EMTStudy._capture_extended_vsc_runtime!(
                guard_cp,
                guard_rt,
                guard_restorer,
            )
            @test_throws ArgumentError AIMORA.EMTStudy._begin_extended_vsc_transaction!(guard_txn)
            @test !guard_txn.active
            @test guard_cp.nonlinear_network.accepted_state.linear_system.v == expected_cp_v
            @test guard_cp.control_state.direct_current_integral_v == expected_cp_id_int
            @test guard_cp.dispatch_count == expected_cp_dispatch
            @test length(guard_cp.boundary_occurrences) == expected_cp_occ_len
        finally
            AIMORA.OVER16TimestepIntegration.restore_timestep_transaction!(guard_ns.transaction)
        end
        @test AIMORA.NonlinearNodal.nonlinear_linear_system(guard_ns).v == expected_cp_v

        # 2. Solver-owned fast_transaction active (distinct from guard_ns.transaction) ->
        # throw without mutating guard_cp and roll back cleanly.
        if isdefined(AIMORA.NonlinearNodal, :_step_transaction!)
            fast_tx = AIMORA.NonlinearNodal._step_transaction!(guard_ns)
            if fast_tx !== guard_ns.transaction
                guard_rt.control_state.direct_current_integral_v = expected_cp_id_int
                guard_rt.dispatch_count = expected_cp_dispatch
                AIMORA.OVER16TimestepIntegration.begin_timestep_transaction!(fast_tx)
                try
                    @test !AIMORA.OVER16TimestepIntegration.timestep_transaction_active(
                        guard_ns.transaction,
                    )
                    AIMORA.NonlinearNodal.nonlinear_linear_system(guard_ns).v .-= 42.25
                    guard_rt.control_state.direct_current_integral_v -= 6.5
                    guard_rt.dispatch_count += 5
                    @test_throws ArgumentError AIMORA.EMTStudy._capture_extended_vsc_runtime!(
                        guard_cp,
                        guard_rt,
                        guard_restorer,
                    )
                    @test_throws ArgumentError AIMORA.EMTStudy._begin_extended_vsc_transaction!(
                        guard_txn,
                    )
                    @test !guard_txn.active
                    @test guard_cp.nonlinear_network.accepted_state.linear_system.v == expected_cp_v
                    @test guard_cp.control_state.direct_current_integral_v == expected_cp_id_int
                    @test guard_cp.dispatch_count == expected_cp_dispatch
                    @test length(guard_cp.boundary_occurrences) == expected_cp_occ_len
                finally
                    AIMORA.OVER16TimestepIntegration.restore_timestep_transaction!(fast_tx)
                end
                @test AIMORA.NonlinearNodal.nonlinear_linear_system(guard_ns).v == expected_cp_v
            end
        end

        @testset "certified post-switch remainder, attosecond precision, clock edges, and source-boundary ordering" begin
            E = AIMORA.EMTStudy
            NL = AIMORA.Nonlinear

            # 1. Source-boundary ordering: protection sees left (pre-fault) state before source resolution,
            #    while measurement/control observe the resolved right (post-fault) state.
            dt_src = 1.0e-6
            t_fault = 5 * dt_src
            scen_fault = ExtendedVSC.ExtendedVSCScenarioParameters(
                fault_kind=:three_phase,
                faulted_phases=(1, 2, 3),
                fault_voltage_factor=0.25,
                fault_start_s=t_fault,
                fault_end_s=10 * dt_src,
                zero_sequence_voltage_ratio=0.03,
            )
            p_fault = ExtendedVSC.ExtendedVSCParameters(
                controller=ExtendedVSC.ExtendedVSCControlParameters(
                    family=ExtendedVSC.PowerDroopGridForming,
                    control_period_s=5.0e-6,
                    control_delay_s=5.0e-6,
                ),
                filter=ExtendedVSC.ExtendedVSCFilterParameters(family=ExtendedVSC.LCLFilter),
                wire_form=ExtendedVSC.FourWireForm,
                scenario=scen_fault,
                protection=ExtendedVSC.ExtendedVSCProtectionParameters(
                    minimum_phase_rms_voltage_v=150.0,
                    trip_delay_s=1.0e-6,
                ),
            )
            ig_fault = E.configure_extended_vsc(
                p_fault;
                plant_request=ExtendedVSC.ExtendedVSCPlantRequest(available_active_power_w=p_fault.rated_power_va),
            )
            for _ in 1:4
                @test E.advance_extended_vsc!(ig_fault; certified_filter_flow=true)
            end
            @test !ig_fault.runtime.protection.tripped
            @test !isfinite(ig_fault.runtime.protection.violation_start_s)
            @test E.advance_extended_vsc!(ig_fault; certified_filter_flow=true)
            @test !ig_fault.runtime.protection.tripped
            @test !isfinite(ig_fault.runtime.protection.violation_start_s)
            clarke_v = ExtendedVSC.clarke_transform(ig_fault.runtime.held_measurement.phase_voltage_v)
            @test hypot(clarke_v.alpha, clarke_v.beta) / sqrt(2.0) < 100.0

            # 1b. Shared boundary chronology: distinct physical times separated by 1 ULP
            #     (±prevfloat/nextfloat) must preserve exact order and match +10 ns controls
            #     without merging across drain tolerance; true coincidence applies both at t;
            #     non-certified paths refuse unresolvable 1-ULP separation atomically.
            make_chronology_ig = (block_t, fault_t) -> begin
                sc = ExtendedVSC.ExtendedVSCScenarioParameters(
                    fault_kind=:three_phase,
                    faulted_phases=(1, 2, 3),
                    fault_voltage_factor=0.25,
                    fault_start_s=fault_t,
                    fault_end_s=10 * dt_src,
                    block_time_s=block_t,
                    restart_time_s=12 * dt_src,
                    zero_sequence_voltage_ratio=0.03,
                )
                pr = ExtendedVSC.ExtendedVSCParameters(
                    controller=ExtendedVSC.ExtendedVSCControlParameters(
                        family=ExtendedVSC.PowerDroopGridForming,
                        control_period_s=5.0e-6,
                        control_delay_s=5.0e-6,
                    ),
                    filter=ExtendedVSC.ExtendedVSCFilterParameters(family=ExtendedVSC.LCLFilter),
                    wire_form=ExtendedVSC.FourWireForm,
                    scenario=sc,
                    protection=ExtendedVSC.ExtendedVSCProtectionParameters(
                        minimum_phase_rms_voltage_v=150.0,
                        trip_delay_s=1.0e-6,
                    ),
                )
                E.configure_extended_vsc(
                    pr;
                    plant_request=ExtendedVSC.ExtendedVSCPlantRequest(available_active_power_w=pr.rated_power_va),
                )
            end

            # Command first (block=t, fault=nextfloat(t)) vs +10 ns delayed fault control
            ig_cmd_1ulp = make_chronology_ig(t_fault, nextfloat(t_fault))
            ig_cmd_10ns = make_chronology_ig(t_fault, t_fault + 10.0e-9)
            for _ in 1:5
                @test E.advance_extended_vsc!(ig_cmd_1ulp; certified_filter_flow=true)
                @test E.advance_extended_vsc!(ig_cmd_10ns; certified_filter_flow=true)
            end
            @test ig_cmd_1ulp.runtime.bridge_topology.blocked
            @test ig_cmd_1ulp.runtime.control_state.mode === ExtendedVSC.VSCBlockedOperation
            @test !isfinite(ig_cmd_1ulp.runtime.protection.violation_start_s)
            @test ig_cmd_1ulp.runtime.held_measurement.phase_voltage_v[1] ==
                ig_cmd_10ns.runtime.held_measurement.phase_voltage_v[1]
            @test ig_cmd_1ulp.recorder.grid_voltage_v[1, ig_cmd_1ulp.recorder.write_index] ==
                ig_cmd_10ns.recorder.grid_voltage_v[1, ig_cmd_10ns.recorder.write_index]
            @test ig_cmd_1ulp.runtime.held_measurement.phase_voltage_v[1] > 300.0
            @test length(ig_cmd_1ulp.runtime.boundary_occurrences) == 1
            @test ig_cmd_1ulp.runtime.boundary_occurrences[1].name === :commanded_block
            @test ig_cmd_1ulp.runtime.boundary_occurrences[1].time_s == t_fault
            @test ig_cmd_1ulp.runtime.boundary_plan[ig_cmd_1ulp.runtime.next_boundary_index][1] === :fault_begins
            @test ig_cmd_1ulp.runtime.boundary_plan[ig_cmd_1ulp.runtime.next_boundary_index][2] == nextfloat(t_fault)

            # Forced recorder-failure rollback on receiver step 6 (cmd first) + cold restart parity
            ig_cmd_rb = deepcopy(ig_cmd_1ulp)
            cmd_v5 = copy(E._extended_vsc_linear_system(ig_cmd_rb.runtime).v)
            cmd_occ5 = copy(ig_cmd_rb.runtime.boundary_occurrences)
            cmd_nb5 = ig_cmd_rb.runtime.next_boundary_index
            cmd_sched5 = copy(ig_cmd_rb.scheduler.occurrences)
            resize!(ig_cmd_rb.recorder.time_s, ig_cmd_rb.recorder.write_index)
            @test_throws BoundsError E.advance_extended_vsc!(ig_cmd_rb; certified_filter_flow=true)
            @test ig_cmd_rb.failed && !ig_cmd_rb.transaction.active && ig_cmd_rb.accepted_step_index == 5
            @test E._extended_vsc_linear_system(ig_cmd_rb.runtime).v == cmd_v5
            @test ig_cmd_rb.runtime.boundary_occurrences == cmd_occ5
            @test ig_cmd_rb.runtime.next_boundary_index == cmd_nb5
            @test ig_cmd_rb.scheduler.occurrences == cmd_sched5

            mktempdir() do dir
                ckpt = joinpath(dir, "cmd_first_step5.ckpt")
                E.write_extended_vsc_checkpoint(ckpt, ig_cmd_1ulp)
                ig_cmd_re = E.read_extended_vsc_checkpoint(ckpt)
                @test E.advance_extended_vsc!(ig_cmd_1ulp; certified_filter_flow=true)
                @test E.advance_extended_vsc!(ig_cmd_re; certified_filter_flow=true)
                @test E._extended_vsc_linear_system(ig_cmd_1ulp.runtime).v ==
                    E._extended_vsc_linear_system(ig_cmd_re.runtime).v
                @test ig_cmd_1ulp.runtime.boundary_occurrences == ig_cmd_re.runtime.boundary_occurrences
            end
            @test length(ig_cmd_1ulp.runtime.boundary_occurrences) == 2
            @test [o.name for o in ig_cmd_1ulp.runtime.boundary_occurrences] == [:commanded_block, :fault_begins]
            @test ig_cmd_1ulp.runtime.boundary_occurrences[1].time_s == t_fault
            @test ig_cmd_1ulp.runtime.boundary_occurrences[2].time_s == nextfloat(t_fault)
            @test ig_cmd_1ulp.runtime.boundary_occurrences[1].time_s < ig_cmd_1ulp.runtime.boundary_occurrences[2].time_s
            @test ig_cmd_1ulp.recorder.grid_voltage_v[1, ig_cmd_1ulp.recorder.write_index] < 120.0
            @test ig_cmd_1ulp.runtime.boundary_plan[ig_cmd_1ulp.runtime.next_boundary_index][1] === :fault_clears

            # Fault first (fault=t, block=nextfloat(t)) vs +10 ns delayed block control
            ig_flt_1ulp = make_chronology_ig(nextfloat(t_fault), t_fault)
            ig_flt_10ns = make_chronology_ig(t_fault + 10.0e-9, t_fault)
            for _ in 1:5
                @test E.advance_extended_vsc!(ig_flt_1ulp; certified_filter_flow=true)
                @test E.advance_extended_vsc!(ig_flt_10ns; certified_filter_flow=true)
            end
            @test !ig_flt_1ulp.runtime.bridge_topology.blocked
            @test !ig_flt_10ns.runtime.bridge_topology.blocked
            @test ig_flt_1ulp.runtime.control_state.mode === ExtendedVSC.VSCNormalOperation
            @test !isfinite(ig_flt_1ulp.runtime.protection.violation_start_s)
            @test ig_flt_1ulp.runtime.held_measurement.phase_voltage_v[1] ==
                ig_flt_10ns.runtime.held_measurement.phase_voltage_v[1]
            @test ig_flt_1ulp.recorder.grid_voltage_v[1, ig_flt_1ulp.recorder.write_index] ==
                ig_flt_10ns.recorder.grid_voltage_v[1, ig_flt_10ns.recorder.write_index]
            @test ig_flt_1ulp.runtime.held_measurement.phase_voltage_v[1] < 120.0
            @test length(ig_flt_1ulp.runtime.boundary_occurrences) == 1
            @test ig_flt_1ulp.runtime.boundary_occurrences[1].name === :fault_begins
            @test ig_flt_1ulp.runtime.boundary_occurrences[1].time_s == t_fault
            @test ig_flt_1ulp.runtime.boundary_plan[ig_flt_1ulp.runtime.next_boundary_index][1] === :commanded_block
            @test ig_flt_1ulp.runtime.boundary_plan[ig_flt_1ulp.runtime.next_boundary_index][2] == nextfloat(t_fault)

            # Forced recorder-failure rollback on receiver step 6 (fault first) + cold restart parity
            ig_flt_rb = deepcopy(ig_flt_1ulp)
            flt_v5 = copy(E._extended_vsc_linear_system(ig_flt_rb.runtime).v)
            flt_occ5 = copy(ig_flt_rb.runtime.boundary_occurrences)
            flt_nb5 = ig_flt_rb.runtime.next_boundary_index
            resize!(ig_flt_rb.recorder.time_s, ig_flt_rb.recorder.write_index)
            @test_throws BoundsError E.advance_extended_vsc!(ig_flt_rb; certified_filter_flow=true)
            @test ig_flt_rb.failed && !ig_flt_rb.transaction.active && ig_flt_rb.accepted_step_index == 5
            @test !ig_flt_rb.runtime.bridge_topology.blocked
            @test E._extended_vsc_linear_system(ig_flt_rb.runtime).v == flt_v5
            @test ig_flt_rb.runtime.boundary_occurrences == flt_occ5
            @test ig_flt_rb.runtime.next_boundary_index == flt_nb5

            @test E.advance_extended_vsc!(ig_flt_1ulp; certified_filter_flow=true)
            @test ig_flt_1ulp.runtime.bridge_topology.blocked
            @test [o.name for o in ig_flt_1ulp.runtime.boundary_occurrences] == [:fault_begins, :commanded_block]
            @test ig_flt_1ulp.runtime.boundary_occurrences[1].time_s == t_fault
            @test ig_flt_1ulp.runtime.boundary_occurrences[2].time_s == nextfloat(t_fault)
            @test ig_flt_1ulp.runtime.boundary_plan[ig_flt_1ulp.runtime.next_boundary_index][1] === :fault_clears

            # True coincidence (block=t, fault=t)
            ig_coinc = make_chronology_ig(t_fault, t_fault)
            for _ in 1:5
                @test E.advance_extended_vsc!(ig_coinc; certified_filter_flow=true)
            end
            @test ig_coinc.runtime.bridge_topology.blocked
            @test !isfinite(ig_coinc.runtime.protection.violation_start_s)
            @test ig_coinc.runtime.held_measurement.phase_voltage_v[1] < 120.0
            @test [o.name for o in ig_coinc.runtime.boundary_occurrences] == [:commanded_block, :fault_begins]
            @test all(o -> o.time_s == t_fault, ig_coinc.runtime.boundary_occurrences)
            @test ig_coinc.runtime.boundary_plan[ig_coinc.runtime.next_boundary_index][1] === :fault_clears
            @test E.advance_extended_vsc!(ig_coinc; certified_filter_flow=true)

            # Minus-1-ULP (prevfloat(t) before t) in both orders + fault@prevfloat(t), block@8dt
            # Verify all tick-5 tasks execute at exact t_fault (never early at prevfloat(t_fault)),
            # protection trips at t_fault, pending tick-10 command is Blocked when blocked at t_fault,
            # and cold restart + late rollback preserve exact state.
            ig_prev_cmd = make_chronology_ig(prevfloat(t_fault), t_fault)
            ig_prev_flt = make_chronology_ig(t_fault, prevfloat(t_fault))
            ig_prev_flt_8dt = make_chronology_ig(8 * dt_src, prevfloat(t_fault))
            ig_10ns_flt_8dt = make_chronology_ig(8 * dt_src, t_fault - 10.0e-9)
            for _ in 1:5
                @test E.advance_extended_vsc!(ig_prev_cmd; certified_filter_flow=true)
                @test E.advance_extended_vsc!(ig_prev_flt; certified_filter_flow=true)
                @test E.advance_extended_vsc!(ig_prev_flt_8dt; certified_filter_flow=true)
                @test E.advance_extended_vsc!(ig_10ns_flt_8dt; certified_filter_flow=true)
            end
            @test [o.name for o in ig_prev_cmd.runtime.boundary_occurrences] == [:commanded_block, :fault_begins]
            @test [o.time_s for o in ig_prev_cmd.runtime.boundary_occurrences] == [prevfloat(t_fault), t_fault]
            @test !isfinite(ig_prev_cmd.runtime.protection.violation_start_s)
            @test [o.name for o in ig_prev_flt.runtime.boundary_occurrences] == [:fault_begins, :commanded_block]
            @test [o.time_s for o in ig_prev_flt.runtime.boundary_occurrences] == [prevfloat(t_fault), t_fault]
            @test ig_prev_flt.runtime.protection.violation_start_s == t_fault
            tick5_prev_flt = [o for o in ig_prev_flt.scheduler.occurrences if o.tick == 5]
            @test length(tick5_prev_flt) == 4
            @test all(o.time_s == t_fault for o in tick5_prev_flt)
            ctrl_tasks_pf = [t for t in ig_prev_flt.scheduler.tasks if t isa AIMORA.OVER16TimestepIntegration.ExactSampledControlTask]
            @test length(ctrl_tasks_pf) == 1 && !isempty(ctrl_tasks_pf[1].pending)
            @test ctrl_tasks_pf[1].pending[end].release_tick == 10
            @test ctrl_tasks_pf[1].pending[end].value.mode === ExtendedVSC.VSCBlockedOperation

            # fault@prevfloat(t), block@8dt: all 4 tick-5 tasks execute at exact t_fault (never prevfloat(t_fault)),
            # protection sees faulted voltage and sets violation_start_s == t_fault matching t-10ns control.
            tick5_pf8 = [o for o in ig_prev_flt_8dt.scheduler.occurrences if o.tick == 5]
            @test length(tick5_pf8) == 4
            @test all(o.time_s == t_fault for o in tick5_pf8)
            @test ig_prev_flt_8dt.runtime.protection.violation_start_s == t_fault
            @test ig_10ns_flt_8dt.runtime.protection.violation_start_s == t_fault
            # Cold restart across step 5 -> 6 and late recorder rollback
            ig_pf8_re = mktempdir() do dir
                p = joinpath(dir, "pf8_step5.ckpt")
                E.write_extended_vsc_checkpoint(p, ig_prev_flt_8dt)
                E.read_extended_vsc_checkpoint(p)
            end
            ig_pf8_rb = deepcopy(ig_prev_flt_8dt)
            resize!(ig_pf8_rb.recorder.time_s, ig_pf8_rb.recorder.write_index)
            @test_throws BoundsError E.advance_extended_vsc!(ig_pf8_rb; certified_filter_flow=true)
            @test ig_pf8_rb.failed && !ig_pf8_rb.transaction.active && ig_pf8_rb.accepted_step_index == 5
            @test ig_pf8_rb.runtime.protection.violation_start_s == t_fault
            @test E.advance_extended_vsc!(ig_prev_cmd; certified_filter_flow=true)
            @test E.advance_extended_vsc!(ig_prev_flt; certified_filter_flow=true)
            @test E.advance_extended_vsc!(ig_prev_flt_8dt; certified_filter_flow=true)
            @test E.advance_extended_vsc!(ig_pf8_re; certified_filter_flow=true)
            @test ig_pf8_re.recorder.grid_voltage_v[1, 7] == ig_prev_flt_8dt.recorder.grid_voltage_v[1, 7]
            @test ig_pf8_re.runtime.protection.violation_start_s == ig_prev_flt_8dt.runtime.protection.violation_start_s

            # Non-certified fixed-tolerance path refuses unresolvable 1-ULP separation atomically
            for (bt, ft, first_name) in (
                (t_fault, nextfloat(t_fault), :commanded_block),
                (nextfloat(t_fault), t_fault, :fault_begins),
            )
                ig_nc = make_chronology_ig(bt, ft)
                for _ in 1:5
                    @test E.advance_extended_vsc!(ig_nc; certified_filter_flow=false)
                end
                @test length(ig_nc.runtime.boundary_occurrences) == 1
                @test ig_nc.runtime.boundary_occurrences[1].name === first_name
                @test_throws ArgumentError E.advance_extended_vsc!(ig_nc; certified_filter_flow=false)
                @test ig_nc.failed && !ig_nc.transaction.active && ig_nc.accepted_step_index == 5
                @test length(ig_nc.runtime.boundary_occurrences) == 1
            end

            # Ordinary path (certified_filter_flow=false): future events at nextfloat(t) stay
            # pending through t (never consumed early) and refuse atomically on unsupported step 6.
            ig_healthy_nc = make_chronology_ig(8 * dt_src, 8 * dt_src)
            for _ in 1:5
                @test E.advance_extended_vsc!(ig_healthy_nc; certified_filter_flow=false)
            end
            healthy_va_t = ig_healthy_nc.recorder.grid_voltage_v[1, 6]
            @test healthy_va_t > 360.0
            for (bt, ft) in (
                (nextfloat(t_fault), 8 * dt_src),
                (8 * dt_src, nextfloat(t_fault)),
                (nextfloat(t_fault), nextfloat(t_fault)),
            )
                ig_fut = make_chronology_ig(bt, ft)
                for _ in 1:5
                    @test E.advance_extended_vsc!(ig_fut; certified_filter_flow=false)
                end
                @test isempty(ig_fut.runtime.boundary_occurrences)
                @test !ig_fut.runtime.bridge_topology.blocked
                @test ig_fut.runtime.next_boundary_index == 1
                @test !isfinite(ig_fut.runtime.protection.violation_start_s)
                @test ig_fut.recorder.grid_voltage_v[1, 6] == healthy_va_t
                @test ig_fut.recorder.write_index == 6

                # Cold restart across step 5 -> 6 preserves exact state and refuses atomically
                ig_fut_re = mktempdir() do dir
                    p = joinpath(dir, "nc_future_step5.ckpt")
                    E.write_extended_vsc_checkpoint(p, ig_fut)
                    E.read_extended_vsc_checkpoint(p)
                end
                @test ig_fut_re.runtime.next_boundary_index == 1
                @test isempty(ig_fut_re.runtime.boundary_occurrences)
                @test !ig_fut_re.runtime.bridge_topology.blocked
                @test ig_fut_re.recorder.grid_voltage_v[1, 6] == healthy_va_t

                pre_v = copy(AIMORA.NonlinearNodal.nonlinear_linear_system(ig_fut.runtime.nonlinear_system).v)
                pre_w = ig_fut.recorder.write_index
                @test_throws ArgumentError E.advance_extended_vsc!(ig_fut; certified_filter_flow=false)
                @test ig_fut.failed && !ig_fut.transaction.active && ig_fut.accepted_step_index == 5
                @test isempty(ig_fut.runtime.boundary_occurrences)
                @test !ig_fut.runtime.bridge_topology.blocked
                @test ig_fut.runtime.next_boundary_index == 1
                @test !isfinite(ig_fut.runtime.protection.violation_start_s)
                @test ig_fut.recorder.write_index == pre_w
                @test AIMORA.NonlinearNodal.nonlinear_linear_system(ig_fut.runtime.nonlinear_system).v == pre_v

                @test_throws ArgumentError E.advance_extended_vsc!(ig_fut_re; certified_filter_flow=false)
                @test ig_fut_re.failed && !ig_fut_re.transaction.active && ig_fut_re.accepted_step_index == 5
                @test isempty(ig_fut_re.runtime.boundary_occurrences)
                @test !ig_fut_re.runtime.bridge_topology.blocked
            end

            # Ordinary path resolves a strictly future event at t + 10ns on step 6 cleanly
            # and matches cold restart across step 5 -> 6 bit-for-bit.
            t_fut_10ns = t_fault + 10.0e-9
            ig_res = make_chronology_ig(t_fut_10ns, 8 * dt_src)
            for _ in 1:5
                @test E.advance_extended_vsc!(ig_res; certified_filter_flow=false)
            end
            @test isempty(ig_res.runtime.boundary_occurrences)
            @test !ig_res.runtime.bridge_topology.blocked
            @test ig_res.recorder.grid_voltage_v[1, 6] == healthy_va_t
            ig_res_re = mktempdir() do dir
                p = joinpath(dir, "nc_resolvable_step5.ckpt")
                E.write_extended_vsc_checkpoint(p, ig_res)
                E.read_extended_vsc_checkpoint(p)
            end
            @test E.advance_extended_vsc!(ig_res; certified_filter_flow=false)
            @test E.advance_extended_vsc!(ig_res_re; certified_filter_flow=false)
            @test [o.name for o in ig_res.runtime.boundary_occurrences] == [:commanded_block]
            @test [o.time_s for o in ig_res.runtime.boundary_occurrences] == [t_fut_10ns]
            @test ig_res.runtime.bridge_topology.blocked
            @test [o.time_s for o in ig_res_re.runtime.boundary_occurrences] == [t_fut_10ns]
            @test ig_res_re.recorder.grid_voltage_v[1, 7] == ig_res.recorder.grid_voltage_v[1, 7]

            # Ordinary path retains true coincidence at t and refuses unresolvable prevfloat(t) + t atomically
            ig_nc_coinc = make_chronology_ig(t_fault, t_fault)
            for _ in 1:5
                @test E.advance_extended_vsc!(ig_nc_coinc; certified_filter_flow=false)
            end
            @test length(ig_nc_coinc.runtime.boundary_occurrences) == 2
            @test all(o.time_s == t_fault for o in ig_nc_coinc.runtime.boundary_occurrences)
            @test E.advance_extended_vsc!(ig_nc_coinc; certified_filter_flow=false)

            ig_nc_prev = make_chronology_ig(prevfloat(t_fault), t_fault)
            for _ in 1:4
                @test E.advance_extended_vsc!(ig_nc_prev; certified_filter_flow=false)
            end
            @test_throws ArgumentError E.advance_extended_vsc!(ig_nc_prev; certified_filter_flow=false)
            @test ig_nc_prev.failed && !ig_nc_prev.transaction.active && ig_nc_prev.accepted_step_index == 4
            @test isempty(ig_nc_prev.runtime.boundary_occurrences)

            # 2. Sub-ULP post-switch remainder [prevfloat(t), t], attosecond tails, clock edges,
            #    cold restart parity (including double-double state carry), and atomic late rollback.
            p_droop = ExtendedVSC.ExtendedVSCParameters(
                controller=ExtendedVSC.ExtendedVSCControlParameters(family=ExtendedVSC.PowerDroopGridForming),
                filter=ExtendedVSC.ExtendedVSCFilterParameters(family=ExtendedVSC.LCLFilter),
                wire_form=ExtendedVSC.FourWireForm,
                scenario=ExtendedVSC.ExtendedVSCScenarioParameters(zero_sequence_voltage_ratio=0.03),
            )
            ig_base = E.configure_extended_vsc(
                p_droop;
                plant_request=ExtendedVSC.ExtendedVSCPlantRequest(available_active_power_w=p_droop.rated_power_va),
            )
            dt_d = ig_base.runtime.parameters.timestep_s
            for _ in 1:120
                @test E.advance_extended_vsc!(ig_base; certified_filter_flow=true)
            end
            t120 = 120 * dt_d
            t121 = 121 * dt_d
            gate_t = NL.power_semiconductor_bridge_gate_transition_time(ig_base.runtime.bridge_topology)
            @test gate_t == prevfloat(t121)

            # Compare pre-gate state at prevfloat(t121) against full step to t121
            ig_pre = deepcopy(ig_base)
            E._extended_vsc_filter_affine_flow!(ig_pre.runtime, t120, gate_t; gate_time=gate_t)
            NL.apply_power_semiconductor_bridge_gate_transitions!(
                ig_pre.runtime.bridge_topology, gate_t; exact_clock=true,
            )
            E._resolve_extended_vsc_boundary!(ig_pre.runtime, gate_t)
            v4_pre = ig_pre.runtime.bridge_topology.valves[4].extended_fidelity.junction_charge.previous_voltage_v
            q4_pre = ig_pre.runtime.bridge_topology.valves[4].extended_fidelity.junction_charge.previous_charge_c
            e4_pre = ig_pre.runtime.bridge_topology.valves[4].semiconductor_dissipated_energy_j
            vf4 = ig_pre.runtime.bridge_topology.valves[4].forward_voltage_drop_v
            gon4 = ig_pre.runtime.bridge_topology.valves[4].on_conductance
            cj0 = ig_pre.runtime.bridge_topology.valves[4].extended_fidelity.junction_charge.zero_bias_capacitance_f
            cj0_upper = ig_pre.runtime.bridge_topology.valves[3].extended_fidelity.junction_charge.zero_bias_capacitance_f
            gap_s = t121 - gate_t
            expected_e4_delta = gon4 * (v4_pre - vf4) * v4_pre * gap_s
            expected_dv4 = -gon4 * (v4_pre - vf4) * gap_s / (cj0 + cj0_upper)

            ig_full = deepcopy(ig_base)
            @test E.advance_extended_vsc!(ig_full; certified_filter_flow=true)
            v4_post = ig_full.runtime.bridge_topology.valves[4].extended_fidelity.junction_charge.previous_voltage_v
            q4_post = ig_full.runtime.bridge_topology.valves[4].extended_fidelity.junction_charge.previous_charge_c
            e4_post = ig_full.runtime.bridge_topology.valves[4].semiconductor_dissipated_energy_j
            @test all(v -> v.last_evaluation_time_s == t121, ig_full.runtime.bridge_topology.valves)
            @test isapprox(e4_post - e4_pre, expected_e4_delta; rtol=1.0e-3)
            @test isapprox(v4_post - v4_pre, expected_dv4; rtol=1.0e-3)
            @test isapprox(q4_post - q4_pre, cj0 * expected_dv4; rtol=1.0e-3)
            @test !isempty(ig_full.runtime.certified_state_lo)
            @test any(!iszero, ig_full.runtime.certified_state_lo)

            # Cold checkpoint restart across step 121 -> 122 preserves double-double carry bit-for-bit
            mktempdir() do dir
                ckpt = joinpath(dir, "certified_carry.ckpt")
                E.write_extended_vsc_checkpoint(ckpt, ig_full)
                ig_restarted = E.read_extended_vsc_checkpoint(ckpt)
                @test ig_restarted.runtime.certified_state_hi == ig_full.runtime.certified_state_hi
                @test ig_restarted.runtime.certified_state_lo == ig_full.runtime.certified_state_lo
                ig_cont = deepcopy(ig_full)
                @test E.advance_extended_vsc!(ig_cont; certified_filter_flow=true)
                @test E.advance_extended_vsc!(ig_restarted; certified_filter_flow=true)
                @test E._extended_vsc_linear_system(ig_cont.runtime).v ==
                    E._extended_vsc_linear_system(ig_restarted.runtime).v
                @test ig_cont.runtime.certified_state_hi == ig_restarted.runtime.certified_state_hi
                @test ig_cont.runtime.certified_state_lo == ig_restarted.runtime.certified_state_lo
                @test ig_cont.runtime.cumulative_energy_residual_j ==
                    ig_restarted.runtime.cumulative_energy_residual_j
            end

            # Consecutive attosecond tails pass original 1e-6 stored-energy balance
            ig_as = deepcopy(ig_full)
            t_as1 = t121 + 3.469446951953614e-18
            t_as2 = t_as1 + 3.469446951953614e-18
            @test E._extended_vsc_filter_affine_flow!(ig_as.runtime, t121, t_as1) !== nothing
            @test E._extended_vsc_filter_affine_flow!(ig_as.runtime, t_as1, t_as2) !== nothing

            # Just-after-tick gate nextfloat(t121) is deferred strictly to step 122
            ig_after = deepcopy(ig_base)
            ig_after.runtime.bridge_topology.valves[4].gate_driver.pending_transition_time_s = nextfloat(t121)
            @test E.advance_extended_vsc!(ig_after; certified_filter_flow=true)
            @test !ig_after.runtime.bridge_topology.valves[4].gate_driver.applied_on
            @test ig_after.runtime.bridge_topology.valves[4].gate_driver.pending_transition_time_s == nextfloat(t121)
            @test E.advance_extended_vsc!(ig_after; certified_filter_flow=true)
            @test ig_after.runtime.bridge_topology.valves[4].gate_driver.applied_on

            # Simultaneous competing gates at prevfloat(t121) and 1-ULP separated competing gates stay distinct
            ig_sim = deepcopy(ig_base)
            ig_sim.runtime.bridge_topology.valves[6].gate_driver.pending_state = true
            ig_sim.runtime.bridge_topology.valves[6].gate_driver.pending_transition_time_s = prevfloat(t121)
            ig_sim.runtime.bridge_topology.valves[5].gate_driver.applied_on = false
            ig_sim.runtime.bridge_topology.valves[5].closed = false
            E._resolve_extended_vsc_boundary!(ig_sim.runtime, t120)
            @test E.advance_extended_vsc!(ig_sim; certified_filter_flow=true)
            @test ig_sim.runtime.bridge_topology.valves[4].gate_driver.applied_on
            @test ig_sim.runtime.bridge_topology.valves[6].gate_driver.applied_on
            @test ig_sim.runtime.bridge_topology.valves[4].gate_driver.last_turn_on_time_s == prevfloat(t121)
            @test ig_sim.runtime.bridge_topology.valves[6].gate_driver.last_turn_on_time_s == prevfloat(t121)
            @test all(v -> v.last_evaluation_time_s == t121, ig_sim.runtime.bridge_topology.valves)

            # Late failure after integration and scheduler restores complete runtime including double-double carry
            ig_late = deepcopy(ig_base)
            v_before = copy(E._extended_vsc_linear_system(ig_late.runtime).v)
            hi_before = copy(ig_late.runtime.certified_state_hi)
            lo_before = copy(ig_late.runtime.certified_state_lo)
            e_before = ig_late.runtime.cumulative_energy_residual_j
            e4_before = ig_late.runtime.bridge_topology.valves[4].semiconductor_dissipated_energy_j
            resize!(ig_late.recorder.time_s, ig_late.recorder.write_index)
            @test_throws BoundsError E.advance_extended_vsc!(ig_late; certified_filter_flow=true)
            @test ig_late.failed && !ig_late.transaction.active
            @test E._extended_vsc_linear_system(ig_late.runtime).v == v_before
            @test ig_late.runtime.certified_state_hi == hi_before
            @test ig_late.runtime.certified_state_lo == lo_before
            @test ig_late.runtime.cumulative_energy_residual_j == e_before
            @test ig_late.runtime.bridge_topology.valves[4].semiconductor_dissipated_energy_j == e4_before
            @test !ig_late.runtime.bridge_topology.valves[4].gate_driver.applied_on

            # Incompatible backends lacking certified_filter_flow_precision_carry >= v"1.0.0"
            # must be rejected before step execution starts, leaving the integrator intact.
            @test !E._certified_filter_backend_compatible(nothing)
            @test E._certified_filter_backend_compatible(AIMORA.active_solver_backend())
            old_stub = _CertifiedFilterCapabilityTestBackend(AIMORA.SolverCapability[])
            low_ver_stub = _CertifiedFilterCapabilityTestBackend([
                AIMORA.SolverCapability(
                    :certified_filter_flow_precision_carry,
                    :double_double_endpoint_carry,
                    :production,
                    v"0.9.0",
                ),
            ])
            ok_stub = _CertifiedFilterCapabilityTestBackend([
                AIMORA.SolverCapability(
                    :certified_filter_flow_precision_carry,
                    :double_double_endpoint_carry,
                    :production,
                    v"1.0.0",
                ),
            ])
            @test !E._certified_filter_backend_compatible(old_stub)
            @test !E._certified_filter_backend_compatible(low_ver_stub)
            @test E._certified_filter_backend_compatible(ok_stub)

            ig_compat = E.configure_extended_vsc(
                p_droop;
                plant_request=ExtendedVSC.ExtendedVSCPlantRequest(available_active_power_w=p_droop.rated_power_va),
            )
            saved_backend = AIMORA._ACTIVE_SOLVER_BACKEND[]
            try
                for stub in (nothing, old_stub, low_ver_stub)
                    AIMORA._ACTIVE_SOLVER_BACKEND[] = stub
                    @test_throws ArgumentError E._require_certified_filter_backend!()
                    @test_throws ArgumentError E.advance_extended_vsc!(ig_compat; certified_filter_flow=true)
                    @test !ig_compat.failed
                    @test ig_compat.accepted_step_index == 0
                end
            finally
                AIMORA._ACTIVE_SOLVER_BACKEND[] = saved_backend
            end
            @test E._require_certified_filter_backend!() === nothing
        end

    end

    @testset "extended VSC affine interval cache ownership, portability, and outward enclosure" begin
        E = if AIMORA.solver_available()
            AIMORA.EMTStudy
        else
            m = Module(:_TestVSCAffineProjection)
            Base.include(m, joinpath(dirname(pathof(AIMORA)), "studies", "emt", "extended_vsc_affine_projection.jl"))
            m
        end
        Z = E._VSCAffineInterval
        setprecision(BigFloat, 160) do
            prec = Clong(160)
            # 1. Zero intervals must never alias lo/hi or share global mutable BigFloat endpoints
            z1 = E._vsc_zero_iv(prec)
            z2 = E._vsc_zero_iv(prec)
            @test z1.lo !== z1.hi
            @test z1.lo !== z2.lo
            @test z1.hi !== z2.hi
            E._vsc_mpfr_set_si!(z1.lo, Clong(42), E._VSC_MPFR_RN)
            @test z1.hi == 0
            @test z2.lo == 0 && z2.hi == 0
            z3 = E._vsc_zero_iv(prec)
            @test z3.lo == 0 && z3.hi == 0

            # 2. Sparse-zero matvec/matmul outputs must not alias endpoints across rows or calls
            A_sp = [Z(0) Z(0) Z(0); Z(0) Z(3) Z(0); Z(0) Z(0) Z(0)]
            x_sp = [Z(0), Z(5), Z(0)]
            y_sp = E._vsc_affine_matvec(A_sp, x_sp)
            @test y_sp[1].lo !== y_sp[3].lo
            @test y_sp[1].lo !== y_sp[1].hi
            @test y_sp[2].lo == 15 && y_sp[2].hi == 15
            E._vsc_mpfr_set_si!(y_sp[1].lo, Clong(-99), E._VSC_MPFR_RN)
            @test y_sp[1].hi == 0
            @test y_sp[3].lo == 0 && y_sp[3].hi == 0
            y_sp2 = E._vsc_affine_matvec(A_sp, x_sp)
            @test y_sp2[1].lo == 0 && y_sp2[1].hi == 0 && y_sp2[3].lo == 0

            B_sp = [Z(0) Z(0); Z(2) Z(0); Z(0) Z(0)]
            C_sp = E._vsc_affine_matmul(A_sp, B_sp)
            @test C_sp[1, 1].lo !== C_sp[1, 2].lo
            @test C_sp[1, 1].lo !== C_sp[3, 2].lo
            @test C_sp[2, 1].lo == 6 && C_sp[2, 1].hi == 6
            E._vsc_mpfr_set_si!(C_sp[1, 1].lo, Clong(77), E._VSC_MPFR_RN)
            @test C_sp[1, 2].lo == 0 && C_sp[3, 2].lo == 0

            # 3. Exact cancellation & outward enclosure in matvec, matmul, and lincomb_poly
            big_v = Z(BigFloat(10)^18)
            neg_big_v = Z(-BigFloat(10)^18)
            small_v = Z(BigFloat(1) / BigFloat(3))
            A_can = [big_v neg_big_v small_v]
            x_can = [Z(1), Z(1), Z(3)]
            y_can = E._vsc_affine_matvec(A_can, x_can)
            @test y_can[1].lo <= 1 <= y_can[1].hi
            @test y_can[1].hi - y_can[1].lo < BigFloat(10)^(-25)

            p_can = [
                [big_v, Z(0), Z(2)],
                [neg_big_v, Z(0), Z(-2)],
                [small_v, Z(5), Z(0)],
            ]
            lc_can = E._vsc_affine_lincomb_poly([Z(1), Z(1), Z(3)], p_can)
            @test lc_can[1].lo <= 1 <= lc_can[1].hi
            @test lc_can[2].lo == 15 && lc_can[2].hi == 15
            @test lc_can[3].lo == 0 && lc_can[3].hi == 0

            # 4. Degree-48 (Windows x64 Int32 Clong-safe) and degree-50 exact rational Bernstein enclosure
            w_lo48, w_hi48 = E._vsc_bernstein_weights(prec, 48)
            all_w48_enclosed = true
            for j in 0:48, k in 0:j
                exact_r = binomial(big(j), big(k)) // binomial(big(48), big(k))
                all_w48_enclosed &= (Rational{BigInt}(w_lo48[j + 1, k + 1]) <= exact_r <= Rational{BigInt}(w_hi48[j + 1, k + 1]))
            end
            @test all_w48_enclosed
            @test Rational{BigInt}(w_lo48[25, 25]) <= 1 // binomial(big(48), big(24)) <= Rational{BigInt}(w_hi48[25, 25])
            @test Rational{BigInt}(w_lo48[11, 11]) <= 1 // binomial(big(48), big(10)) <= Rational{BigInt}(w_hi48[11, 11])

            # Degree-48 polynomial (1 - t)^48 on [0, 1] has exact range [0, 1]
            poly48 = [Z((iseven(k) ? 1 : -1) * binomial(big(48), big(k))) for k in 0:48]
            rng48 = E._vsc_affine_bernstein_range(poly48)
            @test Rational{BigInt}(rng48.lo) <= 0 // 1 && Rational{BigInt}(rng48.hi) >= 1 // 1
            # Degree-50 fallback path (> 48) must also enclose without Int64/Clong overflow
            poly50 = [Z((iseven(k) ? 1 : -1) * binomial(big(50), big(k))) for k in 0:50]
            rng50 = E._vsc_affine_bernstein_range(poly50)
            @test Rational{BigInt}(rng50.lo) <= 0 // 1 && Rational{BigInt}(rng50.hi) >= 1 // 1

            # 5. Outward-directed wide-integer interval conversion & mixed arithmetic (both signs, 160-bit)
            f49 = factorial(big(49))
            f50 = factorial(big(50))
            for val in (
                f49, -f49, f50, -f50,
                big(2)^200 + 1, -(big(2)^200 + 1),
                Int64(6_540_715_896), -Int64(6_540_715_896),
                Int64(32_247_603_683_100), -Int64(32_247_603_683_100),
                Int128(10)^30 + 7, -(Int128(10)^30 + 7),
                UInt128(10)^30 + 9,
            )
                iv = Z(val)
                @test iv.lo !== iv.hi
                @test Rational{BigInt}(iv.lo) <= Rational{BigInt}(val) <= Rational{BigInt}(iv.hi)
            end
            # 49! needs 163 bits, so 160-bit interval endpoints must strictly straddle 49! and -49!
            iv49 = Z(f49)
            iv49_neg = Z(-f49)
            @test Rational{BigInt}(iv49.lo) < f49 < Rational{BigInt}(iv49.hi)
            @test Rational{BigInt}(iv49_neg.lo) < -f49 < Rational{BigInt}(iv49_neg.hi)

            # Mixed arithmetic with wide integers in denominators, products, and sums (zero slack)
            h_exact = big(1) // (big(2)^129)
            h_iv = Z(ldexp(BigFloat(1; precision=160), -129))
            @test Rational{BigInt}(h_iv.lo) == h_exact == Rational{BigInt}(h_iv.hi)
            p49 = foldl(*, Iterators.repeated(h_iv, 49))
            p50 = p49 * h_iv
            expr_pos = Z(35) * (p49 / f49 + p50 / f50)
            truth_pos = 35 * (h_exact^49 // f49 + h_exact^50 // f50)
            @test Rational{BigInt}(expr_pos.lo) <= truth_pos <= Rational{BigInt}(expr_pos.hi)

            expr_neg = Z(-35) * (p49 / (-f49) + p50 / (-f50))
            @test Rational{BigInt}(expr_neg.lo) <= truth_pos <= Rational{BigInt}(expr_neg.hi)

            # Wide Int64 exceeding Int32 range (critical on Windows x64 where Clong === Int32)
            wide_k = Int(32_247_603_683_100)
            a_unit = Z(BigFloat(7) / BigFloat(3))
            @test Rational{BigInt}((a_unit * wide_k).lo) <= Rational{BigInt}(a_unit.lo) * wide_k
            @test Rational{BigInt}((a_unit * wide_k).hi) >= Rational{BigInt}(a_unit.hi) * wide_k
            @test Rational{BigInt}((a_unit * (-wide_k)).lo) <= Rational{BigInt}(a_unit.hi) * (-wide_k)
            @test Rational{BigInt}((a_unit * (-wide_k)).hi) >= Rational{BigInt}(a_unit.lo) * (-wide_k)
            @test Rational{BigInt}((a_unit / wide_k).lo) <= Rational{BigInt}(a_unit.lo) // wide_k
            @test Rational{BigInt}((a_unit / wide_k).hi) >= Rational{BigInt}(a_unit.hi) // wide_k
            @test Rational{BigInt}((a_unit + wide_k).lo) <= Rational{BigInt}(a_unit.lo) + wide_k
            @test Rational{BigInt}((a_unit + wide_k).hi) >= Rational{BigInt}(a_unit.hi) + wide_k
            @test Rational{BigInt}((wide_k - a_unit).lo) <= wide_k - Rational{BigInt}(a_unit.hi)
            @test Rational{BigInt}((wide_k - a_unit).hi) >= wide_k - Rational{BigInt}(a_unit.lo)

            # 6. Bernstein cache safety under n=0 non-aliasing, cache churn, and concurrent access
            p0 = [Z(BigFloat(7))]
            r0 = E._vsc_affine_bernstein_range(p0)
            @test r0.lo !== p0[1].lo && r0.hi !== p0[1].hi
            E._vsc_mpfr_set_si!(r0.lo, Clong(-5), E._VSC_MPFR_RN)
            @test p0[1].lo == 7

            poly_q = [Z(1), Z(-2), Z(1)]
            ref_q = E._vsc_affine_bernstein_range(poly_q)
            @test ref_q.lo <= 0 && ref_q.hi >= 1
            for deg in 1:16
                for pr in (Clong(128), Clong(160), Clong(192), Clong(224), Clong(256))
                    E._vsc_bernstein_weights(pr, deg)
                end
            end
            lock(E._VSC_BERNSTEIN_CACHE_LOCK) do
                empty!(E._VSC_BERNSTEIN_TABLE_CACHE)
            end
            tasks = [Threads.@spawn begin
                local_ok = true
                for iter in 1:25
                    d = mod1(iter + tid, 12)
                    p_vec = [Z(k == 1 ? 1 : (k == 2 ? -2 : (k == 3 ? 1 : 0))) for k in 1:(d + 1)]
                    rng = E._vsc_affine_bernstein_range(p_vec)
                    local_ok &= (rng.lo <= 0 && rng.hi >= 1)
                end
                local_ok
            end for tid in 1:8]
            @test all(fetch, tasks)
            ref_q_after = E._vsc_affine_bernstein_range(poly_q)
            @test ref_q_after.lo == ref_q.lo && ref_q_after.hi == ref_q.hi

            # 7. Dimension mismatch checks before unchecked indexing
            @test_throws DimensionMismatch E._vsc_affine_matvec(A_sp, [Z(1), Z(2)])
            @test_throws DimensionMismatch E._vsc_affine_matmul(A_sp, [Z(1) Z(2); Z(3) Z(4)])
            @test_throws DimensionMismatch E._vsc_affine_lincomb_poly([Z(1), Z(2)], p_can)
            @test_throws DimensionMismatch E._vsc_affine_lincomb_poly(Z[], Vector{Z}[])
            @test_throws DimensionMismatch E._vsc_affine_lincomb_poly([Z(1), Z(2)], [[Z(1), Z(2)], [Z(3)]])
            @test_throws ArgumentError E._vsc_affine_bernstein_range(Z[])
        end
    end
end
