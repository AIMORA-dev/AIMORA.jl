using Test
using Serialization
using AIMORA

@testset "GeneralCircuits unseen multi-converter custom topologies (zero topology-specific code)" begin
    gc = AIMORA.GeneralCircuits

    # -----------------------------------------------------------------------
    # Unseen Multi-Converter Topology A:
    # Back-to-back AC-DC-AC link assembled exclusively from primitives:
    # AC source + AC inductor -> 4-diode rectifier -> shared DC capacitor ->
    # PWM H-bridge inverter (2 half-bridge legs) with closed-loop sampled PI ->
    # output RL filter + resistive load.
    # -----------------------------------------------------------------------
    function build_ac_dc_ac_link()
        cb = gc.CircuitBuilder(:unseen_ac_dc_ac_dual_converter)
        # AC rectifier input stage (50 Hz)
        gc.add_voltage_source!(cb, :V_ac_in, 1, 2; amplitude_v=180.0, frequency_hz=50.0, series_resistance_ohm=0.05)
        gc.add_resistor!(cb, :R_in_bleed, 2, 0; resistance_ohm=1.0e5)
        gc.add_series_rl!(cb, :L_ac_in, 1, 3; resistance_ohm=0.15, inductance_h=1.5e-3)
        # 4-diode bridge feeding shared DC bus (nodes 4 = DC+, 0 = DC-)
        gc.add_diode!(cb, :D_rec1, 3, 4; on_resistance_ohm=5.0e-3, forward_voltage_drop_v=0.7)
        gc.add_diode!(cb, :D_rec2, 2, 4; on_resistance_ohm=5.0e-3, forward_voltage_drop_v=0.7)
        gc.add_diode!(cb, :D_rec3, 0, 3; on_resistance_ohm=5.0e-3, forward_voltage_drop_v=0.7)
        gc.add_diode!(cb, :D_rec4, 0, 2; on_resistance_ohm=5.0e-3, forward_voltage_drop_v=0.7)
        # Shared DC link capacitor
        gc.add_capacitor!(cb, :C_dc_shared, 4, 0; capacitance_f=2.0e-3, initial_voltage_v=165.0)
        # Output PWM H-bridge inverter (nodes 5 and 6)
        gc.add_half_bridge_leg!(
            cb, :inv_leg_a, 4, 5, 0;
            kind=:igbt, on_resistance_ohm=3.0e-3,
            snubber_resistance_ohm=200.0, snubber_capacitance_f=5.0e-9,
            initially_upper_on=true,
        )
        gc.add_half_bridge_leg!(
            cb, :inv_leg_b, 4, 6, 0;
            kind=:igbt, on_resistance_ohm=3.0e-3,
            snubber_resistance_ohm=200.0, snubber_capacitance_f=5.0e-9,
            initially_upper_on=false,
        )
        gc.add_series_rl!(cb, :L_inv_out, 5, 7; resistance_ohm=0.25, inductance_h=4.0e-3)
        gc.add_resistor!(cb, :R_inv_load, 7, 6; resistance_ohm=18.0)

        gc.add_probe!(cb, gc.BranchCurrentProbe(:i_out, :L_inv_out))
        gc.add_control!(cb, gc.ReferenceSignalBlock(:i_ref_blk, :i_ref; amplitude=6.0, frequency_hz=50.0))
        gc.add_control!(cb, gc.PIControllerBlock(
            :pi_out, :i_ref, :i_out, :m_a;
            kp=0.04, ki=12.0, output_limits=(-0.85, 0.85), sample_period_s=100.0e-6,
        ))
        gc.add_control!(cb, gc.SummingJunctionBlock(:m_inv, :m_b, [(:m_a, -1.0)]))
        gc.add_control!(cb, gc.CarrierPWMModulatorBlock(
            :pwm_a, :m_a, :inv_leg_a; carrier_frequency_hz=4000.0, hardware_fixed_grid=false,
        ))
        gc.add_control!(cb, gc.CarrierPWMModulatorBlock(
            :pwm_b, :m_b, :inv_leg_b; carrier_frequency_hz=4000.0, hardware_fixed_grid=false,
        ))
        return gc.CircuitStudy(
            gc.build_circuit(cb);
            start_time_s=0.0,
            stop_time_s=0.02,
            timestep_s=:automatic,
            integration_method=:automatic,
        )
    end

    # -----------------------------------------------------------------------
    # Unseen Multi-Converter Topology B:
    # Custom 4-leg three-phase + neutral switching inverter assembled purely
    # from 4 primitive CircuitHalfBridgeLegs feeding an unbalanced RL load.
    # -----------------------------------------------------------------------
    function build_custom_four_leg_inverter()
        cb = gc.CircuitBuilder(:unseen_custom_four_leg_inverter)
        gc.add_voltage_source!(cb, :V_dc, 1, 0; dc_offset_v=400.0, series_resistance_ohm=0.02)
        gc.add_capacitor!(cb, :C_dc, 1, 0; capacitance_f=3.0e-3, initial_voltage_v=400.0)
        # 4 legs: phases a (node 2), b (node 3), c (node 4), neutral (node 5)
        for (idx, (nm, pnode)) in enumerate(((:leg_a, 2), (:leg_b, 3), (:leg_c, 4), (:leg_n, 5)))
            gc.add_half_bridge_leg!(
                cb, nm, 1, pnode, 0;
                kind=:igbt, on_resistance_ohm=2.5e-3,
                snubber_resistance_ohm=200.0, snubber_capacitance_f=5.0e-9,
                initially_upper_on=isodd(idx),
            )
        end
        # Filter inductors from poles to load bus (nodes 6, 7, 8, 9)
        gc.add_series_rl!(cb, :L_a, 2, 6; resistance_ohm=0.20, inductance_h=3.5e-3)
        gc.add_series_rl!(cb, :L_b, 3, 7; resistance_ohm=0.20, inductance_h=3.5e-3)
        gc.add_series_rl!(cb, :L_c, 4, 8; resistance_ohm=0.20, inductance_h=3.5e-3)
        gc.add_series_rl!(cb, :L_n, 5, 9; resistance_ohm=0.20, inductance_h=3.5e-3)
        # Unbalanced 3-phase wye load connected to active neutral node 9
        gc.add_resistor!(cb, :R_la, 6, 9; resistance_ohm=12.0)
        gc.add_resistor!(cb, :R_lb, 7, 9; resistance_ohm=24.0)
        gc.add_resistor!(cb, :R_lc, 8, 9; resistance_ohm=24.0)
        gc.add_resistor!(cb, :R_n_gnd, 9, 0; resistance_ohm=100.0)
        gc.add_probe!(cb, gc.BranchCurrentProbe(:i_a, :L_a))
        gc.add_probe!(cb, gc.BranchCurrentProbe(:i_b, :L_b))
        gc.add_probe!(cb, gc.BranchCurrentProbe(:i_c, :L_c))
        gc.add_probe!(cb, gc.BranchCurrentProbe(:i_n, :L_n))

        # Balanced 3-phase modulation references + zero neutral modulation
        gc.add_control!(cb, gc.ReferenceSignalBlock(:ref_a, :m_a; amplitude=0.65, frequency_hz=50.0, phase_rad=0.0))
        gc.add_control!(cb, gc.ReferenceSignalBlock(:ref_b, :m_b; amplitude=0.65, frequency_hz=50.0, phase_rad=-2.0 * pi / 3.0))
        gc.add_control!(cb, gc.ReferenceSignalBlock(:ref_c, :m_c; amplitude=0.65, frequency_hz=50.0, phase_rad=2.0 * pi / 3.0))
        gc.add_control!(cb, gc.ConstantSignalBlock(:ref_n, :m_n, 0.0))
        for (pnm, sig, leg) in (
            (:pwm_a, :m_a, :leg_a),
            (:pwm_b, :m_b, :leg_b),
            (:pwm_c, :m_c, :leg_c),
            (:pwm_n, :m_n, :leg_n),
        )
            gc.add_control!(cb, gc.CarrierPWMModulatorBlock(
                pnm, sig, leg; carrier_frequency_hz=4000.0, hardware_fixed_grid=false,
            ))
        end
        return gc.CircuitStudy(
            gc.build_circuit(cb);
            start_time_s=0.0,
            stop_time_s=0.02,
            timestep_s=:automatic,
            integration_method=:automatic,
        )
    end

    # -----------------------------------------------------------------------
    # Unseen Multi-Converter Topology C:
    # Two parallel 180-degree interleaved H-bridge inverters sharing both a
    # single DC bus capacitor and a common AC load bus with independent closed-
    # loop sampled PI current controllers (8 valves across 4 legs).
    # -----------------------------------------------------------------------
    function build_parallel_shared_dc_converters()
        cb = gc.CircuitBuilder(:unseen_parallel_shared_dc_inverters)
        gc.add_voltage_source!(cb, :V_dc, 1, 0; dc_offset_v=400.0, series_resistance_ohm=0.04)
        gc.add_capacitor!(cb, :C_dc, 1, 0; capacitance_f=2.0e-3, initial_voltage_v=400.0)
        # Parallel Inverter 1 (inv1_a, inv1_b) and Inverter 2 (inv2_a, inv2_b)
        gc.add_half_bridge_leg!(
            cb, :inv1_a, 1, 2, 0;
            kind=:igbt, on_resistance_ohm=3.0e-3,
            snubber_resistance_ohm=200.0, snubber_capacitance_f=5.0e-9,
            initially_upper_on=true,
        )
        gc.add_half_bridge_leg!(
            cb, :inv1_b, 1, 3, 0;
            kind=:igbt, on_resistance_ohm=3.0e-3,
            snubber_resistance_ohm=200.0, snubber_capacitance_f=5.0e-9,
            initially_upper_on=false,
        )
        gc.add_half_bridge_leg!(
            cb, :inv2_a, 1, 4, 0;
            kind=:igbt, on_resistance_ohm=3.0e-3,
            snubber_resistance_ohm=200.0, snubber_capacitance_f=5.0e-9,
            initially_upper_on=true,
        )
        gc.add_half_bridge_leg!(
            cb, :inv2_b, 1, 5, 0;
            kind=:igbt, on_resistance_ohm=3.0e-3,
            snubber_resistance_ohm=200.0, snubber_capacitance_f=5.0e-9,
            initially_upper_on=false,
        )
        gc.add_series_rl!(cb, :L_inv1, 2, 6; resistance_ohm=0.25, inductance_h=4.0e-3)
        gc.add_series_rl!(cb, :L_inv1_ret, 3, 7; resistance_ohm=0.25, inductance_h=4.0e-3)
        gc.add_series_rl!(cb, :L_inv2, 4, 6; resistance_ohm=0.30, inductance_h=4.0e-3)
        gc.add_series_rl!(cb, :L_inv2_ret, 5, 7; resistance_ohm=0.30, inductance_h=4.0e-3)
        gc.add_resistor!(cb, :R_ac_load, 6, 7; resistance_ohm=12.0)
        gc.add_resistor!(cb, :R_gnd_ref, 7, 0; resistance_ohm=1.0e4)

        gc.add_probe!(cb, gc.BranchCurrentProbe(:i_1, :L_inv1))
        gc.add_probe!(cb, gc.BranchCurrentProbe(:i_2, :L_inv2))
        gc.add_control!(cb, gc.ReferenceSignalBlock(:i_ref_blk, :i_ref; amplitude=10.0, frequency_hz=50.0))
        gc.add_control!(cb, gc.PIControllerBlock(
            :pi_1, :i_ref, :i_1, :m_1a;
            kp=0.03, ki=10.0, output_limits=(-0.85, 0.85), sample_period_s=100.0e-6,
        ))
        gc.add_control!(cb, gc.PIControllerBlock(
            :pi_2, :i_ref, :i_2, :m_2a;
            kp=0.03, ki=10.0, output_limits=(-0.85, 0.85), sample_period_s=100.0e-6,
        ))
        gc.add_control!(cb, gc.SummingJunctionBlock(:inv_1b, :m_1b, [(:m_1a, -1.0)]))
        gc.add_control!(cb, gc.SummingJunctionBlock(:inv_2b, :m_2b, [(:m_2a, -1.0)]))
        gc.add_control!(cb, gc.CarrierPWMModulatorBlock(
            :pwm_1a, :m_1a, :inv1_a; carrier_frequency_hz=4000.0, carrier_phase_rad=0.0, hardware_fixed_grid=false,
        ))
        gc.add_control!(cb, gc.CarrierPWMModulatorBlock(
            :pwm_1b, :m_1b, :inv1_b; carrier_frequency_hz=4000.0, carrier_phase_rad=0.0, hardware_fixed_grid=false,
        ))
        gc.add_control!(cb, gc.CarrierPWMModulatorBlock(
            :pwm_2a, :m_2a, :inv2_a; carrier_frequency_hz=4000.0, carrier_phase_rad=pi, hardware_fixed_grid=false,
        ))
        gc.add_control!(cb, gc.CarrierPWMModulatorBlock(
            :pwm_2b, :m_2b, :inv2_b; carrier_frequency_hz=4000.0, carrier_phase_rad=pi, hardware_fixed_grid=false,
        ))
        return gc.CircuitStudy(
            gc.build_circuit(cb);
            start_time_s=0.0,
            stop_time_s=0.02,
            timestep_s=:automatic,
            integration_method=:automatic,
        )
    end

    # -----------------------------------------------------------------------
    # Negative Diagnostic Test:
    # Incommensurate multi-frequency user circuit (50 Hz + sqrt(2)*50 Hz)
    # must automatically select TransientInitialization and report the exact
    # aperiodic reason rather than attempting invalid periodic shooting.
    # -----------------------------------------------------------------------
    function build_incommensurate_aperiodic_circuit()
        cb = gc.CircuitBuilder(:unseen_incommensurate_dual_source)
        gc.add_voltage_source!(cb, :V1, 1, 0; amplitude_v=100.0, frequency_hz=50.0, series_resistance_ohm=0.2)
        gc.add_voltage_source!(cb, :V2, 2, 0; amplitude_v=40.0, frequency_hz=50.0 * sqrt(2.0), series_resistance_ohm=0.2)
        gc.add_series_rl!(cb, :L_tie, 1, 2; resistance_ohm=1.0, inductance_h=5.0e-3)
        gc.add_resistor!(cb, :R_load, 2, 0; resistance_ohm=15.0)
        return gc.CircuitStudy(
            gc.build_circuit(cb);
            start_time_s=0.0,
            stop_time_s=0.02,
            timestep_s=50.0e-6,
        )
    end

    st_acdcac = build_ac_dc_ac_link()
    st_4leg = build_custom_four_leg_inverter()
    st_par = build_parallel_shared_dc_converters()
    st_aper = build_incommensurate_aperiodic_circuit()

    @testset "Public equation analysis, mode discovery, and strategy selection on unseen multi-converter circuits" begin
        for st in (st_acdcac, st_4leg, st_par)
            @test all(st.analysis.connectivity.grounded_subgraphs)
            @test isempty(st.analysis.connectivity.floating_nodes)
            @test st.analysis.recommended_strategy === AIMORA.PeriodicInitialization
            @test AIMORA.periodic_initialization_supported(st)
            sel = AIMORA.select_initialization_strategy(st)
            @test sel.selected_strategy === AIMORA.PeriodicInitialization
            @test !sel.override_applied
        end
        # Unseen 4-leg inverter: 8 valves + 4 PWM modulators = 12 discrete switching owners
        @test st_4leg.analysis.discrete_switching_count == 12
        # Unseen AC-DC-AC link: 4 diodes + 4 IGBTs + 2 PWM modulators = 10 discrete switching owners
        @test st_acdcac.analysis.discrete_switching_count == 10
        # Parallel interleaved dual-H-bridge inverters: 8 IGBTs + 4 PWM modulators = 12
        @test st_par.analysis.discrete_switching_count == 12

        # Incommensurate multi-frequency circuit automatically rejects PeriodicInitialization
        @test st_aper.analysis.aperiodic_reason === :incommensurate_frequencies
        @test st_aper.analysis.recommended_strategy === AIMORA.TransientInitialization
        @test AIMORA.select_initialization_strategy(st_aper).selected_strategy === AIMORA.TransientInitialization
        err_aper = try
            AIMORA.initialize_model(st_aper; strategy=AIMORA.PeriodicInitialization)
            nothing
        catch err
            err
        end
        @test err_aper isa gc.CircuitPeriodicInitializationError
        @test err_aper.diagnostic_code === :incommensurate_frequencies
        @test err_aper.dominant_state_owner === :excitation_sources

        if !AIMORA.solver_available()
            @test AIMORA.initialize_model(st_acdcac) isa AIMORA.SolverUnavailableResult
            @test AIMORA.initialize_model(st_4leg) isa AIMORA.SolverUnavailableResult
            @test AIMORA.initialize_model(st_par) isa AIMORA.SolverUnavailableResult
        end
    end

    if AIMORA.solver_available()
        rms_vec(v) = sqrt(sum(abs2, v) / length(v))
        function signal_series(res, name::Symbol)
            idx = findfirst(==(name), res.trace.signal_names)
            idx === nothing && error("missing signal $(name) in $(res.trace.signal_names)")
            return vec(res.trace.signal_values[idx, :])
        end
        function assert_full_restart_parity(res_rt, res_full)
            @test res_rt.deterministic_signature_sha256 == res_full.deterministic_signature_sha256
            @test res_rt.switching_event_count == res_full.switching_event_count
            @test res_rt.maximum_kcl_residual_a == res_full.maximum_kcl_residual_a
            @test res_rt.maximum_energy_balance_residual_j == res_full.maximum_energy_balance_residual_j
            tr_rt, tr_full = res_rt.trace, res_full.trace
            @test tr_rt.time_s == tr_full.time_s
            @test tr_rt.node_voltage_v == tr_full.node_voltage_v
            @test tr_rt.component_current_a == tr_full.component_current_a
            @test tr_rt.signal_values == tr_full.signal_values
            @test tr_rt.switch_conducting == tr_full.switch_conducting
            @test tr_rt.stored_energy_j == tr_full.stored_energy_j
            @test tr_rt.source_power_w == tr_full.source_power_w
            @test tr_rt.dissipated_power_w == tr_full.dissipated_power_w
            @test tr_rt.kcl_residual_a == tr_full.kcl_residual_a
            @test tr_rt.energy_balance_residual_j == tr_full.energy_balance_residual_j
        end

        @testset "Unseen Multi-Converter Topology A: Back-to-back AC-DC-AC link auto-init and exact restart" begin
            pol = AIMORA.ModelInitializationPolicy(
                strategy=:automatic,
                maximum_iterations=14,
                relative_state_tolerance=5.0e-3,
                first_step_scaled_discontinuity_tolerance=1.0e-2,
            )
            init_res = AIMORA.initialize_model(st_acdcac, pol)
            @test init_res.selection.selected_strategy === AIMORA.PeriodicInitialization
            @test init_res.report !== nothing
            @test init_res.report.status === :converged
            @test init_res.report.maximum_kcl_residual_a < 1.0e-7

            prep_full = deepcopy(init_res.prepared)
            prep_half = deepcopy(init_res.prepared)
            half_steps = div(round(Int, 0.02 / st_acdcac.timestep_s), 2)
            AIMORA.advance_circuit_study!(prep_half, half_steps)
            res_rt = mktempdir() do dir
                p = joinpath(dir, "ac_dc_ac_half.bin")
                serialize(p, prep_half)
                AIMORA.execute_circuit_study!(deserialize(p))
            end
            res_full = AIMORA.execute_circuit_study!(prep_full)
            @test res_full.maximum_kcl_residual_a < 1.0e-7
            @test res_full.switching_event_count > 40
            assert_full_restart_parity(res_rt, res_full)
        end

        @testset "Unseen Multi-Converter Topology B: Custom 4-leg unbalanced inverter auto-init and exact restart" begin
            pol = AIMORA.ModelInitializationPolicy(
                strategy=:automatic,
                maximum_iterations=14,
                relative_state_tolerance=5.0e-3,
                first_step_scaled_discontinuity_tolerance=1.0e-2,
            )
            init_res = AIMORA.initialize_model(st_4leg, pol)
            @test init_res.selection.selected_strategy === AIMORA.PeriodicInitialization
            @test init_res.report !== nothing
            @test init_res.report.status === :converged
            @test init_res.report.maximum_kcl_residual_a < 1.0e-7

            prep_full = deepcopy(init_res.prepared)
            prep_half = deepcopy(init_res.prepared)
            half_steps = div(round(Int, 0.02 / st_4leg.timestep_s), 2)
            AIMORA.advance_circuit_study!(prep_half, half_steps)
            res_rt = mktempdir() do dir
                p = joinpath(dir, "four_leg_half.bin")
                serialize(p, prep_half)
                AIMORA.execute_circuit_study!(deserialize(p))
            end
            res_full = AIMORA.execute_circuit_study!(prep_full)
            @test res_full.maximum_kcl_residual_a < 1.0e-7
            @test res_full.switching_event_count > 60
            assert_full_restart_parity(res_rt, res_full)
            # Quantitative active 4-leg neutral return under 12/24/24 Ohm unbalanced wye load
            i_a_rms = rms_vec(signal_series(res_full, :i_a))
            i_b_rms = rms_vec(signal_series(res_full, :i_b))
            i_c_rms = rms_vec(signal_series(res_full, :i_c))
            i_n_rms = rms_vec(signal_series(res_full, :i_n))
            @test i_a_rms > 1.3 * i_b_rms
            @test isapprox(i_b_rms, i_c_rms; rtol=0.15)
            @test i_n_rms > 1.0
        end

        @testset "Unseen Multi-Converter Topology C: Parallel shared-DC interleaved converters with droop sharing" begin
            pol = AIMORA.ModelInitializationPolicy(
                strategy=:automatic,
                maximum_iterations=18,
                relative_state_tolerance=5.0e-3,
                first_step_scaled_discontinuity_tolerance=1.0e-2,
            )
            init_res = AIMORA.initialize_model(st_par, pol)
            @test init_res.selection.selected_strategy === AIMORA.PeriodicInitialization
            @test init_res.report !== nothing
            @test init_res.report.status === :converged
            @test init_res.report.maximum_kcl_residual_a < 1.0e-7

            prep_full = deepcopy(init_res.prepared)
            prep_half = deepcopy(init_res.prepared)
            half_steps = div(round(Int, 0.02 / st_par.timestep_s), 2)
            AIMORA.advance_circuit_study!(prep_half, half_steps)
            res_rt = mktempdir() do dir
                p = joinpath(dir, "parallel_inv_half.bin")
                serialize(p, prep_half)
                AIMORA.execute_circuit_study!(deserialize(p))
            end
            res_full = AIMORA.execute_circuit_study!(prep_full)
            @test res_full.maximum_kcl_residual_a < 1.0e-7
            @test res_full.switching_event_count > 40
            assert_full_restart_parity(res_rt, res_full)
            # Quantitative current sharing across asymmetric 0.25 Ohm / 0.30 Ohm parallel filter branches
            i1_rms = rms_vec(signal_series(res_full, :i_1))
            i2_rms = rms_vec(signal_series(res_full, :i_2))
            @test i1_rms > 1.0 && i2_rms > 1.0
            @test abs(i1_rms - i2_rms) / max(i1_rms, i2_rms) < 0.25
        end

        @testset "Negative diagnostic: incommensurate multi-frequency circuit selects transient and refuses periodic" begin
            init_tr = AIMORA.initialize_model(st_aper)
            @test init_tr.selection.selected_strategy === AIMORA.TransientInitialization
            res_aper = AIMORA.execute_circuit_study!(init_tr.prepared)
            @test res_aper.maximum_kcl_residual_a < 1.0e-8
            @test_throws gc.CircuitPeriodicInitializationError AIMORA.initialize_model(
                st_aper; strategy=AIMORA.PeriodicInitialization,
            )
        end
    end
end
