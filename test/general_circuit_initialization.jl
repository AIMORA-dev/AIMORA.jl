using Test
using LinearAlgebra
using Serialization
using AIMORA

@testset "Circuit-, component-, and equation-level public contracts and structural analysis" begin
    gc = AIMORA.GeneralCircuits

    # 1. Connectivity hazard detection: floating ungrounded subgraph & voltage-capacitor loop
    cb_float = gc.CircuitBuilder(:floating_subgraph_check)
    gc.add_voltage_source!(cb_float, :V1, 1, 0; dc_offset_v=100.0, series_resistance_ohm=0.5)
    gc.add_resistor!(cb_float, :R1, 1, 0; resistance_ohm=10.0)
    gc.add_resistor!(cb_float, :R_isolated, 2, 3; resistance_ohm=25.0)
    an_float = gc.analyze_circuit_equations(gc.build_circuit(cb_float))
    @test an_float.connectivity.floating_nodes == [2, 3]
    @test an_float.aperiodic_reason === :floating_ungrounded_subgraph

    cb_vcloop = gc.CircuitBuilder(:vc_loop_hazard_check)
    gc.add_voltage_source!(cb_vcloop, :V_ideal, 1, 0; dc_offset_v=100.0, series_resistance_ohm=0.0)
    gc.add_capacitor!(cb_vcloop, :C_par, 1, 0; capacitance_f=50.0e-6)
    an_vcloop = gc.analyze_circuit_equations(gc.build_circuit(cb_vcloop))
    @test an_vcloop.connectivity.voltage_capacitor_loop_hazard

    # 2. Automatic equation analysis, fast/slow mode spectrum, strategy, integration method, and timestep
    cb_sw = gc.CircuitBuilder(:analysis_pwm_converter)
    gc.add_voltage_source!(cb_sw, :V_dc, 1, 0; dc_offset_v=400.0, series_resistance_ohm=0.02)
    gc.add_capacitor!(cb_sw, :C_dc, 1, 0; capacitance_f=2.0e-3, initial_voltage_v=400.0)
    gc.add_half_bridge_leg!(cb_sw, :leg1, 1, 2, 0; snubber_resistance_ohm=200.0, snubber_capacitance_f=5.0e-9)
    gc.add_series_rl!(cb_sw, :L_out, 2, 3; resistance_ohm=0.2, inductance_h=4.0e-3)
    gc.add_resistor!(cb_sw, :R_out, 3, 0; resistance_ohm=10.0)
    gc.add_probe!(cb_sw, gc.BranchCurrentProbe(:i_out, :L_out))
    gc.add_control!(cb_sw, gc.ReferenceSignalBlock(:ref_gen, :i_ref; amplitude=15.0, frequency_hz=50.0))
    gc.add_control!(cb_sw, gc.PIControllerBlock(:pi_i, :i_ref, :i_out, :mod; kp=0.04, ki=12.0, sample_period_s=100.0e-6))
    gc.add_control!(cb_sw, gc.CarrierPWMModulatorBlock(:pwm1, :mod, :leg1; carrier_frequency_hz=5000.0))

    st_sw = gc.CircuitStudy(gc.build_circuit(cb_sw); start_time_s=0.0, stop_time_s=0.02, timestep_s=:automatic)
    @test st_sw.analysis.recommended_strategy === AIMORA.PeriodicInitialization
    @test st_sw.analysis.recommended_integration_method === :event_localized_trapezoidal_with_bdf1_damping
    @test isapprox(0.02 / st_sw.timestep_s, round(0.02 / st_sw.timestep_s); atol=1.0e-9)
    @test isapprox(100.0e-6 / st_sw.timestep_s, round(100.0e-6 / st_sw.timestep_s); atol=1.0e-9)
    @test AIMORA.periodic_initialization_supported(st_sw)
    @test AIMORA.select_initialization_strategy(st_sw).selected_strategy === AIMORA.PeriodicInitialization

    if !AIMORA.solver_available()
        unavail = AIMORA.prepare_circuit_study(st_sw)
        @test unavail isa AIMORA.SolverUnavailableResult
        @test unavail.operation === :prepare_circuit_study
        @test unavail.mode === :open_core
    end
end

if AIMORA.solver_available()
    @testset "Unseen custom circuit topologies automatic initialization, conservation, and exact restart" begin
        gc = AIMORA.GeneralCircuits

        @testset "Unseen Topology 1: Custom H-bridge PWM inverter with sampled PI control, Cauer thermal, and nonlinear cubic load" begin
            cb = gc.CircuitBuilder(:unseen_hbridge_pwm_nonlinear_load)
            gc.add_voltage_source!(cb, :V_dc, 1, 0; dc_offset_v=400.0, series_resistance_ohm=0.02)
            gc.add_capacitor!(cb, :C_dc, 1, 0; capacitance_f=2.0e-3, initial_voltage_v=400.0)
            gc.add_half_bridge_leg!(
                cb, :leg_a, 1, 2, 0;
                kind=:igbt,
                on_resistance_ohm=2.0e-3,
                snubber_resistance_ohm=200.0,
                snubber_capacitance_f=5.0e-9,
                thermal_resistance_k_per_w=[0.20, 0.35],
                thermal_capacitance_j_per_k=[0.04, 0.30],
                ambient_temperature_k=300.0,
                initially_upper_on=true,
            )
            gc.add_half_bridge_leg!(
                cb, :leg_b, 1, 3, 0;
                kind=:igbt,
                on_resistance_ohm=2.0e-3,
                snubber_resistance_ohm=200.0,
                snubber_capacitance_f=5.0e-9,
                thermal_resistance_k_per_w=[0.20, 0.35],
                thermal_capacitance_j_per_k=[0.04, 0.30],
                ambient_temperature_k=300.0,
                initially_upper_on=false,
            )
            gc.add_series_rl!(cb, :L_filter, 2, 4; resistance_ohm=0.25, inductance_h=4.0e-3)
            gc.add_capacitor!(cb, :C_filter, 4, 3; capacitance_f=20.0e-6)
            gc.add_resistor!(cb, :R_load, 4, 3; resistance_ohm=15.0)
            gc.add_nonlinear_resistor!(
                cb, :NL_load, 4, 3;
                linear_conductance_s=0.01,
                cubic_coefficient_a_per_v3=1.5e-6,
            )

            gc.add_probe!(cb, gc.BranchCurrentProbe(:i_ind, :L_filter))
            gc.add_probe!(cb, gc.NodeVoltageProbe(:v_load, 4, 3))
            gc.add_control!(cb, gc.ReferenceSignalBlock(:i_ref_src, :i_ref; amplitude=18.0, frequency_hz=50.0))
            gc.add_control!(cb, gc.PIControllerBlock(
                :pi_curr, :i_ref, :i_ind, :m_a;
                kp=0.035,
                ki=15.0,
                output_limits=(-0.90, 0.90),
                sample_period_s=100.0e-6,
            ))
            gc.add_control!(cb, gc.SummingJunctionBlock(:inv_mod, :m_b, [(:m_a, -1.0)]))
            gc.add_control!(cb, gc.FirstOrderFilterBlock(:v_lpf, :v_load, :v_load_filt; time_constant_s=0.06))
            gc.add_control!(cb, gc.CarrierPWMModulatorBlock(
                :pwm_a, :m_a, :leg_a;
                carrier_frequency_hz=5000.0,
                modulation_range=(-1.0, 1.0),
                hardware_fixed_grid=false,
            ))
            gc.add_control!(cb, gc.CarrierPWMModulatorBlock(
                :pwm_b, :m_b, :leg_b;
                carrier_frequency_hz=5000.0,
                modulation_range=(-1.0, 1.0),
                hardware_fixed_grid=false,
            ))

            study = gc.CircuitStudy(
                gc.build_circuit(cb);
                start_time_s=0.0,
                stop_time_s=0.02,
                timestep_s=:automatic,
                integration_method=:automatic,
            )

            pol = AIMORA.ModelInitializationPolicy(
                strategy=:automatic,
                maximum_iterations=14,
                relative_state_tolerance=1.0e-3,
                first_step_scaled_discontinuity_tolerance=5.0e-3,
            )
            init_res = AIMORA.initialize_model(study, pol)
            @test init_res.selection.selected_strategy === AIMORA.PeriodicInitialization
            @test init_res.report !== nothing
            @test init_res.report.status === :converged
            @test init_res.report.maximum_scaled_residual <= 1.0e-3
            @test init_res.report.maximum_kcl_residual_a < 1.0e-8
            j_temps = [v.extended_fidelity.thermal.node_temperature_k[1] for v in init_res.prepared.runtime.valves]
            @test maximum(j_temps) > 300.01

            prep_full = deepcopy(init_res.prepared)
            prep_half = deepcopy(init_res.prepared)
            half_steps = div(round(Int, 0.02 / study.timestep_s), 2)
            AIMORA.advance_circuit_study!(prep_half, half_steps)
            res_restarted = mktempdir() do dir
                p = joinpath(dir, "hbridge_half.bin")
                serialize(p, prep_half)
                AIMORA.execute_circuit_study!(deserialize(p))
            end
            res_full = AIMORA.execute_circuit_study!(prep_full)
            @test res_full.maximum_kcl_residual_a < 1.0e-8
            @test res_full.switching_event_count > 50
            @test res_restarted.deterministic_signature_sha256 == res_full.deterministic_signature_sha256
        end

        @testset "Unseen Topology 2: Custom 4-diode Graetz bridge rectifier with AC inductance and DC LC smoothing filter" begin
            cb = gc.CircuitBuilder(:unseen_diode_bridge_rectifier)
            gc.add_voltage_source!(cb, :V_ac, 1, 3; amplitude_v=170.0, frequency_hz=50.0, series_resistance_ohm=0.05)
            gc.add_series_rl!(cb, :L_ac, 1, 2; resistance_ohm=0.15, inductance_h=1.5e-3)
            gc.add_resistor!(cb, :R_ref_bleed, 3, 0; resistance_ohm=1.0e5)
            gc.add_diode!(cb, :D1, 2, 4; on_resistance_ohm=5.0e-3, forward_voltage_drop_v=0.7)
            gc.add_diode!(cb, :D2, 3, 4; on_resistance_ohm=5.0e-3, forward_voltage_drop_v=0.7)
            gc.add_diode!(cb, :D3, 0, 2; on_resistance_ohm=5.0e-3, forward_voltage_drop_v=0.7)
            gc.add_diode!(cb, :D4, 0, 3; on_resistance_ohm=5.0e-3, forward_voltage_drop_v=0.7)
            gc.add_series_rl!(cb, :L_dc, 4, 5; resistance_ohm=0.20, inductance_h=8.0e-3)
            gc.add_capacitor!(cb, :C_dc, 5, 0; capacitance_f=1.5e-3, initial_voltage_v=100.0)
            gc.add_resistor!(cb, :R_dc, 5, 0; resistance_ohm=20.0)
            gc.add_probe!(cb, gc.NodeVoltageProbe(:v_dc_load, 5, 0))

            study = gc.CircuitStudy(gc.build_circuit(cb); start_time_s=0.0, stop_time_s=0.02, timestep_s=25.0e-6)
            pol = AIMORA.ModelInitializationPolicy(
                strategy=:automatic,
                maximum_iterations=14,
                relative_state_tolerance=1.0e-3,
                first_step_scaled_discontinuity_tolerance=5.0e-3,
            )
            init_res = AIMORA.initialize_model(study, pol)
            @test init_res.report !== nothing && init_res.report.status === :converged
            @test init_res.report.maximum_scaled_residual <= 1.0e-3

            res = AIMORA.execute_circuit_study!(deepcopy(init_res.prepared))
            @test res.maximum_kcl_residual_a < 1.0e-8
            v_dc_trace = res.trace.node_voltage_v[5, :]
            @test abs(v_dc_trace[end] - v_dc_trace[1]) / max(abs(v_dc_trace[1]), 1.0) < 1.5e-3
            @test 95.0 < sum(v_dc_trace) / length(v_dc_trace) < 165.0
        end

        @testset "Unseen Topology 3: Custom antiparallel thyristor AC phase controller at 60 Hz" begin
            cb = gc.CircuitBuilder(:unseen_thyristor_ac_controller)
            gc.add_voltage_source!(cb, :V_ac60, 1, 0; amplitude_v=240.0, frequency_hz=60.0, series_resistance_ohm=0.05)
            gc.add_thyristor!(cb, :T_pos, 1, 2; on_resistance_ohm=2.0e-3, holding_current_a=0.02)
            gc.add_thyristor!(cb, :T_neg, 2, 1; on_resistance_ohm=2.0e-3, holding_current_a=0.02)
            gc.add_series_rl!(cb, :RL_load, 2, 0; resistance_ohm=8.0, inductance_h=18.0e-3)
            gc.add_control!(cb, gc.ThyristorPhaseTriggerBlock(
                :trig_pos, :T_pos; frequency_hz=60.0, firing_angle_rad=deg2rad(50.0), half_cycle_polarity=1,
            ))
            gc.add_control!(cb, gc.ThyristorPhaseTriggerBlock(
                :trig_neg, :T_neg; frequency_hz=60.0, firing_angle_rad=deg2rad(50.0), half_cycle_polarity=-1,
            ))

            study = gc.CircuitStudy(gc.build_circuit(cb); start_time_s=0.0, stop_time_s=(1.0 / 60.0), timestep_s=:automatic)
            @test isapprox(study.analysis.fundamental_frequency_hz, 60.0; atol=1.0e-9)
            pol = AIMORA.ModelInitializationPolicy(
                strategy=:automatic,
                maximum_iterations=12,
                relative_state_tolerance=1.0e-3,
                first_step_scaled_discontinuity_tolerance=5.0e-3,
            )
            init_res = AIMORA.initialize_model(study, pol)
            @test init_res.report !== nothing && init_res.report.status === :converged
            res = AIMORA.execute_circuit_study!(deepcopy(init_res.prepared))
            @test res.maximum_kcl_residual_a < 1.0e-8
            i_load = res.trace.component_current_a[end, :]
            @test abs(i_load[end] - i_load[1]) < 5.0e-2
        end

        @testset "Unseen Topology 4: Time-invariant DC RLC + nonlinear cubic network automatic SteadyStateInitialization" begin
            cb = gc.CircuitBuilder(:unseen_dc_rlc_nonlinear_equilibrium)
            gc.add_voltage_source!(cb, :V_dc, 1, 0; dc_offset_v=120.0, series_resistance_ohm=0.0)
            gc.add_series_rl!(cb, :L1, 1, 2; resistance_ohm=2.0, inductance_h=15.0e-3, initial_current_a=0.0)
            gc.add_capacitor!(cb, :C1, 2, 0; capacitance_f=250.0e-6, initial_voltage_v=0.0)
            gc.add_inductor!(cb, :L2, 2, 3; inductance_h=10.0e-3, series_resistance_ohm=1.5, initial_current_a=0.0)
            gc.add_capacitor!(cb, :C2, 3, 0; capacitance_f=150.0e-6, initial_voltage_v=0.0)
            gc.add_resistor!(cb, :R_load, 3, 0; resistance_ohm=16.5)
            gc.add_nonlinear_resistor!(cb, :NL_shunt, 3, 0; linear_conductance_s=0.01, cubic_coefficient_a_per_v3=5.0e-6)
            gc.add_probe!(cb, gc.NodeVoltageProbe(:v3, 3, 0))
            gc.add_control!(cb, gc.FirstOrderFilterBlock(:v3_lpf, :v3, :v3_filt; time_constant_s=0.05))

            study = gc.CircuitStudy(gc.build_circuit(cb); start_time_s=0.0, stop_time_s=0.01, timestep_s=50.0e-6)
            sel = AIMORA.select_initialization_strategy(study)
            @test sel.selected_strategy === AIMORA.SteadyStateInitialization

            init_res = AIMORA.initialize_model(study)
            @test init_res.selection.selected_strategy === AIMORA.SteadyStateInitialization
            @test init_res.report !== nothing && init_res.report.status === :converged
            @test init_res.report.first_step_maximum_scaled_discontinuity < 1.0e-10

            res = AIMORA.execute_circuit_study!(deepcopy(init_res.prepared))
            @test res.maximum_kcl_residual_a < 1.0e-10
            v3_trace = res.trace.node_voltage_v[3, :]
            @test maximum(v3_trace) - minimum(v3_trace) < 1.0e-9
            @test maximum(abs, res.trace.energy_balance_residual_j) < 1.0e-8
        end

        @testset "Unseen Topology 5: Non-periodic circuits automatic TransientInitialization and explicit periodic diagnostics" begin
            cb_inc = gc.CircuitBuilder(:unseen_incommensurate_dual_freq)
            gc.add_voltage_source!(cb_inc, :V50, 1, 0; amplitude_v=100.0, frequency_hz=50.0, series_resistance_ohm=1.0)
            gc.add_voltage_source!(cb_inc, :V60, 2, 0; amplitude_v=100.0, frequency_hz=60.0, series_resistance_ohm=1.0)
            gc.add_series_rl!(cb_inc, :L_tie, 1, 2; resistance_ohm=0.5, inductance_h=5.0e-3)
            gc.add_capacitor!(cb_inc, :C_shunt, 2, 0; capacitance_f=100.0e-6)

            study_inc = gc.CircuitStudy(gc.build_circuit(cb_inc); start_time_s=0.0, stop_time_s=0.02, timestep_s=50.0e-6)
            sel_inc = AIMORA.select_initialization_strategy(study_inc)
            @test sel_inc.selected_strategy === AIMORA.TransientInitialization
            @test sel_inc.rationale === :incommensurate_frequencies
            @test_throws gc.CircuitPeriodicInitializationError AIMORA.initialize_model(study_inc; strategy=:periodic)

            diag_inc = AIMORA.initialize_model(study_inc; strategy=:periodic, on_nonconvergence=:diagnostic_report)
            @test diag_inc.report.status === :non_convergent
            @test diag_inc.report.diagnostic_code === :incommensurate_frequencies
            @test !isempty(diag_inc.report.diagnostics)

            cb_drift = gc.CircuitBuilder(:unseen_aperiodic_drift_circuit)
            gc.add_voltage_source!(cb_drift, :V_ac, 1, 0; amplitude_v=100.0, frequency_hz=50.0, series_resistance_ohm=0.5)
            gc.add_series_rl!(cb_drift, :RL1, 1, 0; resistance_ohm=10.0, inductance_h=10.0e-3)
            gc.add_probe!(cb_drift, gc.BranchCurrentProbe(:i_ac, :RL1))
            gc.add_control!(cb_drift, gc.CustomEquationControlBlock(
                :energy_accumulator,
                [:i_ac],
                [:accum_charge],
                (x, u, _t, dt) -> (Float64[x[1] + dt * (abs(u[1]) + 1.0)], Float64[x[1]]);
                state_dimension=1,
                state_scales=[1.0],
            ))
            study_drift = gc.CircuitStudy(gc.build_circuit(cb_drift); start_time_s=0.0, stop_time_s=0.02, timestep_s=50.0e-6)
            pol_drift = AIMORA.ModelInitializationPolicy(strategy=:periodic, maximum_iterations=5, relative_state_tolerance=1.0e-4)
            @test_throws gc.CircuitPeriodicInitializationError AIMORA.initialize_model(study_drift, pol_drift)
            diag_drift = AIMORA.initialize_model(study_drift, pol_drift; on_nonconvergence=:diagnostic_report)
            @test diag_drift.report.status === :non_convergent
            @test diag_drift.report.diagnostic_code in (:aperiodic_state_drift, :residual_stagnation)
            @test diag_drift.report.dominant_state_owner === :control_system_blocks
            @test !isempty(diag_drift.report.diagnostics)
        end
    end
end
