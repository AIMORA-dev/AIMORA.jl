@testset "small-signal and modal analysis contract" begin
    PF = AIMORA.BalancedPowerFlow
    RMS = AIMORA.RMSDynamics
    SS = AIMORA.SmallSignalStudy

    @test SS.classify_state_subsystem("G1.omega") === :rotor_swing
    @test SS.classify_state_subsystem("G1.eqp") === :machine_flux
    @test SS.classify_state_subsystem("G1.avr_vr") === :exciter_avr
    @test SS.classify_state_subsystem("G1.gov_x1") === :governor
    @test SS.classify_state_subsystem("G1.pss_xw") === :pss
    @test SS.classify_state_subsystem("M1.slip") === :motor
    @test SS.classify_state_subsystem("BESS_1.p_ffr_mw") === :ibr_bess
    @test SS.classify_state_subsystem("VSC1.v_dc") === :facts_hvdc

    pf_case = PF.BalancedPowerFlowCase(
        revision = "ss-unit-2mach-v1",
        base_mva = 100.0,
        frequency_hz = 60.0,
        buses = [
            PF.BalancedBus(id = "B1", nominal_kv = 230.0, bus_type = :slack, v_init_pu = 1.02),
            PF.BalancedBus(id = "B2", nominal_kv = 230.0, bus_type = :pv, v_init_pu = 1.01),
            PF.BalancedBus(id = "B3", nominal_kv = 230.0, bus_type = :pq, v_init_pu = 1.00),
        ],
        generators = [
            PF.BalancedGenerator(id = "G1", bus = "B1", p_mw = 100.0, v_setpoint_pu = 1.02, slack_weight = 1.0),
            PF.BalancedGenerator(id = "G2", bus = "B2", p_mw = 80.0, v_setpoint_pu = 1.01),
        ],
        loads = [PF.BalancedLoad(id = "L3", bus = "B3", p_mw = 175.0, q_mvar = 30.0)],
        branches = [
            PF.BalancedBranch(id = "L13", from_bus = "B1", to_bus = "B3", r_pu = 0.01, x_pu = 0.12, b_ch_pu = 0.02),
            PF.BalancedBranch(id = "L23", from_bus = "B2", to_bus = "B3", r_pu = 0.01, x_pu = 0.12, b_ch_pu = 0.02),
        ],
    )
    m1 = RMS.RMSSynchronousMachineSpec(id = "G1", generator_id = "G1", bus = "B1", model = :two_axis, mva_base = 200.0, h_s = 5.0, d_pu = 2.0, exciter = RMS.RMSExciterSpec(kind = :ieee_st1a, ka = 40.0), governor = RMS.RMSGovernorSpec(kind = :tgov1))
    m2 = RMS.RMSSynchronousMachineSpec(id = "G2", generator_id = "G2", bus = "B2", model = :two_axis, mva_base = 150.0, h_s = 4.0, d_pu = 2.0, exciter = RMS.RMSExciterSpec(kind = :ieee_st1a, ka = 40.0), governor = RMS.RMSGovernorSpec(kind = :tgov1))
    rc = RMS.RMSDynamicsCase(revision = "ss-unit-rms-v1", power_flow_case = pf_case, machines = [m1, m2])

    if !AIMORA.solver_available()
        # Open-core returns typed SolverUnavailableResult
        op_open = PF.run_balanced_power_flow(pf_case)
        @test op_open isa AIMORA.SolverUnavailableResult
    else
        @test :small_signal_modal in getfield.(AIMORA.solver_capabilities(), :id)
        op = PF.run_balanced_power_flow(pf_case)
        res = SS.run_small_signal_analysis(rc, op)
        @test res.status === :converged
        @test res.small_signal_stable
        @test res.biorthogonality_residual < 1.0e-10
        @test res.max_participation_sum_error < 1.0e-11
        osc = filter(m -> m.omega_rad_s > 0.5 && m.mode_class in (:electromechanical_interarea, :electromechanical_local), res.modes)
        @test !isempty(osc)
        sh = SS.extract_electromechanical_mode_shape(res, osc[1].index)
        @test length(sh.machine_speed_shapes) == 2
        @test abs(abs(sh.machine_speed_shapes[1].phase_deg - sh.machine_speed_shapes[2].phase_deg) - 180.0) < 35.0
        # Residues & linear vs nonlinear check
        nx = length(res.x_names)
        B = zeros(Float64, nx, 1); B[2, 1] = 1.0
        C = zeros(Float64, 1, nx); C[1, 2] = 1.0
        rr = SS.compute_modal_residues(res, B, C; input_names = ["pm_g1"], output_names = ["omega_g1"])
        @test size(rr.residues) == (1, 1, nx)
        cmp = SS.compare_linear_vs_nonlinear_small_perturbation(rc, op; load_step_bus = "B3", delta_p_mw = 0.5, t_stop_s = 0.8)
        @test cmp.max_rel_state_error < 0.02
    end
end
