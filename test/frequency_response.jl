@testset "phasor IBR (GFL/GFM) and frequency response BESS contract" begin
    PF = AIMORA.BalancedPowerFlow
    RMS = AIMORA.RMSDynamics
    FR = AIMORA.FrequencyResponseStudy

    # 1. Open-core 7-site 303 MW allocation & matched-capacity builder checks
    sites = FR.ieee39_bess_303mw_sites()
    @test length(sites) == 7
    @test sum(s.rated_mw for s in sites) ≈ 303.0 atol = 1.0e-12
    @test sum(s.energy_mwh for s in sites) ≈ 606.0 atol = 1.0e-12

    ibr_no  = FR.build_bess_ibr_specs(sites; treatment = :no_ffr)
    ibr_agg = FR.build_bess_ibr_specs(sites; treatment = :aggregate_fleet, ffr_mode = :combined, fleet_droop_mw_per_hz = 600.0, fleet_derivative_mws_per_hz = 180.0)
    ibr_ind = FR.build_bess_ibr_specs(sites; treatment = :individual_sites, ffr_mode = :combined, fleet_droop_mw_per_hz = 600.0, fleet_derivative_mws_per_hz = 180.0)
    @test sum(x.p_rated_mw for x in ibr_no) == sum(x.p_rated_mw for x in ibr_agg) == sum(x.p_rated_mw for x in ibr_ind) == 303.0
    @test all(x -> x.ffr.mode === :none, ibr_no)
    @test all(x -> x.ffr.sensing === :shared_coi, ibr_agg)
    @test all(x -> x.ffr.sensing === :local_pll, ibr_ind)
    @test sum(x.ffr.droop_mw_per_hz for x in ibr_agg) ≈ 600.0 atol = 1.0e-12
    @test sum(x.ffr.droop_mw_per_hz for x in ibr_ind) ≈ 600.0 atol = 1.0e-12

    # 2. 3-bus hybrid Synchronous + GFL + GFM network test
    pf_case = PF.BalancedPowerFlowCase(
        revision = "ibr-unit-3bus-v1",
        base_mva = 100.0,
        frequency_hz = 60.0,
        buses = [
            PF.BalancedBus(id = "B1", nominal_kv = 230.0, bus_type = :slack, v_init_pu = 1.02),
            PF.BalancedBus(id = "B2", nominal_kv = 230.0, bus_type = :pv, v_init_pu = 1.01),
            PF.BalancedBus(id = "B3", nominal_kv = 230.0, bus_type = :pq, v_init_pu = 1.00),
        ],
        generators = [
            PF.BalancedGenerator(id = "SG1", bus = "B1", p_mw = 90.0, v_setpoint_pu = 1.02, slack_weight = 1.0),
            PF.BalancedGenerator(id = "IBR2", bus = "B2", p_mw = 40.0, v_setpoint_pu = 1.01),
        ],
        loads = [
            PF.BalancedLoad(id = "L3", bus = "B3", p_mw = 125.0, q_mvar = 25.0),
        ],
        branches = [
            PF.BalancedBranch(id = "L13", from_bus = "B1", to_bus = "B3", r_pu = 0.01, x_pu = 0.10, b_ch_pu = 0.02),
            PF.BalancedBranch(id = "L23", from_bus = "B2", to_bus = "B3", r_pu = 0.01, x_pu = 0.10, b_ch_pu = 0.02),
            PF.BalancedBranch(id = "L12", from_bus = "B1", to_bus = "B2", r_pu = 0.015, x_pu = 0.15, b_ch_pu = 0.02),
        ],
    )

    sg1 = RMS.RMSSynchronousMachineSpec(
        id = "SG1", generator_id = "SG1", bus = "B1", model = :two_axis, mva_base = 150.0, h_s = 5.0, d_pu = 1.5,
        exciter = RMS.RMSExciterSpec(kind = :ieee_st1a, ka = 50.0),
        governor = RMS.RMSGovernorSpec(kind = :tgov1, droop_r = 0.05),
    )
    gfl2 = RMS.RMSIBRSpec(
        id = "GFL_B2", generator_id = "IBR2", bus = "B2", control_mode = :gfl,
        mva_base = 60.0, p_rated_mw = 50.0, energy_mwh = 100.0, i_max_pu = 1.15,
        ffr = RMS.RMSFFRControlSpec(mode = :combined, sensing = :local_pll, droop_mw_per_hz = 60.0, derivative_mws_per_hz = 20.0, p_charge_max_mw = 50.0, p_discharge_max_mw = 50.0),
    )
    gfm3 = RMS.RMSIBRSpec(
        id = "GFM_B3", generator_id = nothing, bus = "B3", control_mode = :gfm,
        mva_base = 50.0, p_rated_mw = 40.0, energy_mwh = 80.0, i_max_pu = 1.20,
        ffr = RMS.RMSFFRControlSpec(mode = :droop, sensing = :local_pll, droop_mw_per_hz = 40.0, p_charge_max_mw = 40.0, p_discharge_max_mw = 40.0),
    )

    case_ibr = RMS.RMSDynamicsCase(
        revision = "ibr-unit-flat-v1",
        power_flow_case = pf_case,
        machines = [sg1],
        ibrs = [gfl2, gfm3],
        t_start_s = 0.0,
        t_stop_s = 0.5,
    )
    @test isempty(RMS.validate_rms_case(case_ibr))

    if AIMORA.solver_available()
        @test :phasor_ibr_frequency_response in getfield.(AIMORA.solver_capabilities(), :id)
        op = PF.run_balanced_power_flow(pf_case)
        @test op.status === :converged

        # Zero-artificial-settling initialization for both GFL and GFM IBRs
        init = RMS.initialize_rms_dynamics(case_ibr, op)
        @test init.valid
        @test init.max_initial_differential_residual < 1.0e-11
        @test init.max_initial_algebraic_residual < 1.0e-11
        @test length(init.ibr_points) == 2

        res_flat = RMS.run_rms_dynamics(case_ibr, op)
        @test res_flat.status === :converged
        @test maximum(abs.(res_flat.coi_frequency_hz .- 60.0)) < 1.0e-7

        # Load step (+25 MW) triggers positive BESS FFR delivery and 20 ms PMU extraction
        case_step = RMS.RMSDynamicsCase(
            revision = "ibr-unit-step-v1",
            power_flow_case = pf_case,
            machines = [sg1],
            ibrs = [gfl2, gfm3],
            events = [RMS.RMSEventSpec(id = "step_b3", time_s = 0.1, kind = :load_step, target_id = "B3", delta_p_mw = 25.0)],
            t_start_s = 0.0,
            t_stop_s = 1.5,
        )
        res_st = RMS.run_rms_dynamics(case_step, op)
        @test res_st.status === :converged
        metrics = FR.analyze_frequency_response(res_st; event_time_s = 0.1, rocof_window_s = 0.2)
        @test metrics.f_nadir_hz < 60.0
        @test metrics.peak_bess_delivered_mw > 5.0
        @test metrics.bess_energy_mwh > 0.0
        @test res_st.ibr_soc[1, end] < res_st.ibr_soc[1, 1]

        # 20 ms PMU extraction produces exact 0.02 s uniform cadence
        pmu_rec = FR.extract_pmu_streams_20ms(res_st; event_time_s = 0.1, disturbance_delta_p_mw = -25.0)
        @test pmu_rec.dt_pmu_s == 0.02
        @test length(pmu_rec.time_s) == 76
        @test maximum(abs.(diff(pmu_rec.time_s) .- 0.02)) < 1.0e-12
    end
end
