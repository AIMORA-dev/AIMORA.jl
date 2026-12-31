@testset "phasor FACTS and HVDC (8 families) contract" begin
    PF = AIMORA.BalancedPowerFlow
    RMS = AIMORA.RMSDynamics

    @test length(RMS.SUPPORTED_FACTS_HVDC_FAMILIES) == 8
    @test all(f -> f in RMS.SUPPORTED_FACTS_HVDC_FAMILIES,
              (:svc, :statcom, :tcsc, :sssc, :upfc, :lcc_hvdc, :vsc_hvdc, :mmc_hvdc))

    pf_case = PF.BalancedPowerFlowCase(
        revision = "facts-unit-3bus-v1",
        base_mva = 100.0,
        frequency_hz = 60.0,
        buses = [
            PF.BalancedBus(id = "B1", nominal_kv = 230.0, bus_type = :slack, v_init_pu = 1.02),
            PF.BalancedBus(id = "B2", nominal_kv = 230.0, bus_type = :pv, v_init_pu = 1.01),
            PF.BalancedBus(id = "B3", nominal_kv = 230.0, bus_type = :pq, v_init_pu = 0.99),
        ],
        generators = [
            PF.BalancedGenerator(id = "SG1", bus = "B1", p_mw = 110.0, v_setpoint_pu = 1.02, slack_weight = 1.0),
            PF.BalancedGenerator(id = "SG2", bus = "B2", p_mw = 80.0, v_setpoint_pu = 1.01),
        ],
        loads = [
            PF.BalancedLoad(id = "L3", bus = "B3", p_mw = 185.0, q_mvar = 35.0),
        ],
        branches = [
            PF.BalancedBranch(id = "L13", from_bus = "B1", to_bus = "B3", r_pu = 0.01, x_pu = 0.12, b_ch_pu = 0.02),
            PF.BalancedBranch(id = "L23", from_bus = "B2", to_bus = "B3", r_pu = 0.01, x_pu = 0.12, b_ch_pu = 0.02),
            PF.BalancedBranch(id = "L12", from_bus = "B1", to_bus = "B2", r_pu = 0.015, x_pu = 0.15, b_ch_pu = 0.02),
        ],
    )

    m1 = RMS.RMSSynchronousMachineSpec(id = "SG1", generator_id = "SG1", bus = "B1", model = :two_axis, mva_base = 200.0, h_s = 5.0, exciter = RMS.RMSExciterSpec(kind = :ieee_st1a, ka = 40.0), governor = RMS.RMSGovernorSpec(kind = :tgov1))
    m2 = RMS.RMSSynchronousMachineSpec(id = "SG2", generator_id = "SG2", bus = "B2", model = :two_axis, mva_base = 150.0, h_s = 4.0, exciter = RMS.RMSExciterSpec(kind = :ieee_st1a, ka = 40.0), governor = RMS.RMSGovernorSpec(kind = :tgov1))

    # Open-core validation checks (valid + invalid refusal)
    bad_fc = RMS.RMSFACTSHVDCSpec(id = "BAD", family = :tcsc, bus_from = "B1", bus_to = nothing)
    @test !isempty(RMS.validate_rms_case(RMS.RMSDynamicsCase(revision = "bad-fc", power_flow_case = pf_case, machines = [m1, m2], facts_devices = [bad_fc])))

    all8 = [
        RMS.RMSFACTSHVDCSpec(id = "SVC1", family = :svc, bus_from = "B3", mva_base = 100.0),
        RMS.RMSFACTSHVDCSpec(id = "STAT1", family = :statcom, bus_from = "B3", mva_base = 100.0),
        RMS.RMSFACTSHVDCSpec(id = "TCSC1", family = :tcsc, bus_from = "B1", bus_to = "B3", mva_base = 100.0, r_line_pu = 0.01, x_line_pu = 0.12, replaces_branch_id = "L13"),
        RMS.RMSFACTSHVDCSpec(id = "SSSC1", family = :sssc, bus_from = "B2", bus_to = "B3", mva_base = 100.0, r_line_pu = 0.01, x_line_pu = 0.12, replaces_branch_id = "L23"),
        RMS.RMSFACTSHVDCSpec(id = "UPFC1", family = :upfc, bus_from = "B1", bus_to = "B2", mva_base = 100.0, r_line_pu = 0.015, x_line_pu = 0.15, replaces_branch_id = "L12"),
        RMS.RMSFACTSHVDCSpec(id = "LCC1", family = :lcc_hvdc, bus_from = "B1", bus_to = "B3", mva_base = 100.0, p_ref_mw = 40.0),
        RMS.RMSFACTSHVDCSpec(id = "VSC1", family = :vsc_hvdc, bus_from = "B1", bus_to = "B3", mva_base = 100.0, p_ref_mw = 50.0, q_ref_from_mvar = 10.0, q_ref_to_mvar = 15.0),
        RMS.RMSFACTSHVDCSpec(id = "MMC1", family = :mmc_hvdc, bus_from = "B2", bus_to = "B3", mva_base = 100.0, p_ref_mw = 35.0, q_ref_from_mvar = 5.0, q_ref_to_mvar = 10.0),
    ]
    for sp in all8
        @test isempty(RMS.validate_rms_case(RMS.RMSDynamicsCase(revision = "ok-$(sp.id)", power_flow_case = pf_case, machines = [m1, m2], facts_devices = [sp])))
    end

    if AIMORA.solver_available()
        @test :phasor_facts_hvdc in getfield.(AIMORA.solver_capabilities(), :id)
        op = PF.run_balanced_power_flow(pf_case)
        @test op.status === :converged

        # Verify zero-settling init and clean transient execution for all 8 families
        for sp in all8
            c_flat = RMS.RMSDynamicsCase(revision = "flat-$(sp.id)", power_flow_case = pf_case, machines = [m1, m2], facts_devices = [sp], t_stop_s = 0.4)
            init = RMS.initialize_rms_dynamics(c_flat, op)
            @test init.valid
            @test init.max_initial_differential_residual < 1.0e-11
            @test init.max_initial_algebraic_residual < 1.0e-11
            res = RMS.run_rms_dynamics(c_flat, op)
            @test res.status === :converged
            @test maximum(abs.(res.coi_frequency_hz .- 60.0)) < 1.0e-7
        end
    end
end
