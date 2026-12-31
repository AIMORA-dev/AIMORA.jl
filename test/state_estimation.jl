@testset "static state and topology estimation contract" begin
    PF = AIMORA.BalancedPowerFlow
    SE = AIMORA.StateEstimationStudy

    pf2 = PF.BalancedPowerFlowCase(
        revision = "se-contract-2bus", base_mva = 100.0,
        buses = [
            PF.BalancedBus(id = "B1", nominal_kv = 138.0, bus_type = :slack, v_init_pu = 1.02),
            PF.BalancedBus(id = "B2", nominal_kv = 138.0, bus_type = :pq,    v_init_pu = 1.00),
        ],
        generators = [PF.BalancedGenerator(id = "G1", bus = "B1", p_mw = 40.0, v_setpoint_pu = 1.02)],
        loads = [PF.BalancedLoad(id = "L2", bus = "B2", p_mw = 40.0, q_mvar = 10.0)],
        branches = [PF.BalancedBranch(id = "L12", from_bus = "B1", to_bus = "B2", r_pu = 0.01, x_pu = 0.10, b_ch_pu = 0.02)],
    )

    @test_throws ArgumentError SE.SEMeasurement(id = "M1", kind = :bad_kind, target_id = "B1", value = 1.0, sigma = 0.01)
    @test_throws ArgumentError SE.SEMeasurement(id = "M1", kind = :v_mag, target_id = "B1", value = 1.0, sigma = 0.0)
    @test_throws ArgumentError SE.SECase(base_case = pf2, measurements = [SE.SEMeasurement(id = "M1", kind = :v_mag, target_id = "B99", value = 1.0, sigma = 0.01)])

    meas = [
        SE.SEMeasurement(id = "V1", kind = :v_mag, target_id = "B1", value = 1.02, sigma = 0.002),
        SE.SEMeasurement(id = "V2", kind = :v_mag, target_id = "B2", value = 1.005, sigma = 0.002),
        SE.SEMeasurement(id = "PF12", kind = :p_flow_from, target_id = "L12", value = 40.16, sigma = 0.5),
        SE.SEMeasurement(id = "QF12", kind = :q_flow_from, target_id = "L12", value = 9.50, sigma = 0.5),
        SE.SEMeasurement(id = "P2", kind = :p_inj, target_id = "B2", value = -40.0, sigma = 0.5),
        SE.SEMeasurement(id = "Q2", kind = :q_inj, target_id = "B2", value = -10.0, sigma = 0.5),
    ]
    sc = SE.SECase(revision = "se-2bus-v1", base_case = pf2, measurements = meas)

    if !AIMORA.solver_available()
        @test SE.analyze_observability(sc) isa AIMORA.SolverUnavailableResult
        r = SE.run_state_estimation(sc)
        @test r isa AIMORA.SolverUnavailableResult
        @test r.required_capability === :state_estimation
    else
        obs = SE.analyze_observability(sc)
        @test obs.is_observable
        @test obs.numerical_rank == 3
        r = SE.run_state_estimation(sc)
        @test r.status === :converged
        @test length(r.voltage_pu) == 2 && all(>(0.0), r.voltage_sigma_pu)
        @test r.chi2_passed
    end
end
