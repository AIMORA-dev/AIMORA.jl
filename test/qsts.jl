@testset "quasi-static time-series (QSTS) contract" begin
    PF = AIMORA.BalancedPowerFlow
    QS = AIMORA.QSTSStudy

    pf3 = PF.BalancedPowerFlowCase(
        revision = "qsts-contract-3bus", base_mva = 100.0,
        buses = [
            PF.BalancedBus(id = "B1", nominal_kv = 230.0, bus_type = :slack, v_init_pu = 1.02),
            PF.BalancedBus(id = "B2", nominal_kv = 230.0, bus_type = :pq,    v_init_pu = 1.00),
            PF.BalancedBus(id = "B3", nominal_kv = 230.0, bus_type = :pq,    v_init_pu = 1.00),
        ],
        generators = [PF.BalancedGenerator(id = "G1", bus = "B1", p_mw = 40.0, v_setpoint_pu = 1.02)],
        loads = [PF.BalancedLoad(id = "L3", bus = "B3", p_mw = 40.0, q_mvar = 12.0)],
        branches = [
            PF.BalancedBranch(id = "T12", from_bus = "B1", to_bus = "B2", r_pu = 0.005, x_pu = 0.06, tap_ratio = 1.0, kind = :transformer),
            PF.BalancedBranch(id = "L23", from_bus = "B2", to_bus = "B3", r_pu = 0.015, x_pu = 0.12),
        ],
    )

    @test_throws ArgumentError QS.QSTSCase(base_case = pf3, times_s = [0.0, 10.0, 10.0])
    @test_throws ArgumentError QS.QSTSStorageSpec(id = "S1", bus_id = "B3", p_max_mw = 5.0, e_max_mwh = 10.0, soc_init = 0.95, soc_min = 0.1, soc_max = 0.9)
    @test_throws ArgumentError QS.QSTSCapacitorSpec(id = "C1", bus_id = "B3", q_per_step_mvar = 5.0, v_on_pu = 1.04, v_off_pu = 0.98)

    times = collect(0.0:900.0:(5.0 * 900.0))
    prof = QS.QSTSProfile(id = "ld", target_kind = :load, target_id = "*", values_p = [0.8, 1.0, 1.3, 1.4, 1.1, 0.9])
    qc = QS.QSTSCase(
        revision = "qsts-contract-v1", base_case = pf3, times_s = times,
        profiles = [prof],
        regulators = [QS.QSTSRegulatorSpec(id = "REG1", branch_id = "T12", controlled_bus_id = "B3", v_target_pu = 1.00, deadband_pu = 0.015, delay_s = 0.0)],
        capacitors = [QS.QSTSCapacitorSpec(id = "CAP1", bus_id = "B3", q_per_step_mvar = 6.0, max_steps = 2, v_on_pu = 0.97, v_off_pu = 1.03, delay_s = 0.0)],
        storages = [QS.QSTSStorageSpec(id = "BAT1", bus_id = "B3", p_max_mw = 10.0, e_max_mwh = 20.0, soc_init = 0.5, control_mode = :schedule, schedule_mw = [-5.0, 0.0, 8.0, 8.0, 0.0, -4.0])],
    )

    if !AIMORA.solver_available()
        r = QS.run_qsts(qc)
        @test r isa AIMORA.SolverUnavailableResult
        @test r.required_capability === :qsts
        u = QS.run_qsts_uncertainty_envelope(qc, [QS.QSTSUncertaintyScenario(id = "base")])
        @test u isa AIMORA.SolverUnavailableResult
        @test u.required_capability === :qsts
    else
        r_warm = QS.run_qsts(qc; settings = QS.QSTSSettings(use_warm_start = true))
        r_cold = QS.run_qsts(qc; settings = QS.QSTSSettings(use_warm_start = false))
        @test r_warm.status === :converged
        @test maximum(abs, r_warm.bus_voltage_pu .- r_cold.bus_voltage_pu) < 1.0e-10
        @test maximum(abs, r_warm.storage_energy_balance_error_mwh) < 1.0e-12
        @test all(s -> 0.1 - 1.0e-12 <= s <= 0.9 + 1.0e-12, r_warm.storage_soc)

        # Checkpoint / cold restart bit-for-bit parity from step 3
        r_half = QS.run_qsts(qc; stop_step = 3)
        r_res  = QS.run_qsts(qc; checkpoint = r_half.final_checkpoint)
        @test r_res.status === :converged
        @test maximum(abs, r_res.bus_voltage_pu .- r_warm.bus_voltage_pu[:, 4:6]) == 0.0
        @test maximum(abs, r_res.storage_soc .- r_warm.storage_soc[:, 4:6]) == 0.0

        # Uncertainty envelope
        env = QS.run_qsts_uncertainty_envelope(qc, [
            QS.QSTSUncertaintyScenario(id = "lo", load_multiplier = 0.8),
            QS.QSTSUncertaintyScenario(id = "md", load_multiplier = 1.0),
            QS.QSTSUncertaintyScenario(id = "hi", load_multiplier = 1.2),
        ])
        @test env.status === :converged
        @test all(env.v_min_p10_pu .<= env.v_min_p50_pu .+ 1.0e-12)
        @test all(env.v_min_p50_pu .<= env.v_min_p90_pu .+ 1.0e-12)
    end
end
