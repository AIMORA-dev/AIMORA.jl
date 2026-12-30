@testset "REQ-PF-BALANCED-001 public contracts, SI helpers, and open-core / backend behavior" begin
    BPF = AIMORA.BalancedPowerFlow

    # 1. SI radial feeder case matching dev BalancedCase physics (11 kV -> 0.4 kV cable + transformer + ideal breaker)
    si_case = BPF.BalancedPowerFlowCase(
        revision = "si-radial-feeder-v1",
        base_mva = 1.0,
        frequency_hz = 50.0,
        buses = [
            BPF.BalancedBus(id = "GRID_11", nominal_kv = 11.0, bus_type = :slack, v_init_pu = 1.0, angle_init_deg = 0.0),
            BPF.BalancedBus(id = "LV_MAIN", nominal_kv = 0.4,  bus_type = :pq),
            BPF.BalancedBus(id = "LV_BUS2", nominal_kv = 0.4,  bus_type = :pq),
            BPF.BalancedBus(id = "LOAD_END", nominal_kv = 0.4, bus_type = :pq),
        ],
        generators = [
            BPF.BalancedGenerator(id = "G_INFEED", bus = "GRID_11", v_setpoint_pu = 1.0),
        ],
        loads = [
            BPF.BalancedLoad(id = "L_PUMP", bus = "LOAD_END", p_mw = 0.120, q_mvar = 0.045),
        ],
        branches = [
            BPF.transformer_branch_from_si(id = "T1", from_bus = "GRID_11", to_bus = "LV_MAIN", base_mva = 1.0, rating_mva = 0.63, uk_ratio = 0.04, loss_kw = 6.5),
            BPF.BalancedBranch(id = "BRK1", from_bus = "LV_MAIN", to_bus = "LV_BUS2", kind = :breaker, r_pu = 0.0, x_pu = 0.0, rating_a = 400.0),
            BPF.cable_branch_from_si(id = "CAB1", from_bus = "LV_BUS2", to_bus = "LOAD_END", nominal_kv = 0.4, base_mva = 1.0, length_km = 0.15, r_ohm_km = 0.16, x_ohm_km = 0.08, circuits = 1, ampacity_a = 300.0),
        ],
    )
    @test isempty(BPF.validate_balanced_case(si_case))

    # 2. Validation diagnostics (negative controls)
    no_slack = BPF.BalancedPowerFlowCase(
        revision = "bad-noslack",
        buses = [
            BPF.BalancedBus(id = "B1", nominal_kv = 11.0, bus_type = :pq),
            BPF.BalancedBus(id = "B2", nominal_kv = 11.0, bus_type = :pq),
        ],
        branches = [BPF.BalancedBranch(id = "L1", from_bus = "B1", to_bus = "B2", r_pu = 0.01, x_pu = 0.05)],
    )
    @test any(d -> d.code === :unsupplied_bus, BPF.validate_balanced_case(no_slack))
    @test BPF.run_balanced_power_flow(no_slack).status === :unsupplied

    dup_slack = BPF.BalancedPowerFlowCase(
        revision = "bad-dupslack",
        buses = [
            BPF.BalancedBus(id = "B1", nominal_kv = 11.0, bus_type = :slack),
            BPF.BalancedBus(id = "B2", nominal_kv = 11.0, bus_type = :slack),
        ],
        branches = [BPF.BalancedBranch(id = "L1", from_bus = "B1", to_bus = "B2", r_pu = 0.01, x_pu = 0.05)],
    )
    @test any(d -> d.code === :multiple_slacks, BPF.validate_balanced_case(dup_slack))

    brk_loop = BPF.BalancedPowerFlowCase(
        revision = "bad-brkloop",
        buses = [
            BPF.BalancedBus(id = "B1", nominal_kv = 11.0, bus_type = :slack),
            BPF.BalancedBus(id = "B2", nominal_kv = 11.0, bus_type = :pq),
        ],
        branches = [
            BPF.BalancedBranch(id = "BR1", from_bus = "B1", to_bus = "B2", kind = :breaker),
            BPF.BalancedBranch(id = "BR2", from_bus = "B1", to_bus = "B2", kind = :breaker),
        ],
    )
    @test any(d -> d.code === :zero_impedance_loop, BPF.validate_balanced_case(brk_loop))

    bad_zip = BPF.BalancedPowerFlowCase(
        revision = "bad-zip",
        buses = [BPF.BalancedBus(id = "B1", nominal_kv = 11.0, bus_type = :slack)],
        loads = [BPF.BalancedLoad(id = "LD1", bus = "B1", p_mw = 1.0, zip_z_p = 0.5, zip_i_p = 0.5, zip_p_p = 0.5)],
    )
    @test any(d -> d.code === :invalid_zip_shares, BPF.validate_balanced_case(bad_zip))

    # 3. Open-core vs activated backend boundary
    if !AIMORA.solver_available()
        res = BPF.run_balanced_power_flow(si_case)
        @test res isa AIMORA.SolverUnavailableResult
        @test res.required_capability === :balanced_power_flow
        @test res.mode === :open_core
    else
        res = BPF.run_balanced_power_flow(si_case)
        @test res.status === :converged
        @test res.representation === :StaticPhasor
        @test res.fidelity === :BalancedPositiveSequenceAC
        @test BPF.intact(res)
        @test BPF.current_result(si_case, res)
        @test res.max_mismatch_pu <= 1.0e-10
        @test abs(res.p_balance_residual_mw) <= 1.0e-9
        @test abs(res.q_balance_residual_mvar) <= 1.0e-9
        # Ideal breaker equality: LV_MAIN == LV_BUS2 and exact current match with cable
        @test res.buses[2].voltage_pu ≈ res.buses[3].voltage_pu atol = 1.0e-14
        @test res.buses[2].angle_rad ≈ res.buses[3].angle_rad atol = 1.0e-14
        @test res.branches[2].i_from_a ≈ res.branches[3].i_from_a rtol = 1.0e-11
        @test abs(res.branches[2].p_loss_mw) <= 1.0e-12
    end
end
