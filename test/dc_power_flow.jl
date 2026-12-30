@testset "REQ-PF-DC-001 public contracts and open-core / backend behavior" begin
    DCPF = AIMORA.DCPowerFlowStudy

    # 1. AC Linearized ("DC") 3-bus case with tap and phase shifter
    ac_case = DCPF.ACLinearizedPowerFlowCase(
        revision = "test-ac-dc-pf-v1",
        base_mva = 100.0,
        frequency_hz = 60.0,
        buses = [
            DCPF.ACLinearizedBus(id = "B1", nominal_kv = 230.0, bus_type = :slack, p_gen_mw = 0.0, p_load_mw = 0.0),
            DCPF.ACLinearizedBus(id = "B2", nominal_kv = 230.0, bus_type = :pv, p_gen_mw = 50.0, p_load_mw = 20.0),
            DCPF.ACLinearizedBus(id = "B3", nominal_kv = 230.0, bus_type = :pq, p_gen_mw = 0.0, p_load_mw = 100.0),
        ],
        branches = [
            DCPF.ACLinearizedBranch(id = "L12", from_bus = "B1", to_bus = "B2", x_pu = 0.10, rating_mw = 120.0),
            DCPF.ACLinearizedBranch(id = "L23", from_bus = "B2", to_bus = "B3", x_pu = 0.20, tap_ratio = 1.05, phase_shift_deg = 2.0, rating_mw = 80.0),
            DCPF.ACLinearizedBranch(id = "L13", from_bus = "B1", to_bus = "B3", x_pu = 0.25, rating_mw = 90.0),
        ],
    )
    @test isempty(DCPF.validate_ac_linearized_case(ac_case))

    # 2. Physical DC 2-bus case (closed-form analytic benchmark)
    dc_case = DCPF.PhysicalDCNetworkCase(
        revision = "test-phys-dc-pf-v1",
        buses = [
            DCPF.PhysicalDCBus(id = "DC1", nominal_v = 400.0, bus_type = :slack, v_spec_v = 400.0),
            DCPF.PhysicalDCBus(id = "DC2", nominal_v = 400.0, bus_type = :power, p_load_w = 10_000.0),
        ],
        branches = [
            DCPF.PhysicalDCBranch(id = "C12", from_bus = "DC1", to_bus = "DC2", r_ohm = 0.5, kind = :cable, ampacity_a = 40.0),
        ],
    )
    @test isempty(DCPF.validate_physical_dc_case(dc_case))

    # 3. Strict cross-formulation separation (must NEVER conflate AC linearized and Physical DC)
    @test_throws ArgumentError DCPF.run_ac_linearized_power_flow(dc_case)
    @test_throws ArgumentError DCPF.run_physical_dc_power_flow(ac_case)

    # 4. Validation diagnostics (negative controls)
    no_slack_ac = DCPF.ACLinearizedPowerFlowCase(
        revision = "bad-ac",
        buses = [
            DCPF.ACLinearizedBus(id = "B1", nominal_kv = 110.0, bus_type = :pq, p_load_mw = 10.0),
            DCPF.ACLinearizedBus(id = "B2", nominal_kv = 110.0, bus_type = :pq, p_gen_mw = 10.0),
        ],
        branches = [DCPF.ACLinearizedBranch(id = "L12", from_bus = "B1", to_bus = "B2", x_pu = 0.1)],
    )
    @test any(d -> d.code === :missing_slack, DCPF.validate_ac_linearized_case(no_slack_ac))
    @test DCPF.run_ac_linearized_power_flow(no_slack_ac).status === :invalid_input

    dup_slack_ac = DCPF.ACLinearizedPowerFlowCase(
        revision = "bad-ac-2",
        buses = [
            DCPF.ACLinearizedBus(id = "B1", nominal_kv = 110.0, bus_type = :slack),
            DCPF.ACLinearizedBus(id = "B2", nominal_kv = 110.0, bus_type = :slack),
        ],
        branches = [DCPF.ACLinearizedBranch(id = "L12", from_bus = "B1", to_bus = "B2", x_pu = 0.1)],
    )
    @test any(d -> d.code === :multiple_slacks_in_island, DCPF.validate_ac_linearized_case(dup_slack_ac))

    zero_x_ac = DCPF.ACLinearizedPowerFlowCase(
        revision = "bad-ac-3",
        buses = [
            DCPF.ACLinearizedBus(id = "B1", nominal_kv = 110.0, bus_type = :slack),
            DCPF.ACLinearizedBus(id = "B2", nominal_kv = 110.0, bus_type = :pq),
        ],
        branches = [DCPF.ACLinearizedBranch(id = "L12", from_bus = "B1", to_bus = "B2", x_pu = 0.0)],
    )
    @test any(d -> d.code === :zero_or_nonfinite_reactance, DCPF.validate_ac_linearized_case(zero_x_ac))

    no_ref_dc = DCPF.PhysicalDCNetworkCase(
        revision = "bad-dc-1",
        buses = [
            DCPF.PhysicalDCBus(id = "D1", nominal_v = 400.0, bus_type = :power, p_load_w = 100.0),
            DCPF.PhysicalDCBus(id = "D2", nominal_v = 400.0, bus_type = :power, p_gen_w = 100.0),
        ],
        branches = [DCPF.PhysicalDCBranch(id = "C12", from_bus = "D1", to_bus = "D2", r_ohm = 0.2)],
    )
    @test any(d -> d.code === :missing_voltage_reference, DCPF.validate_physical_dc_case(no_ref_dc))
    @test DCPF.run_physical_dc_power_flow(no_ref_dc).status === :invalid_input

    bad_zip_dc = DCPF.PhysicalDCNetworkCase(
        revision = "bad-dc-2",
        buses = [
            DCPF.PhysicalDCBus(id = "D1", nominal_v = 400.0, bus_type = :slack),
            DCPF.PhysicalDCBus(id = "D2", nominal_v = 400.0, bus_type = :power, p_load_w = 100.0, zip_z = 0.5, zip_i = 0.5, zip_p = 0.5),
        ],
        branches = [DCPF.PhysicalDCBranch(id = "C12", from_bus = "D1", to_bus = "D2", r_ohm = 0.2)],
    )
    @test any(d -> d.code === :invalid_zip_shares, DCPF.validate_physical_dc_case(bad_zip_dc))

    loop_brk_dc = DCPF.PhysicalDCNetworkCase(
        revision = "bad-dc-3",
        buses = [
            DCPF.PhysicalDCBus(id = "D1", nominal_v = 400.0, bus_type = :slack),
            DCPF.PhysicalDCBus(id = "D2", nominal_v = 400.0, bus_type = :power),
        ],
        branches = [
            DCPF.PhysicalDCBranch(id = "BR1", from_bus = "D1", to_bus = "D2", r_ohm = 0.0, kind = :breaker),
            DCPF.PhysicalDCBranch(id = "BR2", from_bus = "D1", to_bus = "D2", r_ohm = 0.0, kind = :breaker),
        ],
    )
    @test any(d -> d.code === :zero_impedance_loop, DCPF.validate_physical_dc_case(loop_brk_dc))

    conflict_slack_dc = DCPF.PhysicalDCNetworkCase(
        revision = "bad-dc-4",
        buses = [
            DCPF.PhysicalDCBus(id = "D1", nominal_v = 400.0, bus_type = :slack, v_spec_v = 400.0),
            DCPF.PhysicalDCBus(id = "D2", nominal_v = 400.0, bus_type = :slack, v_spec_v = 410.0),
        ],
        branches = [
            DCPF.PhysicalDCBranch(id = "BR1", from_bus = "D1", to_bus = "D2", r_ohm = 0.0, kind = :breaker),
        ],
    )
    @test any(d -> d.code === :inconsistent_voltage_sources, DCPF.validate_physical_dc_case(conflict_slack_dc))

    # 5. Open-core vs active backend boundary
    if !AIMORA.solver_available()
        res_ac = DCPF.run_ac_linearized_power_flow(ac_case)
        @test res_ac isa AIMORA.SolverUnavailableResult
        @test res_ac.required_capability === :ac_linearized_power_flow
        @test res_ac.mode === :open_core

        res_dc = DCPF.run_physical_dc_power_flow(dc_case)
        @test res_dc isa AIMORA.SolverUnavailableResult
        @test res_dc.required_capability === :physical_dc_power_flow
        @test res_dc.mode === :open_core
    else
        res_ac = DCPF.run_ac_linearized_power_flow(ac_case)
        @test res_ac.status === :converged
        @test res_ac.representation === :StaticPhasor
        @test res_ac.fidelity === :LinearizedACApproximation
        @test res_ac.max_power_mismatch_pu <= 1.0e-12
        @test DCPF.current_result(ac_case, res_ac)

        res_dc = DCPF.run_physical_dc_power_flow(dc_case)
        @test res_dc.status === :converged
        @test res_dc.representation === :StaticDCNetwork
        @test res_dc.fidelity === :NonlinearResistiveDC
        @test abs(res_dc.energy_balance_residual_w) <= 1.0e-10
        @test DCPF.current_result(dc_case, res_dc)
        @test !DCPF.current_result(ac_case, res_dc)
        @test !DCPF.current_result(dc_case, res_ac)
    end
end
