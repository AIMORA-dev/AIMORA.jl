using Test
using AIMORA

@testset "Unit Commitment, Economic Dispatch & Feeder Reconfiguration contract" begin
    UCR = AIMORA.UnitCommitmentReconfigStudy

    # 1. Typed input validation
    @test_throws ArgumentError UCR.ThermalUnitSpec(""; p_max_mw = 100.0, c1_per_mw = 20.0)
    @test_throws ArgumentError UCR.ThermalUnitSpec("G1"; p_min_mw = 50.0, p_max_mw = 40.0, c1_per_mw = 20.0)
    @test_throws ArgumentError UCR.StorageUnitSpec("B1"; p_charge_max_mw = 10.0, p_discharge_max_mw = 10.0, e_max_mwh = 20.0, e_init_mwh = 25.0)
    @test_throws ArgumentError UCR.FeederBusSpec(""; p_load_kw = 10.0)

    # 2. Construct valid UC & Feeder cases
    u1 = UCR.ThermalUnitSpec("G1"; p_min_mw = 20.0, p_max_mw = 100.0, c0_fixed = 100.0, c1_per_mw = 20.0, c2_per_mw2 = 0.05, startup_cost = 150.0, min_up_hours = 2, min_down_hours = 1, initial_on = true, initial_hours_in_state = 2, initial_p_mw = 60.0)
    u2 = UCR.ThermalUnitSpec("G2"; p_min_mw = 10.0, p_max_mw = 80.0, c0_fixed = 80.0, c1_per_mw = 32.0, c2_per_mw2 = 0.08, startup_cost = 90.0, min_up_hours = 1, min_down_hours = 1, initial_on = false, initial_hours_in_state = 2)
    bess = UCR.StorageUnitSpec("BESS1"; p_charge_max_mw = 20.0, p_discharge_max_mw = 20.0, e_min_mwh = 4.0, e_max_mwh = 40.0, e_init_mwh = 20.0, e_final_min_mwh = 20.0, eta_charge = 0.95, eta_discharge = 0.95)
    uc_case = UCR.UnitCommitmentCase(; name = "test_uc", demand_mw = [70.0, 120.0, 130.0, 75.0], spinning_reserve_mw = [10.0, 15.0, 15.0, 10.0], carbon_price_per_t = 30.0, thermal_units = [u1, u2], storage_units = [bess])

    f_buses = [
        UCR.FeederBusSpec("S1"; is_source = true, v_source_pu = 1.0),
        UCR.FeederBusSpec("B2"; p_load_kw = 200.0, q_load_kvar = 80.0),
        UCR.FeederBusSpec("B3"; p_load_kw = 300.0, q_load_kvar = 120.0, priority_weight = 3.0),
        UCR.FeederBusSpec("B4"; p_load_kw = 150.0, q_load_kvar = 60.0),
    ]
    f_branches = [
        UCR.FeederSwitchBranchSpec("L12", "S1", "B2"; r_ohm = 0.25, x_ohm = 0.15, i_max_a = 300.0, initially_closed = true),
        UCR.FeederSwitchBranchSpec("L23", "B2", "B3"; r_ohm = 0.40, x_ohm = 0.25, i_max_a = 300.0, initially_closed = true),
        UCR.FeederSwitchBranchSpec("L14", "S1", "B4"; r_ohm = 0.20, x_ohm = 0.12, i_max_a = 300.0, initially_closed = true),
        UCR.FeederSwitchBranchSpec("T34", "B3", "B4"; r_ohm = 0.15, x_ohm = 0.10, i_max_a = 300.0, initially_closed = false),
    ]
    f_case = UCR.FeederReconfigCase(; name = "test_feeder", v_base_kv = 12.66, buses = f_buses, branches = f_branches)
    r_case = UCR.ServiceRestorationCase(; name = "test_restore", feeder = f_case, faulted_branch_id = "L23")

    if AIMORA.active_solver_backend() === nothing
        @test UCR.run_unit_commitment(uc_case) isa AIMORA.SolverUnavailableResult
        @test UCR.run_economic_dispatch(uc_case, trues(2, 4)) isa AIMORA.SolverUnavailableResult
        @test UCR.run_feeder_reconfiguration(f_case) isa AIMORA.SolverUnavailableResult
        @test UCR.run_service_restoration(r_case) isa AIMORA.SolverUnavailableResult
    else
        res_uc = UCR.run_unit_commitment(uc_case)
        @test res_uc.converged
        @test res_uc.dual_lower_bound <= res_uc.total_cost + 1e-5
        @test res_uc.max_power_balance_err_mw < 1e-4
        @test all(m -> m >= -1e-5, res_uc.reserve_margin_mw)

        res_ed = UCR.run_economic_dispatch(uc_case, trues(2, 4))
        @test res_ed.converged
        @test res_ed.max_power_balance_err_mw < 1e-4

        res_rc = UCR.run_feeder_reconfiguration(f_case)
        @test res_rc.converged
        @test res_rc.radial
        @test res_rc.optimized_loss_kw < res_rc.base_loss_kw

        res_sr = UCR.run_service_restoration(r_case)
        @test res_sr.converged
        @test res_sr.radial
        @test res_sr.status == :fully_restored
        @test "T34" in res_sr.closed_tie_switches
    end
end
