using Test
using AIMORA

@testset "Substation Grounding (IEEE 80-2013) & Multi-Year Planning contract" begin
    GP = AIMORA.GroundingPlanningStudy
    IEC = AIMORA.IECShortCircuitStudy

    @test_throws ArgumentError GP.GroundingGridCase(; lx_m = -10.0, ly_m = 50.0, spacing_d_m = 5.0, rho_soil_ohm_m = 100.0, fault_current_ka = 10.0)
    @test_throws ArgumentError GP.GroundingGridCase(; lx_m = 50.0, ly_m = 50.0, spacing_d_m = 5.0, rho_soil_ohm_m = 100.0, fault_current_ka = 10.0, body_weight_kg = 60)

    g_case = GP.GroundingGridCase(;
        name = "sub_70x70", lx_m = 70.0, ly_m = 70.0, spacing_d_m = 7.0, burial_depth_h_m = 0.5,
        conductor_area_mm2 = 120.0, n_ground_rods = 20, rod_length_m = 3.0,
        rho_soil_ohm_m = 100.0, rho_surface_ohm_m = 2500.0, surface_thickness_m = 0.10,
        fault_current_ka = 12.0, split_factor = 0.60, x_over_r = 15.0, fault_duration_s = 0.50,
    )

    p_buses = [
        GP.PlacementBusSpec("S1"; is_source = true),
        GP.PlacementBusSpec("B2"; p_load_kw = 600.0, q_load_kvar = 450.0),
        GP.PlacementBusSpec("B3"; p_load_kw = 800.0, q_load_kvar = 600.0),
    ]
    p_brs = [
        GP.PlacementBranchSpec("L12", "S1", "B2"; r_ohm = 0.6, x_ohm = 0.4, i_max_a = 300.0),
        GP.PlacementBranchSpec("L23", "B2", "B3"; r_ohm = 0.8, x_ohm = 0.5, i_max_a = 300.0),
    ]
    cat = [GP.CapacitorDEROption("CAP600"; kind = :capacitor, q_inject_kvar = 600.0, capex_usd = 12_000.0)]
    p_case = GP.CapacitorDERPlacementCase(; name = "test_cap", buses = p_buses, branches = p_brs, catalogue = cat, max_installations = 2, v_min_pu = 0.94)

    e_case = GP.ExpansionPlanningCase(;
        name = "test_exp", horizon_years = 4, annual_load_growth_rate = 0.08, reserve_margin_req_pct = 15.0,
        buses = [GP.ExpansionBusSpec("B1"; base_peak_load_mw = 40.0, existing_gen_cap_mw = 120.0, is_slack = true),
                 GP.ExpansionBusSpec("B2"; base_peak_load_mw = 60.0, existing_gen_cap_mw = 0.0)],
        branches = [GP.ExpansionBranchSpec("L1", "B1", "B2"; x_pu = 0.1, f_max_mw = 65.0)],
        candidates = [
            GP.ExpansionCandidateProject("LINE_NEW"; kind = :line, from_bus = "B1", to_bus = "B2", x_pu = 0.1, added_f_max_mw = 65.0, capex_musd = 15.0, annual_om_musd = 0.5),
            GP.ExpansionCandidateProject("GEN_NEW"; kind = :generation, from_bus = "B2", added_gen_cap_mw = 40.0, capex_musd = 25.0, annual_om_musd = 1.0),
        ],
    )

    if AIMORA.active_solver_backend() === nothing
        @test GP.run_substation_grounding(g_case) isa AIMORA.SolverUnavailableResult
        @test GP.run_capacitor_der_placement(p_case) isa AIMORA.SolverUnavailableResult
        @test GP.run_expansion_planning(e_case) isa AIMORA.SolverUnavailableResult
    else
        rg = GP.run_substation_grounding(g_case)
        @test rg.converged
        @test rg.overall_safe
        @test rg.e_mesh_v <= rg.e_touch_tolerable_v

        # Bare-soil invariance & safety verdict flip (100 ohm-m, 70 kg, 0.5 s => Et_tol = 255.34 V regardless of rho_surface)
        g_bare_100 = GP.GroundingGridCase(;
            name = "bare_100", lx_m = 40.0, ly_m = 40.0, spacing_d_m = 8.0, burial_depth_h_m = 0.5,
            conductor_area_mm2 = 120.0, rho_soil_ohm_m = 100.0,
            surface_thickness_m = 0.0, rho_surface_ohm_m = 100.0,
            fault_current_ka = 3.0, split_factor = 0.60, x_over_r = 15.0, fault_duration_s = 0.50, body_weight_kg = 70,
        )
        g_bare_2500 = GP.GroundingGridCase(;
            name = "bare_2500", lx_m = 40.0, ly_m = 40.0, spacing_d_m = 8.0, burial_depth_h_m = 0.5,
            conductor_area_mm2 = 120.0, rho_soil_ohm_m = 100.0,
            surface_thickness_m = 0.0, rho_surface_ohm_m = 2500.0,
            fault_current_ka = 3.0, split_factor = 0.60, x_over_r = 15.0, fault_duration_s = 0.50, body_weight_kg = 70,
        )
        rb1 = GP.run_substation_grounding(g_bare_100)
        rb2 = GP.run_substation_grounding(g_bare_2500)
        @test abs(rb1.e_touch_tolerable_v - 255.3362571199) < 1e-4
        @test abs(rb1.e_touch_tolerable_v - rb2.e_touch_tolerable_v) < 1e-12
        @test abs(rb1.e_step_tolerable_v - rb2.e_step_tolerable_v) < 1e-12
        @test rb1.surface_derating_cs == 1.0 && rb2.surface_derating_cs == 1.0
        @test 255.34 < rb1.e_mesh_v < 1054.65
        @test !rb1.overall_safe && !rb2.overall_safe && rb1.status == :unsafe && rb2.status == :unsafe
        @test rb2.diagnostics["bare_soil"] == true && rb2.diagnostics["effective_contact_rho_ohm_m"] == 100.0

        rp = GP.run_capacitor_der_placement(p_case)
        @test rp.converged
        @test rp.optimized_loss_kw < rp.base_loss_kw
        @test rp.optimized_v_min_pu > rp.base_v_min_pu

        re = GP.run_expansion_planning(e_case)
        @test re.converged
        @test re.status == :optimal
        @test all(y -> y.feasible, re.yearly)
    end
end
