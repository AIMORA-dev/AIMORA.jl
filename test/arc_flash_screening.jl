using Test
using AIMORA

const AF = AIMORA.ArcFlashScreeningStudy
const PC = AIMORA.ProtectionCoordinationStudy

@testset "AC and DC arc-flash screening (IEEE 1584-2018, Lee, DC Max-Power & Stokes-Oppenlander) contract" begin
    ac1 = AF.ACArcFlashBusSpec(
        bus_id = "MCC_480V", nominal_kv = 0.48, bolted_fault_ka = 22.0,
        electrode_config = :VCB, conductor_gap_mm = 32.0, working_distance_mm = 455.0,
        enclosure = AF.EnclosureGeometrySpec(enclosure_type = :box, width_mm = 508.0, height_mm = 508.0, depth_mm = 508.0),
        clearing_time_s = 0.15, method = :ieee_1584_2018,
    )
    ac_hv = AF.ACArcFlashBusSpec(
        bus_id = "HV_33KV", nominal_kv = 33.0, bolted_fault_ka = 12.0,
        electrode_config = :VOA, conductor_gap_mm = 200.0, working_distance_mm = 1200.0,
        clearing_time_s = 0.20, method = :auto,
    )
    dc1 = AF.DCArcFlashBusSpec(
        bus_id = "BESS_750V", nominal_v_dc = 750.0, bolted_fault_ka = 18.0,
        conductor_gap_mm = 25.0, working_distance_mm = 455.0,
        clearing_time_s = 0.05, method = :dc_maximum_power,
    )
    dc2 = AF.DCArcFlashBusSpec(
        bus_id = "BESS_SO", nominal_v_dc = 750.0, bolted_fault_ka = 18.0,
        conductor_gap_mm = 25.0, working_distance_mm = 455.0,
        clearing_time_s = 0.05, method = :dc_stokes_oppenlander,
    )
    case = AF.ArcFlashScreeningCase(name = "unit_arc_flash", ac_buses = [ac1, ac_hv], dc_buses = [dc1, dc2])
    @test !isempty(AF.arc_flash_signature(case))
    @test_throws ArgumentError AF.ACArcFlashBusSpec(bus_id = "BAD", nominal_kv = 0.48, bolted_fault_ka = 10.0)
    @test_throws ArgumentError AF.DCArcFlashBusSpec(bus_id = "BAD", nominal_v_dc = -100.0, bolted_fault_ka = 10.0, clearing_time_s = 0.1)

    res = AF.run_arc_flash_screening(case)
    if AIMORA.active_solver_backend() === nothing
        @test res isa AIMORA.SolverUnavailableResult
        @test res.required_capability == :arc_flash_screening
    else
        @test res isa AF.ArcFlashScreeningResult
        @test AF.validate_arc_flash_result(res)
        @test res.standard.method_family == :arc_flash
        @test res.standard.conformance_claim == :analytical_implementation
        @test occursin("NOT a statutory PPE", res.non_certification_notice)
        @test length(res.bus_results) == 4
        @test res.bus_results[1].method_used == :ieee_1584_2018
        @test res.bus_results[2].method_used == :lee_theoretical
        @test res.bus_results[3].method_used == :dc_maximum_power
        @test res.bus_results[4].method_used == :dc_stokes_oppenlander
        @test res.worst_incident_energy_cal_cm2 > 0.0
        @test res.all_clearing_resolved

        # Non-pickup / unresolved clearing: nominal clears, I_arc_min does NOT pick up
        rel_min_only = PC.OvercurrentRelaySpec(id = "R_MIN_MISS", bus_id = "MCC_MIN", curve_family = :iec_standard_inverse, pickup_ka = 17.5, tms = 0.1, breaker_time_s = 0.05)
        # Non-pickup / unresolved clearing: neither I_arc_nom nor I_arc_min picks up
        rel_both_miss = PC.OvercurrentRelaySpec(id = "R_BOTH_MISS", bus_id = "MCC_BOTH", curve_family = :iec_standard_inverse, pickup_ka = 30.0, tms = 0.1, breaker_time_s = 0.05)
        for cap_flag in (false, true)
            s_af = AF.ArcFlashScreeningSettings(apply_two_second_cap = cap_flag)
            r_min = AF.run_arc_flash_screening(AF.ArcFlashScreeningCase(ac_buses = [
                AF.ACArcFlashBusSpec(bus_id = "MCC_MIN", nominal_kv = 0.48, bolted_fault_ka = 25.0, protecting_device = rel_min_only, source_device_id = "R_MIN_MISS"),
            ]); settings = s_af)
            @test AF.validate_arc_flash_result(r_min)
            @test r_min.status == :unresolved_clearing && !r_min.converged && !r_min.all_clearing_resolved
            b_m = r_min.bus_results[1]
            @test !b_m.clearing_resolved && b_m.nominal_arc_cleared && !b_m.min_arc_cleared
            @test b_m.governing_scenario == :unresolved_clearing_min_arc
            @test b_m.advisory_energy_band == :unresolved_no_clearing
            @test !b_m.two_second_cap_applied && !isfinite(b_m.incident_energy_cal_cm2)

            r_both = AF.run_arc_flash_screening(AF.ArcFlashScreeningCase(ac_buses = [
                AF.ACArcFlashBusSpec(bus_id = "MCC_BOTH", nominal_kv = 0.48, bolted_fault_ka = 25.0, protecting_device = rel_both_miss, source_device_id = "R_BOTH_MISS"),
            ]); settings = s_af)
            @test AF.validate_arc_flash_result(r_both)
            @test r_both.status == :unresolved_clearing && !r_both.converged && !r_both.all_clearing_resolved
            b_b = r_both.bus_results[1]
            @test !b_b.clearing_resolved && !b_b.nominal_arc_cleared && !b_b.min_arc_cleared
            @test b_b.governing_scenario == :unresolved_clearing_both
            @test !b_b.two_second_cap_applied && !isfinite(b_b.incident_energy_cal_cm2)
        end
    end
end
