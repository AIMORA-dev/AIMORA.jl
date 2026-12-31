using Test
using AIMORA

const PC = AIMORA.ProtectionCoordinationStudy
const FD = AIMORA.FaultDuty

@testset "Static protection coordination (TCC, CTI, thermal damage, FaultDuty coupling) contract" begin
    r1 = PC.OvercurrentRelaySpec(
        id = "R_FDR", bus_id = "B2", curve_family = :iec_standard_inverse,
        pickup_ka = 0.4, tms = 0.15, i_inst_ka = 8.0, t_inst_s = 0.02, breaker_time_s = 0.05,
        ct_spec = PC.CTSaturationSpec(ct_ratio = 400.0 / 5.0, r_ct_ohm = 0.25, z_burden_ohm = 0.5, v_knee_v = 400.0),
    )
    r2 = PC.OvercurrentRelaySpec(
        id = "R_INC", bus_id = "B2", curve_family = :iec_standard_inverse,
        pickup_ka = 0.6, tms = 0.35, breaker_time_s = 0.06,
    )
    f1 = PC.FuseSpec(
        id = "F_LAT", bus_id = "B2",
        currents_ka = [0.2, 0.5, 1.0, 2.0, 5.0],
        min_melt_s = [40.0, 3.0, 0.5, 0.09, 0.012],
        total_clear_s = [65.0, 5.0, 0.85, 0.16, 0.025],
    )
    rec = PC.RecloserSpec(
        id = "REC1", bus_id = "B2", pickup_ka = 0.3,
        fast_curve_family = :ieee_moderately_inverse, fast_tms = 0.05,
        delayed_curve_family = :ieee_very_inverse, delayed_tms = 0.35,
    )
    mccb = PC.MCCBSpec(
        id = "CB_LV", bus_id = "B3", frame_ka = 0.8,
        long_time_pickup_ka = 0.6, long_time_delay_6x_s = 8.0,
        short_time_pickup_ka = 3.0, short_time_delay_s = 0.1,
        inst_pickup_ka = 8.0,
    )
    env_b2 = PC.FaultEnvelopeInput(bus_id = "B2", i_min_ka = 1.5, i_max_ka = 6.0, x_over_r = 12.0)
    env_b3 = PC.FaultEnvelopeInput(bus_id = "B3", i_min_ka = 3.5, i_max_ka = 12.0, x_over_r = 4.0)
    pair = PC.CoordinationPairSpec(primary_id = "R_FDR", backup_id = "R_INC", fault_bus_id = "B2", cti_s = 0.25)
    xfmr_dmg = PC.TransformerDamageSpec(
        id = "T1", bus_id = "B2", protecting_device_id = "R_INC",
        rated_mva = 10.0, rated_kv_ll = 20.0, z_pu = 0.08, category = 2,
    )
    cbl_dmg = PC.CableDamageSpec(
        id = "CBL1", bus_id = "B2", protecting_device_id = "R_FDR",
        area_mm2 = 185.0, material = :copper_xlpe,
    )
    case = PC.ProtectionCoordinationCase(
        name = "unit_test_substation",
        devices = [r1, r2, f1, rec, mccb],
        fault_envelopes = [env_b2, env_b3],
        pairs = [pair],
        damage_specs = [xfmr_dmg, cbl_dmg],
    )
    @test !isempty(PC.protection_coordination_signature(case))
    @test_throws ArgumentError PC.CoordinationPairSpec(primary_id = "R_FDR", backup_id = "R_FDR", fault_bus_id = "B2")
    @test_throws ArgumentError PC.FuseSpec(id = "BAD", bus_id = "B2", currents_ka = [1.0, 2.0], min_melt_s = [1.0, 2.0], total_clear_s = [2.0, 3.0])

    res = PC.run_protection_coordination(case)
    if AIMORA.active_solver_backend() === nothing
        @test res isa AIMORA.SolverUnavailableResult
        @test res.required_capability == :protection_coordination
        tms_res = PC.solve_coordinated_tms(r1, r2, env_b2; cti_s = 0.25)
        @test tms_res isa AIMORA.SolverUnavailableResult
    else
        @test res isa PC.ProtectionClearingResult
        @test PC.validate_protection_clearing_result(res)
        @test res.standard.method_family == :protection_coordination
        @test res.standard.conformance_claim == :analytical_implementation
        @test length(res.pair_checks) == 1
        @test length(res.damage_checks) == 2
        rec_b2 = PC.clearing_time_for_bus(res, "B2"; device_id = "R_FDR", regime = :max_fault)
        @test rec_b2.clear_time_s > 0.0
        tms_opt = PC.solve_coordinated_tms(r1, r2, env_b2; cti_s = 0.25)
        @test tms_opt.tms > 0.0 && isfinite(tms_opt.tms)
    end
end
