@testset "ANSI/IEEE C37.010 / C37.5 / C37.13 short-circuit & breaker duty contract" begin
    FD = AIMORA.FaultDuty
    ANSI = AIMORA.ANSIShortCircuitStudy

    # Exact contact-parting times (60 Hz)
    @test isapprox(ANSI.ansi_contact_parting_time_s(2, 60.0), 1.5 / 60.0; rtol = 1e-14)
    @test isapprox(ANSI.ansi_contact_parting_time_s(3, 60.0), 2.0 / 60.0; rtol = 1e-14)
    @test isapprox(ANSI.ansi_contact_parting_time_s(5, 60.0), 3.0 / 60.0; rtol = 1e-14)
    @test isapprox(ANSI.ansi_contact_parting_time_s(8, 60.0), 4.0 / 60.0; rtol = 1e-14)

    # Exact IEEE C37.010 X/R <= 17 unity MF threshold for remote faults
    mf_15 = ANSI.ansi_interrupting_mf(15.0, 3.0 / 60.0, 1.0; frequency_hz = 60.0, rating_basis = :c37_010_sym)
    mf_40 = ANSI.ansi_interrupting_mf(40.0, 3.0 / 60.0, 1.0; frequency_hz = 60.0, rating_basis = :c37_010_sym)
    mf_40_loc = ANSI.ansi_interrupting_mf(40.0, 3.0 / 60.0, 0.0; frequency_hz = 60.0, rating_basis = :c37_010_sym)
    @test mf_15.mf_effective == 1.0
    @test mf_40.mf_effective > 1.05
    @test mf_40.mf_effective > mf_40_loc.mf_effective

    # LV C37.13 MF: unity at X/R <= 6.6, > 1 above
    @test ANSI.ansi_lv_mf(6.0; lv_test_xr = 6.6) == 1.0
    @test ANSI.ansi_lv_mf(20.0; lv_test_xr = 6.6) > 1.15

    # IEEE C37.010 Table 1 motor multipliers
    @test ANSI.ansi_machine_reactance_multiplier(:induction_large, :momentary) == 1.0
    @test ANSI.ansi_machine_reactance_multiplier(:induction_large, :interrupting) == 1.5
    @test ANSI.ansi_machine_reactance_multiplier(:induction_medium, :interrupting) == 3.0
    @test isinf(ANSI.ansi_machine_reactance_multiplier(:induction_small, :interrupting))

    case = ANSI.ANSIShortCircuitCase(
        name = "unit_ansi_c37",
        frequency_hz = 60.0,
        base_mva = 100.0,
        buses = [
            ANSI.ANSIBusSpec("HV_138", 138.0),
            ANSI.ANSIBusSpec("MV_13p8", 13.8),
        ],
        utilities = [
            ANSI.ANSIUtilitySpec("UTIL", "HV_138"; mva_3ph = 2000.0, x_over_r = 25.0),
        ],
        transformers = [
            ANSI.ANSITransformerSpec("T1", "HV_138", "MV_13p8"; mva = 30.0, z_pct = 8.0, x_over_r = 20.0, vector_group = :Dyn),
        ],
        motors = [
            ANSI.ANSIMotorSpec("M_LARGE", "MV_13p8"; mva = 5.0, kv = 13.8, x_pp_pu = 0.167, x_over_r = 20.0, motor_class = :induction_large),
            ANSI.ANSIMotorSpec("M_SMALL", "MV_13p8"; mva = 2.0, kv = 13.8, x_pp_pu = 0.167, x_over_r = 8.0, motor_class = :induction_small),
        ],
        breaker_ratings = [
            ANSI.ANSIBreakerRatingSpec(
                "CB_MV", "MV_13p8";
                rating_basis = :c37_010_sym, breaker_cycles = 5,
                interrupting_rated_ka = 25.0, momentary_asym_rms_rated_ka = 40.0, closing_latching_peak_rated_ka = 65.0,
            ),
        ],
    )
    settings = ANSI.ANSIShortCircuitSettings(
        impedance_method = :e_over_x,
        rating_basis = :c37_010_sym,
        breaker_cycles = 5,
        fault_types = [:three_phase, :slg],
    )
    @test ANSI.validate_ansi_short_circuit_case(case, settings)
    @test ANSI.ansi_short_circuit_signature(case, settings) == ANSI.ansi_short_circuit_signature(case, settings)
    @test_throws ArgumentError ANSI.ANSIBreakerRatingSpec("BAD", "MV_13p8"; breaker_cycles = 4)

    res = ANSI.run_ansi_short_circuit(case, settings)
    if AIMORA.solver_available()
        @test res isa FD.FaultDutyResult
        @test FD.validate_fault_duty_result(res)
        @test res.standard.method_family == :ansi_c37
        @test res.status == :converged
        @test res.all_ratings_passed
        det = ANSI.ansi_bus_duty_detail(res, "MV_13p8"; fault_type = :three_phase)
        @test det.i_mom_sym_ka > det.i_int_sym_ka > det.i_30cyc_sym_ka > 0.0
        @test det.i_closing_latching_peak_ka > det.i_mom_asym_rms_ka > det.i_mom_sym_ka
    else
        @test res isa AIMORA.SolverUnavailableResult
        @test res.operation == :run_ansi_short_circuit
        @test res.required_capability == :short_circuit_ansi
        @test res.mode == :open_core
    end
end
