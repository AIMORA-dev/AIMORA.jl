@testset "IEC 60909-0:2016 short-circuit and FaultDutyResult public contract" begin
    FD = AIMORA.FaultDuty
    IEC = AIMORA.IECShortCircuitStudy

    # Exact IEC 60909-0:2016 Table 1 voltage factor checks
    @test IEC.iec_voltage_factor(0.4, :max_fault; lv_tolerance = :lv_10pct) == 1.10
    @test IEC.iec_voltage_factor(0.4, :max_fault; lv_tolerance = :lv_6pct) == 1.05
    @test IEC.iec_voltage_factor(0.4, :min_fault) == 0.95
    @test IEC.iec_voltage_factor(11.0, :max_fault) == 1.10
    @test IEC.iec_voltage_factor(11.0, :min_fault) == 1.00
    @test IEC.iec_voltage_factor(110.0, :max_fault) == 1.10
    @test IEC.iec_voltage_factor(110.0, :min_fault) == 1.00

    # Exact correction factors K_T, K_G, K_S, kappa
    @test isapprox(IEC.iec_transformer_kt(0.10, 1.10), 0.95 * 1.10 / 1.06; rtol = 1e-14)
    sin_phi = sqrt(1.0 - 0.85^2)
    @test isapprox(IEC.iec_generator_kg(10.5, 10.5, 0.15, 0.85, 1.10), 1.10 / (1.0 + 0.15 * sin_phi); rtol = 1e-14)
    @test isapprox(IEC.iec_kappa(0.0), 2.0; rtol = 1e-14)
    @test isapprox(IEC.iec_kappa(0.1), 1.02 + 0.98 * exp(-0.3); rtol = 1e-14)

    # Canonical 2-bus radial feeder + transformer case
    case = IEC.IECShortCircuitCase(
        name = "unit_radial_iec60909",
        frequency_hz = 50.0,
        base_mva = 100.0,
        buses = [
            IEC.IECBusSpec("HV", 110.0),
            IEC.IECBusSpec("MV", 20.0),
        ],
        external_grids = [
            IEC.IECExternalGridSpec("GRID", "HV"; sk_max_mva = 1000.0, sk_min_mva = 800.0, r_over_x = 0.1),
        ],
        transformers_2w = [
            IEC.IECTransformer2WSpec(
                "T1", "HV", "MV";
                sn_mva = 40.0, uhv_kv = 110.0, ulv_kv = 20.0,
                ukr_pct = 12.0, urr_pct = 0.5, vector_group = :YNd,
            ),
        ],
        equipment_ratings = [
            IEC.IECEquipmentRatingSpec("CB_MV", "MV"; ik_double_prime_rated_ka = 16.0, ip_rated_ka = 40.0),
        ],
    )
    settings = IEC.IECShortCircuitSettings(
        regime = :max_fault,
        fault_types = [:three_phase, :slg],
        fault_buses = ["HV", "MV"],
    )

    @test IEC.validate_iec_short_circuit_case(case, settings)
    sig1 = IEC.iec_short_circuit_signature(case, settings)
    sig2 = IEC.iec_short_circuit_signature(case, settings)
    @test sig1 == sig2
    @test length(sig1) == 64

    # Input validation negative controls
    @test_throws ArgumentError IEC.IECBusSpec("", 11.0)
    @test_throws ArgumentError IEC.IECBusSpec("B1", -11.0)
    @test_throws ArgumentError IEC.IECTransformer2WSpec(
        "Tbad", "HV", "MV"; sn_mva = 10.0, uhv_kv = 110.0, ulv_kv = 20.0, ukr_pct = 5.0, urr_pct = 6.0,
    )
    @test_throws ArgumentError IEC.validate_iec_short_circuit_case(
        IEC.IECShortCircuitCase(buses = [IEC.IECBusSpec("B1", 11.0)]),
    )

    res = IEC.run_iec_short_circuit(case, settings)
    if AIMORA.solver_available()
        @test res isa FD.FaultDutyResult
        @test FD.validate_fault_duty_result(res)
        @test res.standard.standard_id == IEC.IEC_60909_STANDARD_ID
        @test res.standard.method_family == :iec_60909
        @test res.status == :converged
        @test res.all_ratings_passed
        @test length(res.bus_duties) == 4

        d_hv_3ph = FD.fault_duty_for_bus(res, "HV"; fault_type = :three_phase)
        d_mv_3ph = FD.fault_duty_for_bus(res, "MV"; fault_type = :three_phase)
        d_mv_slg = FD.fault_duty_for_bus(res, "MV"; fault_type = :slg)
        # External grid at HV: Ik'' = Sk'' / (sqrt(3) * Un) = 1000 / (sqrt(3) * 110) = 5.2486388 kA
        @test isapprox(d_hv_3ph.ik_double_prime_ka, 1000.0 / (sqrt(3.0) * 110.0); rtol = 1e-10)
        @test d_mv_3ph.ik_double_prime_ka > 5.0
        # LV side of YNd transformer is delta (ungrounded zero-sequence open) => SLG fault current = 0!
        @test d_mv_slg.ik_double_prime_ka < 1e-9

        # Min/max envelope helper check
        res_min = IEC.run_iec_short_circuit(
            case,
            IEC.IECShortCircuitSettings(regime = :min_fault, fault_types = [:three_phase], fault_buses = ["HV", "MV"]),
        )
        env = FD.min_max_fault_envelope(res, res_min, "MV"; fault_type = :three_phase)
        @test env.max_ik_double_prime_ka > env.min_ik_double_prime_ka > 0.0
    else
        @test res isa AIMORA.SolverUnavailableResult
        @test res.operation == :run_iec_short_circuit
        @test res.required_capability == :short_circuit_iec
        @test res.mode == :open_core
    end
end
