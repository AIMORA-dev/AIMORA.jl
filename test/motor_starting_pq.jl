using Test
using AIMORA

@testset "Motor Starting, Switchgear Duty & Power Quality contract" begin
    MSPQ = AIMORA.MotorStartingPowerQualityStudy
    IEC = AIMORA.IECShortCircuitStudy

    # 1. Input validation
    @test_throws ArgumentError MSPQ.InductionMotorSpec(""; rated_mva = 1.0)
    @test_throws ArgumentError MSPQ.SwitchgearRatingSpec("", "B1"; rated_voltage_kv = 11.0, i_sc_rated_ka = 25.0)
    @test_throws ArgumentError MSPQ.MotorStartingCase(; motor = MSPQ.InductionMotorSpec("M1"; rated_mva = 1.0), starter_method = :invalid)

    # 2. Construct valid cases
    m = MSPQ.InductionMotorSpec("M1"; rated_mva = 2.0, rated_kv = 4.16, r_s_pu = 0.015, x_s_pu = 0.08, x_m_pu = 3.2, r_r1_pu = 0.018, x_r1_pu = 0.08, h_inertia_s = 1.0, load_t0_pu = 0.10, load_t2_pu = 0.70, safe_stall_time_s = 12.0)
    mc = MSPQ.MotorStartingCase(; name = "m1_dol", motor = m, x_th_pu = 0.05, starter_method = :direct_online, t_end_s = 6.0)

    # Simple 3-phase 60 Hz waveform (0.2 s at 3840 Hz)
    fs = 3840.0; fn = 60.0; n = 768
    t = [(k - 1) / fs for k in 1:n]
    va = [sqrt(2.0) * sin(2 * pi * fn * ti) for ti in t]
    vb = [sqrt(2.0) * sin(2 * pi * fn * ti - 2 * pi / 3) for ti in t]
    vc = [sqrt(2.0) * sin(2 * pi * fn * ti + 2 * pi / 3) for ti in t]
    pqc = MSPQ.PowerQualityWaveformCase(; name = "clean_pq", fs_hz = fs, f_nom_hz = fn, va = va, vb = vb, vc = vc)

    if AIMORA.active_solver_backend() === nothing
        @test MSPQ.run_motor_starting(mc) isa AIMORA.SolverUnavailableResult
        @test MSPQ.run_power_quality_analysis(pqc) isa AIMORA.SolverUnavailableResult
    else
        rm = MSPQ.run_motor_starting(mc)
        @test rm.converged
        @test rm.accelerated
        @test rm.status == :accelerated
        @test rm.min_bus_voltage_pu > 0.70

        # Coupled live IEC 60909 -> Switchgear Duty Audit
        sc_case = IEC.IECShortCircuitCase(;
            name = "swg_test",
            frequency_hz = 50.0,
            buses = [IEC.IECBusSpec("B1", 11.0)],
            external_grids = [IEC.IECExternalGridSpec("GRID", "B1"; sk_max_mva = 300.0, sk_min_mva = 200.0, r_over_x = 0.1)],
        )
        fd = IEC.run_iec_short_circuit(sc_case)
        swg_case = MSPQ.SwitchgearDutyCase(;
            name = "swg_audit",
            fault_duty = fd,
            devices = [MSPQ.SwitchgearRatingSpec("CB1", "B1"; rated_voltage_kv = 11.0, i_sc_rated_ka = 25.0)],
        )
        rs = MSPQ.run_switchgear_duty_audit(swg_case)
        @test rs.converged
        @test rs.all_pass
        @test rs.upstream_fault_signature == fd.input_signature

        rpq = MSPQ.run_power_quality_analysis(pqc)
        @test rpq.converged
        @test isempty(rpq.events)
        @test rpq.vuf_neg_seq_pct < 1e-6
        @test rpq.unbalance_en50160_pass
    end
end
