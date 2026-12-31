@testset "DC short-circuit (IEC 61660-1:1997 & time-domain RLC) contract" begin
    FD = AIMORA.FaultDuty
    DC = AIMORA.DCShortCircuitStudy

    # Exact IEC 61660-1 approximation boundary values
    @test DC.iec_61660_approx_current(0.0, 10.0, 6.0, 0.01, 0.003, 0.1) == 0.0
    @test isapprox(DC.iec_61660_approx_current(0.01, 10.0, 6.0, 0.01, 0.003, 0.1), 10.0; rtol = 1e-14)
    @test isapprox(DC.iec_61660_approx_current(10.0, 10.0, 6.0, 0.01, 0.003, 0.1), 6.0; rtol = 1e-12)

    # Underdamped, critically damped, overdamped RLC analytical capacitor peaks
    u_pk = DC.rlc_capacitor_peak(1000.0, 0.02, 1e-4, 0.01)
    o_pk = DC.rlc_capacitor_peak(1000.0, 1.0, 1e-4, 0.01)
    @test u_pk.regime == :underdamped && u_pk.i_peak_a > 7000.0 && u_pk.t_peak_s > 0.0
    @test o_pk.regime == :overdamped && o_pk.i_peak_a < 1000.0 && o_pk.t_peak_s > 0.0

    case = DC.DCShortCircuitCase(
        name = "unit_dc_substation",
        buses = [DC.DCBusSpec("DC_MAIN", 750.0), DC.DCBusSpec("DC_LOAD", 750.0)],
        cables = [DC.DCCableSpec("CBL1", "DC_MAIN", "DC_LOAD"; r_ohm = 0.015, l_henry = 3e-5)],
        batteries = [DC.DCBatterySpec("BAT1", "DC_MAIN"; e_nominal_v = 750.0, r_internal_ohm = 0.04, l_internal_henry = 2e-5)],
        capacitors = [DC.DCCapacitorSpec("CAP1", "DC_MAIN"; c_farad = 0.02, v_initial_v = 750.0, r_esr_ohm = 0.01, l_esl_henry = 1e-5)],
        rectifiers = [DC.DCRectifierSpec("REC1", "DC_MAIN"; v_dc_v = 750.0, r_dc_ohm = 0.08, l_dc_henry = 1e-3, i_limit_a = 4000.0)],
        motors = [DC.DCMotorSpec("MOT1", "DC_LOAD"; e_back_v = 720.0, r_armature_ohm = 0.12, l_armature_henry = 2e-3, tau_mec_s = 0.06)],
        breakers = [DC.DCBreakerSpec("DCB1", "DC_MAIN"; peak_rated_ka = 100.0, interrupting_rated_ka = 30.0, i2t_rated_ka2s = 200.0)],
    )
    settings = DC.DCShortCircuitSettings(formulation = :iec_61660_1997, fault_buses = ["DC_MAIN"])
    @test DC.validate_dc_short_circuit_case(case, settings)
    @test DC.dc_short_circuit_signature(case, settings) == DC.dc_short_circuit_signature(case, settings)
    @test_throws ArgumentError DC.DCBusSpec("B", -100.0)
    @test_throws ArgumentError DC.DCCableSpec("C", "DC_MAIN", "DC_LOAD"; r_ohm = 0.0)

    res = DC.run_dc_short_circuit(case, settings)
    if AIMORA.solver_available()
        @test res isa FD.FaultDutyResult
        @test FD.validate_fault_duty_result(res)
        @test res.standard.method_family == :iec_61660_dc
        @test res.status == :converged
        wf = DC.dc_fault_waveform_detail(res, "DC_MAIN")
        @test wf.i_peak_ka > wf.i_quasi_steady_ka > 10.0
        @test wf.i2t_ka2s > 0.0
    else
        @test res isa AIMORA.SolverUnavailableResult
        @test res.operation == :run_dc_short_circuit
        @test res.required_capability == :short_circuit_dc
        @test res.mode == :open_core
    end
end
