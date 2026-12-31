@testset "Fault location (impedance, PMU, traveling-wave, distribution feeder) contract" begin
    FL = AIMORA.FaultLocationStudy

    line = FL.LineSectionSpec("L100"; length_km = 100.0, z1_ohm_per_km = 0.05 + 0.40im, z0_ohm_per_km = 0.15 + 1.20im, velocity_km_per_s = 295_000.0)
    @test_throws ArgumentError FL.LineSectionSpec("BAD"; length_km = -10.0, z1_ohm_per_km = 0.1 + 0.4im)
    @test_throws ArgumentError FL.LineSectionSpec("BAD2"; length_km = 10.0, z1_ohm_per_km = 0.1 + 0.4im, velocity_km_per_s = 400_000.0)

    # Traveling-wave double-ended request at exact d = 35 km
    t_s = 35.0 / 295_000.0
    t_r = 65.0 / 295_000.0
    tw_req = FL.TravelingWaveMeasurementSpec([line]; mode = :double_ended, t_local_s = t_s, t_remote_s = t_r, sigma_t_local_s = 1e-6, sigma_t_remote_s = 1e-6)
    @test FL.validate_fault_location_request(tw_req)
    @test FL.fault_location_signature(tw_req) == FL.fault_location_signature(tw_req)

    res = FL.run_traveling_wave_fault_location(tw_req)
    if AIMORA.solver_available()
        @test res isa FL.FaultLocationResult
        @test res.status == :converged
        @test isapprox(res.distance_km, 35.0; atol = 1e-9)
        @test res.sigma_km > 0.1 && res.ci95_low_km < 35.0 < res.ci95_high_km
    else
        @test res isa AIMORA.SolverUnavailableResult
        @test res.operation == :run_traveling_wave_fault_location
        @test res.required_capability == :fault_location
        @test res.mode == :open_core
    end
end
