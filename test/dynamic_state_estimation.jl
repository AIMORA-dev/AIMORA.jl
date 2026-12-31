@testset "dynamic state estimation contract" begin
    DSE = AIMORA.DynamicStateEstimationStudy

    @test_throws ArgumentError DSE.DSEMeasurementSample(time_s = 0.0, channel_indices = [1], values = [1.0], sigmas = [0.0])
    @test_throws ArgumentError DSE.DSESettings(method = :unknown)
    @test_throws ArgumentError DSE.DSEEvent(id = "E1", time_s = 1.0, event_mode = :fault, covariance_inflation = 0.5)

    mdl = DSE.dynamic_load_dse_model()
    times = collect(0.0:0.05:0.5)
    inputs = fill(0.90, 1, length(times))
    meas = [DSE.DSEMeasurementSample(time_s = t, channel_indices = [1, 2], values = [0.85, 0.30], sigmas = [0.02, 0.02]) for t in times]
    dc = DSE.DSECase(
        revision = "dse-contract-v1", model = mdl, times_s = times, inputs = inputs,
        x0 = [0.0, 0.0], P0 = [0.05^2 0.0; 0.0 0.05^2], Q_process = [1e-4 0.0; 0.0 1e-4],
        measurements = meas,
    )

    if !AIMORA.solver_available()
        r = DSE.run_dynamic_state_estimation(dc)
        @test r isa AIMORA.SolverUnavailableResult
        @test r.required_capability === :dynamic_state_estimation
    else
        for m in (:ekf, :ukf, :enkf)
            r = DSE.run_dynamic_state_estimation(dc; settings = DSE.DSESettings(method = m))
            @test r.status === :converged
            @test size(r.x_est) == (2, length(times))
            @test r.min_cov_eigenvalue >= -1.0e-12
        end
    end
end
