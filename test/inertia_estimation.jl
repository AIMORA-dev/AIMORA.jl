@testset "Public InertiaEstimationStudy contract" begin
    IE = AIMORA.InertiaEstimationStudy
    t = collect(0.0:0.02:6.0)
    f0 = 60.0
    h_true = 5.0
    d_true = 1.0
    dp_mw = [ti >= 1.0 ? -100.0 : 0.0 for ti in t]
    f_hz = [ti <= 1.0 ? f0 : f0 * (1.0 + (-0.1 / d_true) * (1.0 - exp(-(d_true / (2.0 * h_true)) * (ti - 1.0)))) for ti in t]

    pmu1 = IE.PMUStream(id = "PMU-1", bus_id = "B1", weight = 2.0, source_kind = :external_pmu, time_s = t, frequency_hz = f_hz)
    pmu2 = IE.PMUStream(id = "PMU-2", bus_id = "B2", weight = 1.0, source_kind = :external_pmu, time_s = t, frequency_hz = f_hz)
    bal = IE.RegionalBalanceStreams(time_s = t, p_disturbance_mw = dp_mw)
    case = IE.InertiaEstimationCase(
        revision = "pub-inertia-test-v1",
        region_id = "test-area",
        nominal_frequency_hz = f0,
        base_mva = 1000.0,
        pmu_streams = [pmu1, pmu2],
        balance = bal,
        settings = IE.InertiaEstimationSettings(method = :disturbance_swing, event_time_s = 1.0, estimation_window_s = 2.0),
    )

    @test isempty(IE.validate_inertia_case(case))
    @test length(IE.case_signature(case)) == 64

    # COI aggregation with bad-sample repair
    qmask = fill(true, length(t))
    qmask[10] = false
    f_bad = copy(f_hz); f_bad[10] = NaN
    pmu_bad = IE.PMUStream(id = "PMU-BAD", time_s = t, frequency_hz = f_bad, quality_mask = qmask)
    _, f_coi = IE.compute_coi_frequency([pmu_bad])
    @test isfinite(f_coi[10])
    @test f_coi[10] ≈ f_hz[10] atol = 1.0e-12

    # Validation rejects empty streams and invalid attribution
    bad_case = IE.InertiaEstimationCase(
        revision = "bad",
        pmu_streams = IE.PMUStream[],
        balance = bal,
        settings = IE.InertiaEstimationSettings(bess_attribution = :reconstructed),
    )
    errs = IE.validate_inertia_case(bad_case)
    @test !isempty(errs)
    @test_throws ArgumentError IE.run_inertia_estimation(bad_case)

    res = IE.run_inertia_estimation(case)
    if !AIMORA.solver_available()
        @test res isa AIMORA.SolverUnavailableResult
        @test res.required_capability === :regional_inertia_estimation
    else
        @test res isa IE.InertiaEstimationResult
        @test IE.intact(res)
        @test IE.current_result(case, res)
        @test res.validity_status === :valid
        @test res.inertia_kind === :physical_synchronous
        @test res.h_est_s ≈ h_true rtol = 1.0e-3
        @test res.damping_est_pu ≈ d_true rtol = 1.0e-2
        @test res.kinetic_energy_mws ≈ 5000.0 rtol = 1.0e-3

        # Held-out event prediction
        dp2 = [ti >= 1.0 ? -150.0 : 0.0 for ti in t]
        f2 = [ti <= 1.0 ? f0 : f0 * (1.0 + (-0.15 / d_true) * (1.0 - exp(-(d_true / (2.0 * h_true)) * (ti - 1.0)))) for ti in t]
        heldout = IE.InertiaEstimationCase(
            revision = "pub-inertia-heldout-v1",
            nominal_frequency_hz = f0,
            base_mva = 1000.0,
            pmu_streams = [IE.PMUStream(id = "PMU-H", time_s = t, frequency_hz = f2)],
            balance = IE.RegionalBalanceStreams(time_s = t, p_disturbance_mw = dp2),
            settings = IE.InertiaEstimationSettings(event_time_s = 1.0),
        )
        hres = IE.validate_heldout_event(res, heldout)
        @test hres isa IE.HeldOutPredictionResult
        @test hres.rmse_mhz < 1.0
        @test hres.r_squared > 0.9999
    end
end
