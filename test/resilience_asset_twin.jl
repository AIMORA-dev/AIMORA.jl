using Test
using AIMORA

@testset "Extreme Resilience, Asset Health & Calibrated Digital Twin contract" begin
    RAT = AIMORA.ResilienceAssetTwinStudy

    @test_throws ArgumentError RAT.ResilienceAssetSpec(""; served_load_mw = 10.0)
    @test_throws ArgumentError RAT.AssetHealthCase(; asset_id = "T1", age_years = -1.0)
    @test_throws ArgumentError RAT.DGAMeasurementSpec(; c2h2_ppm = -5.0)

    a1 = RAT.ResilienceAssetSpec("A1"; served_load_mw = 10.0, critical = true, fragility_median = 40.0, repair_hours = 6.0)
    rc = RAT.ResilienceEventCase(; name = "storm", hazard_intensity_profile = [20.0, 45.0, 25.0, 10.0], assets = [a1], n_scenarios = 200)
    hc = RAT.AssetHealthCase(; asset_id = "TX1", age_years = 18.0, cumulative_lol_pct = 25.0, dga = RAT.DGAMeasurementSpec(; h2_ppm = 150.0, ch4_ppm = 40.0, c2h2_ppm = 60.0, c2h4_ppm = 80.0))
    st = RAT.DigitalTwinState(; canonical_revision = "rev-42", model_v_pu = [1.0, 0.99], model_p_mw = [50.0, 40.0])
    fr = RAT.TwinTelemetryFrame(; timestamp_s = 1.0, measured_v_pu = [0.998, 0.988], measured_p_mw = [55.0, 44.0], measured_freq_hz = 60.0)
    tc = RAT.DigitalTwinStepCase(; state = st, frame = fr)

    if AIMORA.active_solver_backend() === nothing
        @test RAT.run_resilience_assessment(rc) isa AIMORA.SolverUnavailableResult
        @test RAT.run_asset_health_prognosis(hc) isa AIMORA.SolverUnavailableResult
        @test RAT.run_digital_twin_step(tc) isa AIMORA.SolverUnavailableResult
    else
        rr = RAT.run_resilience_assessment(rc)
        @test rr.converged
        @test rr.cvar95_ens_mwh >= rr.p95_ens_mwh - 1e-9

        rh = RAT.run_asset_health_prognosis(hc)
        @test rh.converged
        @test rh.dga_diagnosis == :high_energy_arcing
        @test rh.maintenance_tier == :urgent_replacement
        @test rh.rul_p10_yr <= rh.rul_p50_yr <= rh.rul_p90_yr

        rt = RAT.run_digital_twin_step(tc)
        @test rt.converged
        @test !rt.canonical_overwritten
        @test rt.updated_state.canonical_revision == "rev-42"
        @test rt.updated_state.estimated_load_scale_bias > 1.0
    end
end
