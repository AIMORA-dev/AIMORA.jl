@testset "load allocation and calibration contract" begin
    LA = AIMORA.LoadAllocationStudy

    @test_throws ArgumentError LA.LoadAllocationTarget(id = "T1", bus_id = "B1", phase = :z)
    @test_throws ArgumentError LA.LoadAllocationMeasurement(id = "M1", kind = :substation_p, value = 100.0, sigma = 0.0)
    @test_throws ArgumentError LA.LoadAllocationCase(
        targets = [LA.LoadAllocationTarget(id = "T1", bus_id = "B1")],
        measurements = [LA.LoadAllocationMeasurement(id = "M1", kind = :zone_p, value = 50.0, sigma = 1.0, target_ids = ["NO_SUCH"])],
    )

    targets = [
        LA.LoadAllocationTarget(id = "L1", bus_id = "B2", phase = :abc, connected_kva = 500.0, customer_count = 40, power_factor = 0.95),
        LA.LoadAllocationTarget(id = "L2", bus_id = "B3", phase = :abc, connected_kva = 300.0, customer_count = 20, power_factor = 0.90),
    ]
    meas = [
        LA.LoadAllocationMeasurement(id = "HEAD_P", kind = :substation_p, value = 400.0, sigma = 1.0, includes_losses = false),
        LA.LoadAllocationMeasurement(id = "HEAD_Q", kind = :substation_q, value = 150.0, sigma = 1.0, includes_losses = false),
    ]
    lc = LA.LoadAllocationCase(revision = "la-contract-v1", targets = targets, measurements = meas)

    if !AIMORA.solver_available()
        r = LA.allocate_loads(lc)
        @test r isa AIMORA.SolverUnavailableResult
        @test r.required_capability === :load_allocation
        pc = LA.LoadProfileCalibrationCase(
            times_s = [0.0, 3600.0], targets = targets,
            prior_profile_p = [1.0 1.2; 0.8 1.0],
            step_measurements = [meas, meas],
        )
        rp = LA.calibrate_load_profiles(pc)
        @test rp isa AIMORA.SolverUnavailableResult
        @test rp.required_capability === :load_allocation
    else
        r = LA.allocate_loads(lc; settings = LA.LoadAllocationSettings(method = :wls_bayesian, reconcile_ac_losses = false))
        @test r.status === :converged
        @test abs(r.total_allocated_p_kw - 400.0) < 1.0
        @test all(a -> a.sigma_p_kw > 0.0 && a.ci95_p_kw[1] < a.allocated_p_kw < a.ci95_p_kw[2], r.allocations)

        r_kva = LA.allocate_loads(lc; settings = LA.LoadAllocationSettings(method = :proportional_kva, reconcile_ac_losses = false))
        @test r_kva.status === :converged
        @test abs(r_kva.allocations[1].allocated_p_kw - 250.0) < 1.0e-10
        @test abs(r_kva.allocations[2].allocated_p_kw - 150.0) < 1.0e-10
    end
end
