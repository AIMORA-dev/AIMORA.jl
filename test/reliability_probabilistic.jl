using Test
using AIMORA

const REL = AIMORA.ReliabilityProbabilisticStudy

@testset "Reliability & Probabilistic Uncertainty Studies contract" begin
    # 1. Radial distribution reliability case
    rcase = REL.ReliabilityCase(
        name = "unit_radial_feeder",
        source_buses = ["SUB"],
        load_points = [
            REL.ReliabilityLoadPointSpec("LP1", "B1"; customer_count = 100, avg_load_kw = 200.0),
            REL.ReliabilityLoadPointSpec("LP2", "B2"; customer_count = 200, avg_load_kw = 400.0),
        ],
        components = [
            REL.ReliabilityComponentSpec("S1", "SUB", "B1"; failure_rate_per_yr = 0.2, repair_time_hr = 4.0, switching_time_hr = 0.5, has_isolating_switch = true),
            REL.ReliabilityComponentSpec("S2", "B1", "B2"; failure_rate_per_yr = 0.3, repair_time_hr = 5.0, switching_time_hr = 0.5, has_isolating_switch = true),
        ],
        switching_enabled = true,
    )
    @test !isempty(REL.reliability_case_signature(rcase))
    @test_throws ArgumentError REL.ReliabilityCase()

    # 2. Probabilistic PF case
    pcase = REL.ProbabilisticPFCase(
        name = "unit_2bus_ppf",
        base_mva = 100.0,
        buses = [
            REL.ProbabilisticPFBusSpec("B1"; bus_type = :slack, v_set_pu = 1.02),
            REL.ProbabilisticPFBusSpec("B2"; bus_type = :pq, p_load_mw = 40.0, q_load_mvar = 10.0),
        ],
        branches = [
            REL.ProbabilisticPFBranchSpec("L12", "B1", "B2"; r_pu = 0.02, x_pu = 0.08, rate_mva = 80.0),
        ],
        uncertain_vars = [
            REL.UncertainVariableSpec("L_P", :bus_load_p_mw, "B2"; dist_kind = :normal, param1 = 40.0, param2 = 5.0, lower_bound = 0.0),
            REL.UncertainVariableSpec("L_Q", :bus_load_q_mvar, "B2"; dist_kind = :normal, param1 = 10.0, param2 = 2.0, lower_bound = 0.0),
        ],
        correlation_matrix = [1.0 0.7; 0.7 1.0],
    )
    @test !isempty(REL.probabilistic_case_signature(pcase))
    @test_throws ArgumentError REL.ProbabilisticPFCase(
        buses = pcase.buses, branches = pcase.branches, uncertain_vars = pcase.uncertain_vars,
        correlation_matrix = [1.0 1.5; 1.5 1.0],
    )

    r_res = REL.run_reliability_analysis(rcase; settings = REL.ReliabilitySettings(method = :analytical_radial))
    p_res = REL.run_probabilistic_power_flow(pcase; settings = REL.ProbabilisticSettings(method = :latin_hypercube, n_samples = 64, n_reduced_scenarios = 5))
    if AIMORA.active_solver_backend() === nothing
        @test r_res isa AIMORA.SolverUnavailableResult
        @test r_res.required_capability == :reliability_probabilistic
        @test p_res isa AIMORA.SolverUnavailableResult
        @test p_res.required_capability == :reliability_probabilistic
    else
        @test r_res isa REL.ReliabilityResult && r_res.converged
        @test REL.validate_reliability_result(r_res)
        @test r_res.standard.method_family == :reliability
        @test r_res.saifi > 0 && r_res.saidi_hr > 0 && 0.99 < r_res.asai < 1.0

        @test p_res isa REL.ProbabilisticPFResult && p_res.converged
        @test REL.validate_probabilistic_result(p_res)
        @test p_res.standard.method_family == :probabilistic
        @test p_res.n_converged == 64
        @test length(p_res.reduced_scenarios) == 5
        @test abs(sum(s.weight for s in p_res.reduced_scenarios) - 1.0) < 1e-12
    end
end
