using Test
using AIMORA

const OPF = AIMORA.OPFSecurityHostingStudy

@testset "OPF (DC/AC), N-1/N-k contingency security, and DER hosting capacity contract" begin
    buses = [
        OPF.OPFBusSpec("B1"; is_slack = true, pd_mw = 0.0, qd_mvar = 0.0, v_min_pu = 0.95, v_max_pu = 1.05),
        OPF.OPFBusSpec("B2"; pd_mw = 40.0, qd_mvar = 10.0, v_min_pu = 0.95, v_max_pu = 1.05),
        OPF.OPFBusSpec("B3"; pd_mw = 60.0, qd_mvar = 15.0, v_min_pu = 0.95, v_max_pu = 1.05),
    ]
    branches = [
        OPF.OPFBranchSpec("L12", "B1", "B2"; r_pu = 0.01, x_pu = 0.10, s_max_mva = 80.0),
        OPF.OPFBranchSpec("L13", "B1", "B3"; r_pu = 0.01, x_pu = 0.10, s_max_mva = 80.0),
        OPF.OPFBranchSpec("L23", "B2", "B3"; r_pu = 0.01, x_pu = 0.10, s_max_mva = 80.0),
    ]
    gens = [
        OPF.OPFGeneratorSpec("G1", "B1"; p_min_mw = 0.0, p_max_mw = 120.0, q_min_mvar = -60.0, q_max_mvar = 60.0, c2_per_mw2 = 0.02, c1_per_mw = 15.0),
        OPF.OPFGeneratorSpec("G2", "B2"; p_min_mw = 0.0, p_max_mw = 100.0, q_min_mvar = -60.0, q_max_mvar = 60.0, c2_per_mw2 = 0.05, c1_per_mw = 25.0),
    ]
    case = OPF.OPFNetworkCase(name = "unit_3bus", base_mva = 100.0, buses = buses, branches = branches, generators = gens)
    @test !isempty(OPF.opf_case_signature(case))
    @test_throws ArgumentError OPF.OPFGeneratorSpec("BAD", "B1"; p_max_mw = 10.0, c2_per_mw2 = -1.0)

    r_dc = OPF.run_dc_opf(case)
    r_ac = OPF.run_ac_opf(case)
    r_sec = OPF.run_contingency_security(case)
    r_hc = OPF.run_hosting_capacity(case; settings = OPF.HostingCapacitySettings(candidate_buses = ["B3"]))

    if AIMORA.active_solver_backend() === nothing
        @test r_dc isa AIMORA.SolverUnavailableResult
        @test r_dc.required_capability == :opf_security_hosting
        @test r_ac isa AIMORA.SolverUnavailableResult
        @test r_sec isa AIMORA.SolverUnavailableResult
        @test r_hc isa AIMORA.SolverUnavailableResult
    else
        @test r_dc isa OPF.EconomicScheduleResult && r_dc.converged
        @test OPF.validate_economic_schedule_result(r_dc)
        @test r_ac isa OPF.EconomicScheduleResult && r_ac.converged
        @test OPF.validate_economic_schedule_result(r_ac)
        @test r_sec isa OPF.ContingencySecurityResult && r_sec.converged
        @test r_sec.n_contingencies == 3
        @test r_sec.diagnostics["base_dispatch_valid"] == true

        # Infeasible generation on lightly loaded mesh must NEVER silently fall back to slack and claim :secure!
        gens_infeas = [
            OPF.OPFGeneratorSpec("G1", "B1"; p_min_mw = 0.0, p_max_mw = 30.0, c2_per_mw2 = 0.02, c1_per_mw = 15.0),
            OPF.OPFGeneratorSpec("G2", "B2"; p_min_mw = 0.0, p_max_mw = 30.0, c2_per_mw2 = 0.05, c1_per_mw = 25.0),
        ]
        case_infeas = OPF.OPFNetworkCase(name = "infeas_mesh", base_mva = 100.0, buses = buses, branches = branches, generators = gens_infeas)
        r_sec_inf = OPF.run_contingency_security(case_infeas)
        @test r_sec_inf.status == :invalid_base_dispatch_infeasible
        @test !r_sec_inf.converged && !r_sec_inf.all_secure
        @test r_sec_inf.diagnostics["base_dispatch_valid"] == false

        # Forced numerical base OPF failure (max_iterations = 1) must NEVER silently claim :secure!
        r_sec_num = OPF.run_contingency_security(case; settings = OPF.ContingencySettings(base_opf_max_iterations = 1))
        @test r_sec_num.status == :invalid_base_dispatch_numerical_failure
        @test !r_sec_num.converged && !r_sec_num.all_secure
        @test r_sec_num.diagnostics["base_dispatch_valid"] == false

        # Explicit verified alternative dispatch succeeds cleanly
        r_sec_exp = OPF.run_contingency_security(case; settings = OPF.ContingencySettings(base_dispatch = r_dc))
        @test r_sec_exp.converged && r_sec_exp.diagnostics["base_dispatch_source"] == "explicit_verified_dispatch"

        @test r_hc isa OPF.HostingCapacityResult && r_hc.converged
        @test r_hc.bus_capacities[1].max_der_mw > 0.0
    end
end
