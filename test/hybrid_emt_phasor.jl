using Test
using AIMORA

const HYB = AIMORA.HybridEMTPhasorStudy

@testset "Hybrid EMT-Phasor co-simulation (Norton/Thevenin, multirate, rollback, restart) contract" begin
    case = HYB.HybridEMTPhasorCase(
        name = "unit_hybrid_smib",
        frequency_hz = 60.0,
        base_mva = 100.0,
        phasor_buses = ["GEN", "BOUND"],
        emt_buses = ["BOUND", "LOAD"],
        boundary_bus = "BOUND",
        phasor_machines = [HYB.PhasorMachineSpec("G1", "GEN"; h_s = 4.0, d_pu = 2.0, x_dp_pu = 0.20, e_prime_pu = 1.05)],
        phasor_branches = [HYB.PhasorBranchSpec("L_PH", "GEN", "BOUND"; r_pu = 0.01, x_pu = 0.10)],
        emt_branches = [HYB.EMTBranchSpec("L_EMT", "BOUND", "LOAD"; r_pu = 0.01, x_pu = 0.10)],
        emt_loads = [HYB.EMTLoadSpec("LD1", "LOAD"; r_shunt_pu = 2.0)],
        events = [HYB.HybridEventSpec("F1", 0.04, :emt_3ph_fault, "LOAD"; value = 0.05),
                  HYB.HybridEventSpec("C1", 0.08, :emt_fault_clear, "LOAD")],
    )
    @test !isempty(HYB.hybrid_case_signature(case))
    @test_throws ArgumentError HYB.HybridEMTPhasorCase(
        phasor_buses = ["GEN"], emt_buses = ["LOAD"], boundary_bus = "BOUND",
        phasor_machines = [HYB.PhasorMachineSpec("G1", "GEN")],
    )

    st = HYB.HybridEMTPhasorSettings(t_end_s = 0.10, dt_macro_s = 0.002, substeps_per_macro = 20)
    res = HYB.run_hybrid_emt_phasor(case; settings = st)
    if AIMORA.active_solver_backend() === nothing
        @test res isa AIMORA.SolverUnavailableResult
        @test res.required_capability == :hybrid_emt_phasor
    else
        @test res isa HYB.HybridEMTPhasorResult && res.converged
        @test HYB.validate_hybrid_result(res)
        @test res.standard.method_family == :hybrid_emt_phasor
        @test length(res.port_trace.times_macro_s) >= 50
        # Pre-fault steady state (t < 0.04 s) has near-zero interface power residual
        @test maximum(res.port_trace.interface_power_residual_pu[1:19]) < 1e-3
        # Mid-run cold restart parity
        r1 = HYB.run_hybrid_emt_phasor(case; settings = HYB.HybridEMTPhasorSettings(t_end_s = 0.06, dt_macro_s = 0.002, substeps_per_macro = 20))
        r2 = HYB.resume_hybrid_emt_phasor(case, r1.final_checkpoint; settings = st)
        @test r2.converged
        @test r2.final_checkpoint.signature_sha256 == res.final_checkpoint.signature_sha256
    end
end
