@testset "General phase/sequence unbalanced fault analysis contract" begin
    FD = AIMORA.FaultDuty
    UF = AIMORA.UnbalancedFaultStudy

    Zabc = UF.sequence_to_phase_matrix(0.3 + 1.2im, 0.1 + 0.4im, 0.1 + 0.4im)
    Zseq = UF.phase_to_sequence_matrix(Zabc)
    @test isapprox(Zseq[1, 1], 0.3 + 1.2im; atol = 1e-13)
    @test isapprox(Zseq[2, 2], 0.1 + 0.4im; atol = 1e-13)
    @test isapprox(Zseq[3, 3], 0.1 + 0.4im; atol = 1e-13)
    @test abs(Zseq[1, 2]) < 1e-14

    case = UF.UnbalancedFaultCase(
        name = "unit_unbalanced_3phase",
        frequency_hz = 60.0,
        base_mva = 100.0,
        buses = [UF.PhaseBusSpec("SRC", 13.8), UF.PhaseBusSpec("LOAD", 13.8)],
        sources = [UF.PhaseVoltageSourceSpec("S1", "SRC"; z1_ohm = 0.05 + 0.40im, z0_ohm = 0.08 + 0.50im)],
        branches = [
            UF.PhaseBranchSpec(
                "L1", "SRC", "LOAD";
                z_abc_ohm = ComplexF64[
                    0.35 + 1.10im  0.12 + 0.42im  0.11 + 0.36im;
                    0.12 + 0.42im  0.37 + 1.14im  0.12 + 0.40im;
                    0.11 + 0.36im  0.12 + 0.40im  0.36 + 1.12im
                ],
            ),
        ],
        shunts = [
            UF.PhaseShuntSpec("LD1", "LOAD", ComplexF64[0.02 0 0; 0 0.02 0; 0 0 0.02]),
        ],
    )

    scenario = UF.UnbalancedFaultScenario(
        "evolving_slg_to_llg",
        [
            UF.FaultStageSpec("stage_slg", [UF.ShuntFaultEvent("LOAD", :slg; phases = [:a], zf_ohm = 0.0)]; duration_s = 0.08),
            UF.FaultStageSpec("stage_open", [UF.OpenConductorFaultEvent("L1"; open_phases = [:a])]; duration_s = 0.12),
        ],
    )

    @test UF.validate_unbalanced_fault_case(case, scenario)
    @test UF.unbalanced_fault_signature(case, scenario) == UF.unbalanced_fault_signature(case, scenario)
    @test_throws ArgumentError UF.ShuntFaultEvent("LOAD", :slg; phases = [:a, :b])
    @test_throws ArgumentError UF.OpenConductorFaultEvent("L1"; open_phases = Symbol[])

    res = UF.run_unbalanced_fault(case, scenario)
    if AIMORA.solver_available()
        @test res isa FD.FaultDutyResult
        @test FD.validate_fault_duty_result(res)
        @test res.standard.method_family == :general_unbalanced
        @test res.status == :converged
        stages = res.diagnostics["unbalanced_stages"]
        @test length(stages) == 2
        @test stages[1].max_kcl_residual_pu < 1e-12
        @test stages[2].max_kcl_residual_pu < 1e-12
        # Stage 2 open conductor on phase A => branch L1 phase A current == 0!
        d_open = res.bus_duties[end]
        br_l1 = only(b for b in d_open.branch_contributions if b.branch_id == "L1")
        @test abs(br_l1.i_from_abc_ka[1]) < 1e-12
    else
        @test res isa AIMORA.SolverUnavailableResult
        @test res.operation == :run_unbalanced_fault
        @test res.required_capability == :short_circuit_unbalanced
        @test res.mode == :open_core
    end
end
