@testset "CompanionBoundary typed contract and staged runtime compatibility" begin
    @test isdefined(AIMORA, :CompanionBoundary)

    # Public data structs live at AIMORA.CompanionBoundary.* solver-free.
    rec = AIMORA.CompanionBoundary.BreqivBranchRecord(1.0, 2.0e-3, 1.0e-6, 10.0)
    @test rec.r == 1.0 && rec.l == 2.0e-3 && rec.c == 1.0e-6 && rec.rl == 10.0
    @test rec.azr == 0.0 && rec.ac1 == 0.0 && rec.azi == 0.0 && rec.a2 == 0.0

    past_state = AIMORA.CompanionBoundary.past_machine_history_state(
        histq = [1.0, 2.0],
        shp = [3.0, 4.0],
        elp = zeros(9),
    )
    @test past_state isa AIMORA.CompanionBoundary.PASTMachineHistoryState
    @test past_state.histq == [1.0, 2.0]
    @test past_state.shp == [3.0, 4.0]
    @test length(past_state.elp) == 9

    if !AIMORA.solver_available()
        # No partial runtime installation before explicit solver activation.
        for runtime_mod in (:Companion, :Branches, :Sources, :Switches, :Nonlinear, :TACS, :Lines, :Machines)
            @test !isdefined(AIMORA, runtime_mod)
        end
        # Numerical companion kernels remain private and refuse solver-free execution.
        @test_throws ErrorException AIMORA.CompanionBoundary.series_rl_companion(2.0, 0.01, 0.0, 0.0, 1.0e-4)
        @test_throws ErrorException AIMORA.CompanionBoundary.series_rlc_companion(2.0, 0.01, 1.0e-6, 0.0, 0.0, 0.0, 1.0e-4)
        @test_throws ErrorException AIMORA.CompanionBoundary.capacitor_companion(1.0e-6, 0.0, 0.0, 1.0e-4)
        @test_throws ErrorException AIMORA.CompanionBoundary.series_rl_backward_euler_companion(2.0, 0.01, 0.0, 1.0e-4)
        @test_throws ErrorException AIMORA.CompanionBoundary.series_rlc_backward_euler_companion(2.0, 0.01, 1.0e-6, 0.0, 0.0, 1.0e-4)
        @test_throws ErrorException AIMORA.CompanionBoundary.capacitor_backward_euler_companion(1.0e-6, 0.0, 1.0e-4)
        @test_throws ErrorException AIMORA.CompanionBoundary.breqiv_branch_constants(1.0, 1.0e-3, 1.0e-6, 0.0, 5.0e-5)
        @test_throws ErrorException AIMORA.CompanionBoundary.past_stator_history(1.0, 2.0, 3.0, 0.1, 0.2, 0.3, 1.0, 0.5)
        @test_throws ErrorException AIMORA.CompanionBoundary.past_machine_history_update!(past_state)
        @test_throws ErrorException AIMORA.CompanionBoundary.qyqtr(3, ones(3), Matrix{Float64}(I, 3, 3))
        @test_throws ErrorException AIMORA.CompanionBoundary.banmul(ones(4), ones(2), 2)
        @test_throws ErrorException AIMORA.CompanionBoundary.bandel(ones(4), 2)

        # Failed runtime installation must query capabilities once and roll back cleanly.
        mutable struct _FailingCompanionTestBackend <: AIMORA.AbstractAIMORASolverBackend
            capability_calls::Int
        end
        AIMORA._install_solver_runtime!(::_FailingCompanionTestBackend) = error("simulated install failure")
        function AIMORA.solver_capabilities(b::_FailingCompanionTestBackend)
            b.capability_calls += 1
            return [AIMORA.SolverCapability(:companion_boundary, :typed_methods, :production, v"1.0.0")]
        end
        failing_backend = _FailingCompanionTestBackend(0)
        @test_throws ErrorException AIMORA.activate_solver!(failing_backend)
        @test failing_backend.capability_calls == 1
        @test !AIMORA.solver_available()
        @test AIMORA.active_solver_backend() === nothing
        @test !AIMORA._COMPANION_BOUNDARY_ACTIVE[]
    else
        for runtime_mod in (:Companion, :Branches, :Sources, :Switches, :Nonlinear, :TACS, :Lines, :Machines)
            @test isdefined(AIMORA, runtime_mod)
        end
        backend = AIMORA.active_solver_backend()
        has_cb = any(c -> c.id === :companion_boundary, AIMORA.solver_capabilities(backend))
        if has_cb
            @test AIMORA.Companion === AIMORA.CompanionBoundary
            g_rl, ih_rl = AIMORA.CompanionBoundary.series_rl_companion(2.0, 0.01, 1.0, 10.0, 1.0e-4)
            @test isfinite(g_rl) && g_rl > 0.0 && isfinite(ih_rl)
            g_c, ih_c = AIMORA.CompanionBoundary.capacitor_companion(1.0e-6, 0.5, 100.0, 1.0e-4)
            @test isfinite(g_c) && g_c > 0.0 && isfinite(ih_c)
        else
            # Older backend without :companion_boundary still activates cleanly and refuses
            # optional CompanionBoundary dispatch with a typed ArgumentError.
            @test_throws ArgumentError AIMORA.CompanionBoundary.series_rl_companion(2.0, 0.01, 0.0, 0.0, 1.0e-4)
            @test_throws ArgumentError AIMORA.CompanionBoundary.capacitor_companion(1.0e-6, 0.0, 0.0, 1.0e-4)
        end
        # Ordinary runtime solve & NativeExtensions remain functional on both matched and mixed backends.
        cond = AIMORA.Branches.ConductanceBranch(1, 0, 0.25)
        Y = zeros(2, 2)
        rhs = zeros(2)
        AIMORA.Branches.stamp!(Y, rhs, cond, 0.0, 1.0e-4)
        @test Y[1, 1] ≈ 0.25
        @test rhs == [0.0, 0.0]

        native_rl = AIMORA.NativeExtensions.NativeSeriesRLCompanion(1, 2, 1.5, 0.01)
        Y_ext = zeros(2, 2)
        rhs_ext = zeros(2)
        AIMORA.Branches.stamp!(Y_ext, rhs_ext, native_rl, 0.0, 1.0e-4, Val(AIMORA.Branches.TrapezoidalCompanion))
        @test Y_ext[1, 1] > 0.0 && Y_ext[1, 2] == -Y_ext[1, 1]
        AIMORA.Branches.update!(native_rl, [10.0, 0.0], 1.0e-4, Val(AIMORA.Branches.TrapezoidalCompanion))
        @test_throws ArgumentError AIMORA.Branches.stamp!(
            Y_ext, rhs_ext, native_rl, 0.0, 1.0e-4, Val(AIMORA.Branches.BackwardEulerCompanion),
        )
    end
end
