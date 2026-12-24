@testset "Companion typed boundary and seven public model groups" begin
    for module_name in (
        :Companion,
        :Branches,
        :Sources,
        :Switches,
        :Nonlinear,
        :TACS,
        :Lines,
        :Machines,
    )
        @test isdefined(AIMORA, module_name)
    end

    # Public data structs live at AIMORA.Companion.* with identical layout.
    rec = AIMORA.Companion.BreqivBranchRecord(1.0, 2.0e-3, 1.0e-6, 10.0)
    @test rec.r == 1.0 && rec.l == 2.0e-3 && rec.c == 1.0e-6 && rec.rl == 10.0
    @test rec.azr == 0.0 && rec.ac1 == 0.0 && rec.azi == 0.0 && rec.a2 == 0.0

    past_state = AIMORA.Companion.past_machine_history_state(
        histq = [1.0, 2.0],
        shp = [3.0, 4.0],
        elp = zeros(9),
    )
    @test past_state isa AIMORA.Companion.PASTMachineHistoryState
    @test past_state.histq == [1.0, 2.0]
    @test past_state.shp == [3.0, 4.0]
    @test length(past_state.elp) == 9

    if !AIMORA.solver_available()
        # Numerical companion kernels remain private and refuse solver-free execution.
        @test_throws ErrorException AIMORA.Companion.series_rl_companion(2.0, 0.01, 0.0, 0.0, 1.0e-4)
        @test_throws ErrorException AIMORA.Companion.series_rlc_companion(2.0, 0.01, 1.0e-6, 0.0, 0.0, 0.0, 1.0e-4)
        @test_throws ErrorException AIMORA.Companion.capacitor_companion(1.0e-6, 0.0, 0.0, 1.0e-4)
        @test_throws ErrorException AIMORA.Companion.series_rl_backward_euler_companion(2.0, 0.01, 0.0, 1.0e-4)
        @test_throws ErrorException AIMORA.Companion.series_rlc_backward_euler_companion(2.0, 0.01, 1.0e-6, 0.0, 0.0, 1.0e-4)
        @test_throws ErrorException AIMORA.Companion.capacitor_backward_euler_companion(1.0e-6, 0.0, 1.0e-4)
        @test_throws ErrorException AIMORA.Companion.breqiv_branch_constants(1.0, 1.0e-3, 1.0e-6, 0.0, 5.0e-5)
        @test_throws ErrorException AIMORA.Companion.past_stator_history(1.0, 2.0, 3.0, 0.1, 0.2, 0.3, 1.0, 0.5)
        @test_throws ErrorException AIMORA.Companion.past_machine_history_update!(past_state)
        @test_throws ErrorException AIMORA.Companion.qyqtr(3, ones(3), Matrix{Float64}(I, 3, 3))
        @test_throws ErrorException AIMORA.Companion.banmul(ones(4), ones(2), 2)
        @test_throws ErrorException AIMORA.Companion.bandel(ones(4), 2)
    end

    # 1. Branches (plus direct NativeExtensions stamp!/update! without runtime Core.eval)
    cond = AIMORA.Branches.ConductanceBranch(1, 0, 0.25)
    Y = zeros(2, 2)
    rhs = zeros(2)
    AIMORA.Branches.stamp!(Y, rhs, cond, 0.0, 1.0e-4)
    @test Y[1, 1] ≈ 0.25
    @test rhs == [0.0, 0.0]

    native_rl = AIMORA.NativeExtensions.NativeSeriesRLCompanion(
        1,
        2,
        1.5,
        0.01,
    )
    Y_ext = zeros(2, 2)
    rhs_ext = zeros(2)
    AIMORA.Branches.stamp!(Y_ext, rhs_ext, native_rl, 0.0, 1.0e-4, Val(AIMORA.Branches.TrapezoidalCompanion))
    @test Y_ext[1, 1] > 0.0 && Y_ext[1, 2] == -Y_ext[1, 1]
    AIMORA.Branches.update!(native_rl, [10.0, 0.0], 1.0e-4, Val(AIMORA.Branches.TrapezoidalCompanion))
    @test_throws ArgumentError AIMORA.Branches.stamp!(
        Y_ext, rhs_ext, native_rl, 0.0, 1.0e-4, Val(AIMORA.Branches.BackwardEulerCompanion),
    )

    # 2. Sources
    src = AIMORA.Sources.sinusoidal_thevenin_source(1, 1.0, 100.0, 50.0)
    @test src isa AIMORA.Branches.TheveninSource
    @test src.value(0.0) ≈ 0.0 atol = 1.0e-12

    # 3. Switches
    sw = AIMORA.Switches.TimeSwitch(1, 2; close_time_s = 1.0e-3, open_time_s = Inf, initially_closed = false, on_conductance = 1.0e4, off_conductance = 1.0e-6)
    @test !AIMORA.Switches.switch_closed(sw, 0.0)
    @test AIMORA.Switches.switch_conductance(sw, 0.0) ≈ 1.0e-6

    # 4. Nonlinear
    @test AIMORA.Nonlinear.SWITCHING_NONLINEAR_RESISTOR_TYPE == -99
    nl_step = AIMORA.Nonlinear.SwitchingNonlinearResistorStep(
        1.0, 0.0, 100.0, 0.0, 0.0, 0.0, 0.0, 0.0, false, false, false, false,
    )
    @test nl_step.turn_on_voltage_v == 100.0

    # 5. TACS
    arc = AIMORA.TACS.ControlledSwitchDelayedArcState(1.0, 1.0, 1.0, 0.0)
    arc.opening_requested = true
    controlled = AIMORA.TACS.TACSControlledSwitch(
        1, 0, Ref(1.0);
        initially_closed = true,
        delayed_arc = arc,
    )
    AIMORA.TACS.apply_controlled_switch_delayed_arc_transition!(controlled, 2.0e-6)
    @test !controlled.closed
    @test controlled.delayed_arc.tail_active
    @test controlled.delayed_arc.scheduled_open_time_s == 2.0e-6
    @test controlled.delayed_arc.transition_count == 1

    # 6. Lines
    pi_ser = AIMORA.Lines.CascadedPiSeriesImpedance(1, 0.5, 1.0e-3, 0.0, false)
    @test pi_ser.phase_index == 1 && pi_ser.resistance_ohm == 0.5

    # 7. Machines
    rotor_mass = AIMORA.Machines.SynchronousMachineRotorMass(1.0, 2.5, 0.01, 0.0, 0.0, 0.0)
    @test rotor_mass.inertia == 2.5
end
