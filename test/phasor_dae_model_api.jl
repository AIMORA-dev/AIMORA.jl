@testset "phasor DAE model API and sparse kernel contract" begin
    API = AIMORA.PhasorDAEModelAPI

    # 1. Open-core validation, layout assembly, effective input signatures, and refusal
    smib = API.ClassicalSwingBusModel(
        id = "SMIB-1",
        frequency_hz = 60.0,
        h_s = 3.5,
        damping_pu = 2.0,
        p_mech_pu = 0.8,
        e_internal_pu = 1.05,
        v_inf_pu = 1.0,
        x_eq_pu = 0.4,
    )
    delta0 = asin(0.8 * 0.4 / (1.05 * 1.0))
    prob = API.PhasorDAEProblem(
        revision = "smib-unit-v1",
        models = [smib],
        t_start_s = 0.0,
        t_stop_s = 0.5,
        x0 = [delta0, 1.0],
        y0 = [0.8],
        settings = API.PhasorDAESettings(initial_step_s = 0.005, adaptive = true),
    )

    layout = API.assemble_dae_layout(prob.models)
    @test layout.nx == 2
    @test layout.ny == 1
    @test layout.nz == 1
    @test layout.x_names == ["SMIB-1.delta", "SMIB-1.omega"]
    @test layout.y_names == ["SMIB-1.p_elec"]
    @test isempty(API.validate_dae_problem(prob))

    sig_base = API.dae_problem_signature(prob)
    @test length(sig_base) == 64

    # Effective parameter mutation under same revision MUST change problem signature
    smib_diff_H = API.ClassicalSwingBusModel(
        id = "SMIB-1",
        frequency_hz = 60.0,
        h_s = 4.5,
        damping_pu = 2.0,
        p_mech_pu = 0.8,
        e_internal_pu = 1.05,
        v_inf_pu = 1.0,
        x_eq_pu = 0.4,
    )
    prob_diff_H = API.PhasorDAEProblem(
        revision = "smib-unit-v1",
        models = [smib_diff_H],
        t_start_s = 0.0,
        t_stop_s = 0.5,
        x0 = [delta0, 1.0],
        y0 = [0.8],
        settings = API.PhasorDAESettings(initial_step_s = 0.005, adaptive = true),
    )
    @test API.dae_problem_signature(prob_diff_H) != sig_base

    # Invalid problem validation catches dimension mismatch and duplicate model IDs
    bad_prob = API.PhasorDAEProblem(
        revision = "bad-v1",
        models = [smib, smib],
        t_start_s = 0.0,
        t_stop_s = 0.5,
        x0 = [0.0],
        y0 = [0.0],
    )
    errs = API.validate_dae_problem(bad_prob)
    @test any(e -> occursin("duplicate model_id", e), errs)
    @test any(e -> occursin("x0 length", e), errs)
    @test_throws ArgumentError API.run_phasor_dae(bad_prob)

    if !AIMORA.solver_available()
        unavail_run = API.run_phasor_dae(prob)
        @test unavail_run isa AIMORA.SolverUnavailableResult
        @test unavail_run.operation == :run_phasor_dae
        @test unavail_run.required_capability == :phasor_dae_kernel
        unavail_lin = API.linearize_phasor_dae(prob)
        @test unavail_lin isa AIMORA.SolverUnavailableResult
        @test unavail_lin.required_capability == :phasor_dae_kernel
        unavail_batch = API.run_phasor_dae_batch([prob])
        @test unavail_batch isa AIMORA.SolverUnavailableResult
        @test unavail_batch.required_capability == :phasor_dae_kernel
    else
        @test :phasor_dae_kernel in getfield.(AIMORA.solver_capabilities(), :id)

        # Equilibrium remains flat with zero artificial settling
        res_eq = API.run_phasor_dae(prob)
        @test res_eq isa API.PhasorDAEResult
        @test res_eq.status === :converged
        @test API.intact(res_eq)
        @test API.current_result(prob, res_eq)
        @test !API.current_result(prob_diff_H, res_eq)
        @test maximum(abs.(res_eq.x_history[1, :] .- delta0)) < 1.0e-12
        @test maximum(abs.(res_eq.x_history[2, :] .- 1.0)) < 1.0e-12
        @test maximum(abs.(res_eq.y_history[1, :] .- 0.8)) < 1.0e-12

        # Exact descriptor linearization of SMIB matches analytical eigenvalues
        lin = API.linearize_phasor_dae(prob; time_s = 0.0, x = [delta0, 1.0], y = [0.8], z = [1.0])
        @test lin.index_one_nonsingular
        @test size(lin.A_reduced) == (2, 2)
        p_max = 1.05 / 0.4
        k_sync = p_max * cos(delta0)
        omega_s = 2.0 * pi * 60.0
        expected_A = [0.0 omega_s; -k_sync / (2.0 * 3.5) -2.0 / (2.0 * 3.5)]
        @test lin.A_reduced ≈ expected_A atol = 1.0e-12

        # Directed root localization on LimitedLagModel matches closed-form crossing time
        lag = API.LimitedLagModel(
            id = "LAG-1",
            time_constant_s = 0.5,
            gain = 2.0,
            u_base = 0.0,
            u_step = 1.0,
            step_time_s = 0.0,
            lower_limit = -0.5,
            upper_limit = 1.0,
        )
        # x(t) = 2 * (1 - exp(-t / 0.5)); hits 1.0 at t* = 0.5 * ln(2)
        t_hit_exact = 0.5 * log(2.0)
        prob_lag = API.PhasorDAEProblem(
            revision = "lag-root-v1",
            models = [lag],
            t_start_s = 0.0,
            t_stop_s = 0.8,
            x0 = [0.0],
            y0 = [0.0],
            settings = API.PhasorDAESettings(
                initial_step_s = 0.002,
                maximum_step_s = 0.01,
                adaptive = true,
                relative_tolerance = 1.0e-7,
                absolute_tolerance = 1.0e-9,
                root_time_tolerance_s = 1.0e-10,
            ),
        )
        res_lag = API.run_phasor_dae(prob_lag)
        @test res_lag.status === :converged
        hit_evs = filter(e -> e.id == "LAG-1.hit_upper", res_lag.events)
        @test length(hit_evs) == 1
        @test abs(hit_evs[1].time_s - t_hit_exact) < 5.0e-6
        @test abs(res_lag.x_history[1, end] - 1.0) < 1.0e-12
        @test abs(res_lag.y_history[1, end] - 1.0) < 1.0e-12
        @test res_lag.z_history[1, end] == 1.0

        # Checkpoint / cold restart parity with scheduled fault + clear events
        ev_fault = API.ScheduledDAEEvent(
            id = "apply_fault",
            time_s = 0.1,
            priority = 1,
            apply! = (x, y, z, t) -> (z[1] = 5.0; nothing),
        )
        ev_clear = API.ScheduledDAEEvent(
            id = "clear_fault",
            time_s = 0.2,
            priority = 1,
            apply! = (x, y, z, t) -> (z[1] = 1.25; nothing),
        )
        prob_ev = API.PhasorDAEProblem(
            revision = "smib-fault-v1",
            models = [smib],
            t_start_s = 0.0,
            t_stop_s = 0.6,
            x0 = [delta0, 1.0],
            y0 = [0.8],
            scheduled_events = [ev_fault, ev_clear],
            settings = API.PhasorDAESettings(
                initial_step_s = 0.005,
                maximum_step_s = 0.01,
                adaptive = true,
                relative_tolerance = 1.0e-7,
                absolute_tolerance = 1.0e-9,
            ),
        )
        res_full = API.run_phasor_dae(prob_ev)
        @test res_full.status === :converged
        @test length(res_full.events) == 2

        # Stop right at scheduled event t = 0.2, verify checkpoint, then cold restart to 0.6
        res_part1 = API.run_phasor_dae(prob_ev; stop_after_time_s = 0.2)
        @test res_part1.status === :converged
        @test API.verify_dae_checkpoint(res_part1.checkpoint)
        @test abs(res_part1.checkpoint.time_s - 0.2) < 1.0e-12
        res_part2 = API.run_phasor_dae(prob_ev; checkpoint = res_part1.checkpoint)
        @test res_part2.status === :converged
        @test maximum(abs.(res_part2.x_history[:, end] .- res_full.x_history[:, end])) < 1.0e-12
        @test maximum(abs.(res_part2.y_history[:, end] .- res_full.y_history[:, end])) < 1.0e-12

        # Tampered or mismatched checkpoint is rejected
        bad_cp = API.PhasorDAECheckpoint(
            res_part1.checkpoint.schema,
            res_part1.checkpoint.problem_signature,
            res_part1.checkpoint.time_s,
            res_part1.checkpoint.step_s,
            res_part1.checkpoint.x .+ 0.01,
            res_part1.checkpoint.y,
            res_part1.checkpoint.z,
            res_part1.checkpoint.f_prev,
            res_part1.checkpoint.xdot_prev,
            res_part1.checkpoint.h_prev,
            res_part1.checkpoint.has_prev_deriv,
            res_part1.checkpoint.post_event_be_remaining,
            res_part1.checkpoint.next_scheduled_idx,
            res_part1.checkpoint.accepted_steps,
            res_part1.checkpoint.rejected_steps,
            res_part1.checkpoint.digest_sha256,
        )
        @test !API.verify_dae_checkpoint(bad_cp)
        @test_throws ArgumentError API.run_phasor_dae(prob_ev; checkpoint = bad_cp)
        @test_throws ArgumentError API.run_phasor_dae(prob_diff_H; checkpoint = res_part1.checkpoint)

        # Deterministic batch execution
        batch1 = API.run_phasor_dae_batch([prob, prob_ev])
        batch2 = API.run_phasor_dae_batch([prob, prob_ev])
        @test batch1.all_converged
        @test batch1.batch_digest_sha256 == batch2.batch_digest_sha256
    end
end
