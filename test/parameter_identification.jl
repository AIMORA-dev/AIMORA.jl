@testset "dynamic parameter identification and uncertainty contract" begin
    PI = AIMORA.ParameterIdentificationStudy

    @test_throws ArgumentError PI.ParameterSpec(name = "", initial = 1.0)
    @test_throws ArgumentError PI.ParameterSpec(name = "H", initial = 10.0, lower = 1.0, upper = 5.0)
    @test_throws ArgumentError PI.ParameterSpec(name = "H", initial = 3.0, lower = 5.0, upper = 2.0)
    @test_throws ArgumentError PI.ParameterIdentificationSettings(model_family = :unknown)

    t = collect(0.0:0.01:1.0)
    y = reshape(sin.(2.0 .* pi .* t), 1, :)
    obs = PI.EventObservation(id = "ev1", domain = :waveform, time_s = t, channels = y, channel_sigmas = [0.01])
    params = [PI.ParameterSpec(name = "R", initial = 0.5, lower = 0.01, upper = 5.0)]

    if !AIMORA.solver_available()
        r = PI.run_parameter_identification(params, [obs]; settings = PI.ParameterIdentificationSettings(model_family = :custom_simulator), simulator = (th, o) -> th[1] .* o.channels)
        @test r isa AIMORA.SolverUnavailableResult
        @test r.required_capability === :parameter_identification
        al = PI.align_event_observations([obs])
        @test al isa AIMORA.SolverUnavailableResult
        @test al.required_capability === :parameter_identification
    else
        # 1. Exact recovery with custom simulator + held-out validation + uncertainty
        u1 = cos.(3.0 .* t)
        u2 = sin.(5.0 .* t)
        y1 = reshape(2.4 .* u1 .+ 1.2 .* u2, 1, :)
        y2 = reshape(2.4 .* (0.5 .* u1) .+ 1.2 .* (1.5 .* u2), 1, :)
        o1 = PI.EventObservation(id = "tr1", domain = :phasor, time_s = t, channels = y1, channel_sigmas = [0.01], input_signals = Dict("u1" => u1, "u2" => u2))
        o2 = PI.EventObservation(id = "ho1", domain = :phasor, time_s = t, channels = y2, channel_sigmas = [0.01], is_held_out = true, input_signals = Dict("u1" => 0.5 .* u1, "u2" => 1.5 .* u2))
        ps = [
            PI.ParameterSpec(name = "a", initial = 1.0, lower = 0.0, upper = 10.0),
            PI.ParameterSpec(name = "b", initial = 0.5, lower = 0.0, upper = 10.0),
        ]
        sim(th, o) = reshape(th[1] .* o.input_signals["u1"] .+ th[2] .* o.input_signals["u2"], 1, :)
        res = PI.run_parameter_identification(ps, [o1, o2]; settings = PI.ParameterIdentificationSettings(model_family = :custom_simulator), simulator = sim)
        @test res.status === :converged
        @test abs(res.parameter_dict["a"] - 2.4) < 1.0e-7
        @test abs(res.parameter_dict["b"] - 1.2) < 1.0e-7
        @test res.identifiability.identifiable_rank == 2
        @test length(res.held_out_results) == 1
        @test res.held_out_mean_rmse < 1.0e-7

        # 2. Structural unidentifiability detection (a + b only observable as sum)
        sim_col(th, o) = reshape((th[1] + th[2]) .* o.input_signals["u1"], 1, :)
        res_u = PI.run_parameter_identification(ps, [o1]; settings = PI.ParameterIdentificationSettings(model_family = :custom_simulator), simulator = sim_col)
        @test res_u.status === :unidentifiable
        @test res_u.identifiability.identifiable_rank == 1

        # 3. Physical box bound enforcement
        ps_box = [
            PI.ParameterSpec(name = "a", initial = 1.0, lower = 0.0, upper = 1.8),
            PI.ParameterSpec(name = "b", initial = 0.5, lower = 0.0, upper = 10.0),
        ]
        res_b = PI.run_parameter_identification(ps_box, [o1]; settings = PI.ParameterIdentificationSettings(model_family = :custom_simulator), simulator = sim)
        @test res_b.parameter_dict["a"] <= 1.8 + 1.0e-12
        @test res_b.identifiability.at_bound[1] === :upper
    end
end
