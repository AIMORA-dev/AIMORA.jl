@testset "continuation power flow and voltage stability contract" begin
    PF = AIMORA.BalancedPowerFlow
    VS = AIMORA.VoltageStabilityStudy

    # Simple 2-bus radial test network: E = 1.0 pu, X = 0.25 pu, P0 = 40 MW, Q0 = 10 MVAr (base 100 MVA)
    pf2 = PF.BalancedPowerFlowCase(
        revision = "vs-unit-2bus-v1",
        base_mva = 100.0,
        buses = [
            PF.BalancedBus(id = "B1", nominal_kv = 230.0, bus_type = :slack, v_init_pu = 1.0),
            PF.BalancedBus(id = "B2", nominal_kv = 230.0, bus_type = :pq, v_init_pu = 1.0),
        ],
        generators = [
            PF.BalancedGenerator(id = "G1", bus = "B1", p_mw = 40.0, v_setpoint_pu = 1.0),
        ],
        loads = [
            PF.BalancedLoad(id = "L2", bus = "B2", p_mw = 40.0, q_mvar = 10.0),
        ],
        branches = [
            PF.BalancedBranch(id = "BR12", from_bus = "B1", to_bus = "B2", r_pu = 0.0, x_pu = 0.25),
        ],
    )

    dir = VS.CPFDirectionSpec(bus_load_p_mw = Dict("B2" => 100.0), bus_load_q_mvar = Dict("B2" => 25.0))
    st = VS.CPFSettings(step_size = 0.05, trace_lower_branch = true)
    @test isempty(VS.validate_cpf_inputs(pf2, dir, st))

    # Validation refuses zero direction and unknown bus
    @test !isempty(VS.validate_cpf_inputs(pf2, VS.CPFDirectionSpec(proportional_base_load = false), st))
    @test !isempty(VS.validate_cpf_inputs(pf2, VS.CPFDirectionSpec(bus_load_p_mw = Dict("B99" => 10.0)), st))

    # Effective signature changes with direction/settings
    sig1 = VS.cpf_case_signature(pf2, dir, st)
    sig2 = VS.cpf_case_signature(pf2, VS.CPFDirectionSpec(bus_load_p_mw = Dict("B2" => 120.0)), st)
    @test sig1 != sig2

    if !AIMORA.solver_available()
        @test VS.run_continuation_power_flow(pf2; direction = dir, settings = st) isa AIMORA.SolverUnavailableResult
        @test VS.run_qv_curve(pf2, "B2") isa AIMORA.SolverUnavailableResult
    else
        op2 = PF.run_balanced_power_flow(pf2)
        @test op2.status === :converged

        # Exact analytical lossless 2-bus nose point for P(lam) = 0.4 + lam, Q(lam) = 0.1 + 0.25*lam, X = 0.25, E = 1.0:
        # P_max_total = E^2 / (2 X) * (sqrt(1 + tanphi^2) - tanphi) / ... (constant PF tanphi = 0.25)
        tanphi = 0.25
        p_nose_exact_pu = (1.0 / (2.0 * 0.25)) * (sqrt(1.0 + tanphi^2) - tanphi) / (1.0 + tanphi^2) * (1.0 + tanphi^2) # = 1/(2X*(sqrt(1+t^2)+t))
        p_nose_exact_mw = 100.0 / (2.0 * 0.25 * (sqrt(1.0 + tanphi^2) + tanphi))

        cpf = VS.run_continuation_power_flow(pf2; direction = dir, settings = st)
        @test cpf.status === :converged
        @test cpf.limiting_event === :saddle_node_bifurcation
        @test abs(cpf.p_load_max_mw - p_nose_exact_mw) < 1.0e-5
        @test any(p -> p.branch === :lower, cpf.points)

        qv = VS.run_qv_curve(pf2, "B2")
        @test qv.status === :converged
        @test qv.stable_at_base
        @test qv.q_margin_mvar > 50.0

        vq = VS.run_vq_modal_analysis(pf2, op2)
        @test vq.status === :converged
        @test vq.static_vq_stable
        @test vq.min_eigenvalue > 0.0
        @test vq.weakest_bus_id == "B2"

        # Stale operating point strictly refused
        pf2_mut = PF.BalancedPowerFlowCase(
            revision = "vs-unit-2bus-v1", base_mva = 100.0,
            buses = pf2.buses, generators = pf2.generators,
            loads = [PF.BalancedLoad(id = "L2", bus = "B2", p_mw = 55.0, q_mvar = 10.0)],
            branches = pf2.branches,
        )
        @test_throws ArgumentError VS.run_vq_modal_analysis(pf2_mut, op2)

        assess = VS.assess_voltage_stability(pf2, op2; direction = dir, cpf_settings = st)
        @test assess.overall_conclusion === :static_stable
        @test assess.limiting_mechanism === :saddle_node_bifurcation
    end
end
