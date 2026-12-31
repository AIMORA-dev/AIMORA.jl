@testset "network reduction and equivalents contract" begin
    PF = AIMORA.BalancedPowerFlow
    RMS = AIMORA.RMSDynamics
    NR = AIMORA.NetworkReductionStudy

    pf4 = PF.BalancedPowerFlowCase(
        revision = "nr-contract-4bus-v1",
        base_mva = 100.0,
        buses = [
            PF.BalancedBus(id = "B1", nominal_kv = 230.0, bus_type = :slack, v_init_pu = 1.02),
            PF.BalancedBus(id = "B2", nominal_kv = 230.0, bus_type = :pq,    v_init_pu = 1.00),
            PF.BalancedBus(id = "B3", nominal_kv = 230.0, bus_type = :pq,    v_init_pu = 1.00),
            PF.BalancedBus(id = "B4", nominal_kv = 230.0, bus_type = :pv,    v_init_pu = 1.01),
        ],
        generators = [
            PF.BalancedGenerator(id = "G1", bus = "B1", p_mw = 60.0, v_setpoint_pu = 1.02),
            PF.BalancedGenerator(id = "G4", bus = "B4", p_mw = 50.0, v_setpoint_pu = 1.01, q_min_mvar = -40.0, q_max_mvar = 60.0),
        ],
        loads = [
            PF.BalancedLoad(id = "L2", bus = "B2", p_mw = 50.0, q_mvar = 15.0),
            PF.BalancedLoad(id = "L3", bus = "B3", p_mw = 60.0, q_mvar = 18.0),
        ],
        branches = [
            PF.BalancedBranch(id = "L12", from_bus = "B1", to_bus = "B2", r_pu = 0.01, x_pu = 0.08, b_ch_pu = 0.02),
            PF.BalancedBranch(id = "L23", from_bus = "B2", to_bus = "B3", r_pu = 0.015, x_pu = 0.10, b_ch_pu = 0.02),
            PF.BalancedBranch(id = "L34", from_bus = "B3", to_bus = "B4", r_pu = 0.01, x_pu = 0.09, b_ch_pu = 0.02),
            PF.BalancedBranch(id = "L13", from_bus = "B1", to_bus = "B3", r_pu = 0.02, x_pu = 0.14, b_ch_pu = 0.01),
        ],
    )

    @test_throws ArgumentError NR.StaticReductionSettings(method = :invalid)
    @test_throws ArgumentError NR.DynamicReductionSettings(coherency_method = :invalid)
    @test_throws ArgumentError NR.FrequencyDependentReductionSettings(f_min_hz = 100.0, f_max_hz = 50.0)
    @test_throws ArgumentError NR.MeasurementEquivalentSettings(method = :invalid)

    if !AIMORA.solver_available()
        r_fd = NR.run_frequency_dependent_reduction(pf4, ["B1", "B2"])
        @test r_fd isa AIMORA.SolverUnavailableResult
        @test r_fd.required_capability === :network_reduction
        r_m = NR.fit_measurement_network_equivalent(
            ["B1"];
            v_snapshots_pu = ComplexF64[1.0 0.98 1.02],
            i_snapshots_pu = ComplexF64[0.5 0.6 0.4],
        )
        @test r_m isa AIMORA.SolverUnavailableResult
        @test r_m.required_capability === :network_reduction
    else
        op4 = PF.run_balanced_power_flow(pf4)
        @test op4.status === :converged

        # Static Kron, Ward, Extended Ward, REI
        for m in (:kron, :ward, :extended_ward, :rei)
            res = NR.run_static_network_reduction(pf4, op4, ["B1", "B2"]; settings = NR.StaticReductionSettings(method = m))
            @test res.status === :converged
            @test res.validity.base_case_voltage_error_pu < 1.0e-9
            @test res.validity.passive
            @test res.reduced_case !== nothing
        end

        # Adverse: empty / full / duplicate / stale operating point
        @test_throws ArgumentError NR.run_static_network_reduction(pf4, op4, String[])
        @test_throws ArgumentError NR.run_static_network_reduction(pf4, op4, ["B1", "B2", "B3", "B4"])
        pf4_mod = PF.BalancedPowerFlowCase(
            revision = pf4.revision, base_mva = pf4.base_mva,
            buses = pf4.buses, generators = pf4.generators,
            loads = [PF.BalancedLoad(id = "L2", bus = "B2", p_mw = 55.0, q_mvar = 15.0), pf4.loads[2]],
            branches = pf4.branches,
        )
        @test_throws ArgumentError NR.run_static_network_reduction(pf4_mod, op4, ["B1", "B2"])

        # Frequency-dependent multi-port rational equivalent
        fd = NR.run_frequency_dependent_reduction(
            pf4, ["B1", "B2"];
            settings = NR.FrequencyDependentReductionSettings(f_min_hz = 20.0, f_max_hz = 500.0, num_frequencies = 40, num_poles = 4),
        )
        @test fd.status === :converged
        @test fd.validity.stable
        @test fd.validity.passive
        @test fd.max_rel_frobenius_error < 1.0e-2

        # Measurement-fitted Thevenin/Norton equivalent + rank-deficient refusal
        Y_true = ComplexF64[1.5 - 6.0im]
        I_n_true = ComplexF64[0.8 - 0.3im]
        Vs = ComplexF64[1.00 + 0.0im 0.96 - 0.04im 1.03 + 0.02im 0.92 - 0.08im]
        Is = I_n_true .- Y_true * Vs
        mf = NR.fit_measurement_network_equivalent(["B1"]; v_snapshots_pu = Vs, i_snapshots_pu = Is)
        @test mf.status === :converged
        @test abs(mf.y_norton_pu[1, 1] - Y_true[1, 1]) < 1.0e-11
        @test abs(mf.i_norton_pu[1] - I_n_true[1]) < 1.0e-11

        Vs_const = fill(ComplexF64(1.0 + 0.0im), 1, 4)
        Is_const = fill(ComplexF64(0.5 - 0.1im), 1, 4)
        mf_bad = NR.fit_measurement_network_equivalent(["B1"]; v_snapshots_pu = Vs_const, i_snapshots_pu = Is_const)
        @test mf_bad.status === :insufficient_excitation

        # Dynamic coherency reduction contract
        rms4 = RMS.RMSDynamicsCase(
            revision = "nr-contract-rms-v1",
            power_flow_case = pf4,
            machines = [
                RMS.RMSSynchronousMachineSpec(id = "G1", generator_id = "G1", bus = "B1", model = :classical, mva_base = 100.0, h_s = 5.0, xdp_pu = 0.25),
                RMS.RMSSynchronousMachineSpec(id = "G4", generator_id = "G4", bus = "B4", model = :classical, mva_base = 100.0, h_s = 4.0, xdp_pu = 0.30),
            ],
            t_stop_s = 0.5,
        )
        dr = NR.run_dynamic_coherency_reduction(rms4, op4, ["B1", "B2"])
        @test dr.status === :converged
        @test abs(dr.kinetic_energy_error_mws) < 1.0e-10
        @test dr.reduced_rms_case !== nothing
    end
end
