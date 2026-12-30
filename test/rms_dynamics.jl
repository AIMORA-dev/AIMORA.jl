@testset "RMS dynamic initialization and transient stability contract" begin
    PF = AIMORA.BalancedPowerFlow
    RMS = AIMORA.RMSDynamics

    # 3-bus 2-machine test network for unit tests
    pf_case = PF.BalancedPowerFlowCase(
        revision = "rms-unit-3bus-v1",
        base_mva = 100.0,
        frequency_hz = 60.0,
        buses = [
            PF.BalancedBus(id = "B1", nominal_kv = 230.0, bus_type = :slack, v_init_pu = 1.04),
            PF.BalancedBus(id = "B2", nominal_kv = 230.0, bus_type = :pv, v_init_pu = 1.02),
            PF.BalancedBus(id = "B3", nominal_kv = 230.0, bus_type = :pq, v_init_pu = 1.00),
        ],
        generators = [
            PF.BalancedGenerator(id = "G1", bus = "B1", p_mw = 100.0, v_setpoint_pu = 1.04, slack_weight = 1.0),
            PF.BalancedGenerator(id = "G2", bus = "B2", p_mw = 80.0, v_setpoint_pu = 1.02),
        ],
        loads = [
            PF.BalancedLoad(id = "L3", bus = "B3", p_mw = 160.0, q_mvar = 40.0, zip_z_p = 0.3, zip_i_p = 0.3, zip_p_p = 0.4),
        ],
        branches = [
            PF.BalancedBranch(id = "T13", from_bus = "B1", to_bus = "B3", r_pu = 0.01, x_pu = 0.10, b_ch_pu = 0.04),
            PF.BalancedBranch(id = "T23", from_bus = "B2", to_bus = "B3", r_pu = 0.012, x_pu = 0.12, b_ch_pu = 0.04),
            PF.BalancedBranch(id = "T12", from_bus = "B1", to_bus = "B2", r_pu = 0.015, x_pu = 0.15, b_ch_pu = 0.02),
        ],
    )

    m1 = RMS.RMSSynchronousMachineSpec(
        id = "M1",
        generator_id = "G1",
        bus = "B1",
        model = :subtransient,
        mva_base = 150.0,
        h_s = 5.0,
        d_pu = 2.0,
        exciter = RMS.RMSExciterSpec(kind = :ieee_st1a, ka = 50.0, ta_s = 0.05, tr_s = 0.015),
        governor = RMS.RMSGovernorSpec(kind = :tgov1, droop_r = 0.05, t1_s = 0.2, t2_s = 1.0, t3_s = 5.0),
        pss = RMS.RMSPSSSpec(kind = :pss1a, ks = 8.0),
    )
    m2 = RMS.RMSSynchronousMachineSpec(
        id = "M2",
        generator_id = "G2",
        bus = "B2",
        model = :two_axis,
        mva_base = 120.0,
        h_s = 4.0,
        d_pu = 2.0,
        exciter = RMS.RMSExciterSpec(kind = :ieee_st1a, ka = 40.0),
        governor = RMS.RMSGovernorSpec(kind = :tgov1, droop_r = 0.05),
    )
    mot = RMS.RMSInductionMotorSpec(id = "MOT3", bus = "B3", mva_base = 40.0, p_mw = 25.0, h_s = 0.8)

    rms_case = RMS.RMSDynamicsCase(
        revision = "rms-unit-v1",
        power_flow_case = pf_case,
        machines = [m1, m2],
        motors = [mot],
        t_start_s = 0.0,
        t_stop_s = 0.5,
    )
    @test isempty(RMS.validate_rms_case(rms_case))

    # Validation catches bad references
    bad_case = RMS.RMSDynamicsCase(
        revision = "bad-v1",
        power_flow_case = pf_case,
        machines = [RMS.RMSSynchronousMachineSpec(id = "MX", generator_id = "NO_GEN", bus = "NO_BUS")],
    )
    errs = RMS.validate_rms_case(bad_case)
    @test any(e -> occursin("unknown bus", e), errs)
    @test any(e -> occursin("unknown generator_id", e), errs)

    if !AIMORA.solver_available()
        @test PF.run_balanced_power_flow(pf_case) isa AIMORA.SolverUnavailableResult
    else
        @test :rms_dynamics in getfield.(AIMORA.solver_capabilities(), :id)
        op = PF.run_balanced_power_flow(pf_case)
        @test op.status === :converged

        # Consistent dynamic initialization with zero artificial settling
        init = RMS.initialize_rms_dynamics(rms_case, op)
        @test init.valid
        @test init.max_initial_differential_residual < 1.0e-11
        @test init.max_initial_algebraic_residual < 1.0e-11
        @test init.initial_kinetic_energy_mws ≈ 5.0 * 150.0 + 4.0 * 120.0

        # Stale operating point rejection (mutating load without re-solving PF)
        pf_mut = PF.BalancedPowerFlowCase(
            revision = pf_case.revision,
            base_mva = pf_case.base_mva,
            frequency_hz = pf_case.frequency_hz,
            buses = pf_case.buses,
            generators = pf_case.generators,
            loads = [PF.BalancedLoad(id = "L3", bus = "B3", p_mw = 180.0, q_mvar = 40.0)],
            branches = pf_case.branches,
        )
        rms_stale = RMS.RMSDynamicsCase(revision = "stale-v1", power_flow_case = pf_mut, machines = [m1, m2])
        @test_throws ArgumentError RMS.initialize_rms_dynamics(rms_stale, op)

        # Flat-run equilibrium (zero artificial settling)
        res_flat = RMS.run_rms_dynamics(rms_case, op)
        @test res_flat.status === :converged
        @test res_flat.stable
        @test maximum(abs.(res_flat.machine_omega_pu .- 1.0)) < 1.0e-9
        @test maximum(abs.(res_flat.coi_frequency_hz .- 60.0)) < 1.0e-7

        # Three-phase bus fault + clear + branch trip
        fault_case = RMS.RMSDynamicsCase(
            revision = "rms-unit-fault-v1",
            power_flow_case = pf_case,
            machines = [m1, m2],
            motors = [mot],
            events = [
                RMS.RMSEventSpec(id = "f_b3", time_s = 0.05, kind = :bus_fault, target_id = "B3", r_fault_pu = 1.0e-3),
                RMS.RMSEventSpec(id = "c_b3", time_s = 0.12, kind = :clear_fault, target_id = "B3"),
                RMS.RMSEventSpec(id = "trip_12", time_s = 0.12, kind = :branch_trip, target_id = "T12", priority = 2),
            ],
            t_start_s = 0.0,
            t_stop_s = 0.8,
        )
        res_flt = RMS.run_rms_dynamics(fault_case, op)
        @test res_flt.status === :converged
        @test res_flt.min_bus_voltage_pu < 0.15
        @test length(res_flt.events) == 3

        # Descriptor linearization at equilibrium
        lin = RMS.linearize_rms_dynamics(rms_case, op)
        @test lin.index_one_nonsingular
        @test size(lin.A_reduced, 1) == length(init.x0)

        # Cold restart parity
        p1 = RMS.run_rms_dynamics(fault_case, op; stop_after_time_s = 0.12)
        p2 = RMS.run_rms_dynamics(fault_case, op; checkpoint = p1.checkpoint)
        @test maximum(abs.(p2.machine_delta_rad[:, end] .- res_flt.machine_delta_rad[:, end])) < 1.0e-12
    end
end
