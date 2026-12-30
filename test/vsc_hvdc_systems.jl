using Test
using AIMORA

function _hvdc_test_vsc_params(;
    frequency_hz::Float64=50.0,
    fixed_step_s::Float64=5.0e-6,
    carrier_frequency_hz::Float64=5.0e3,
    dc_voltage_v::Float64=800.0,
)
    core = AIMORA.StudyCore
    vsc = AIMORA.SwitchDetailedVSC
    prov = core.ParameterProvenance(
        "AIMORA generic switching-detailed VSC-HVDC",
        "SI",
        "identity",
        "synthetic bounded parameters",
        "finite VSC-HVDC EMT domain",
        core.PhysicalModelParameter,
    )
    return vsc.ExtendedVSCParameters(
        controller=vsc.ExtendedVSCControlParameters(
            control_period_s=50.0e-6,
            control_delay_s=fixed_step_s,
            provenance=prov,
        ),
        filter=vsc.ExtendedVSCFilterParameters(
            family=vsc.SeriesLFilter,
            converter_resistance_ohm=0.12,
            converter_inductance_h=2.5e-3,
            provenance=prov,
        ),
        wire_form=vsc.ThreeWireForm,
        protection=vsc.ExtendedVSCProtectionParameters(
            ac_overcurrent_a=600.0,
            dc_undervoltage_v=300.0,
            dc_overvoltage_v=1_400.0,
            minimum_phase_rms_voltage_v=80.0,
            maximum_phase_rms_voltage_v=500.0,
            provenance=prov,
        ),
        scenario=vsc.ExtendedVSCScenarioParameters(
            negative_sequence_voltage_ratio=0.0,
            harmonic_orders=(),
            harmonic_voltage_ratios=(),
            fault_start_s=0.1e-3,
            fault_end_s=0.2e-3,
            fault_voltage_factor=1.0,
            dc_sag_start_s=0.3e-3,
            dc_sag_end_s=0.4e-3,
            dc_sag_factor=1.0,
            block_time_s=0.5e-3,
            restart_time_s=0.6e-3,
            island_start_s=0.7e-3,
            reconnect_time_s=0.8e-3,
            end_time_s=20.0e-3,
            provenance=prov,
        ),
        frequency_hz=frequency_hz,
        rated_power_va=60_000.0,
        grid_line_line_rms_v=400.0,
        grid_source_resistance_ohm=0.20,
        grid_load_resistance_ohm=18.0,
        dc_source_voltage_v=dc_voltage_v,
        dc_source_resistance_ohm=0.50,
        dc_link_capacitance_f=5.0e-3,
        current_limit_a=300.0,
        carrier_frequency_hz=carrier_frequency_hz,
        scheduler_tick_s=fixed_step_s,
        timestep_s=fixed_step_s,
        commutation_dead_time_s=fixed_step_s,
        minimum_gate_pulse_width_s=fixed_step_s,
    ), prov
end

function _hvdc_test_semiconductor(prov)
    return AIMORA.ConverterSystems.DetailedConverterSemiconductorParameters(;
        controlled_on_conductance_s=20.0,
        freewheel_on_conductance_s=20.0,
        recovered_charge_lifetime_s=100.0e-6,
        turn_off_tail_time_s=100.0e-6,
        switching_energy_current_domain_maximum_a=20_000.0,
        switching_energy_blocking_voltage_domain_maximum_v=1_200.0,
        thermal_resistance_k_per_w=(0.001, 0.004),
        provenance=prov,
    )
end

@testset "Point-to-Point and Multiterminal VSC-HVDC Systems" begin
    HV = AIMORA.VSCHVDCSystems
    p50, prov = _hvdc_test_vsc_params(; frequency_hz=50.0)
    p60, _ = _hvdc_test_vsc_params(; frequency_hz=60.0)
    semi = _hvdc_test_semiconductor(prov)

    # 1. Point-to-point Symmetric Monopole (asynchronous 50 Hz <-> 60 Hz)
    t1_p2p = HV.VSCHVDCTerminalSpec(
        identity=:rectifier_50hz,
        vsc_parameters=p50,
        control_mode=HV.DCVoltageRegulatingTerminal,
        dc_voltage_reference_v=800.0,
        ac_frequency_hz=50.0,
    )
    t2_p2p = HV.VSCHVDCTerminalSpec(
        identity=:inverter_60hz,
        vsc_parameters=p60,
        control_mode=HV.ActivePowerControlTerminal,
        active_power_reference_w=-12.0e3, # exports 12 kW from DC to 60 Hz AC grid
        reactive_power_reference_var=2.0e3,
        dc_voltage_reference_v=800.0,
        ac_frequency_hz=60.0,
    )
    line_p2p = HV.DCLineSegmentSpec(
        identity=:cable_12,
        from_terminal=1,
        to_terminal=2,
        resistance_ohm=0.50,
        inductance_h=3.0e-3,
        shunt_capacitance_f=6.0e-6,
        breaker_technology=HV.HybridDCBreaker,
    )
    study_p2p = HV.SwitchingDetailedVSCHVDCStudy(
        identity=:p2p_symmetric_monopole,
        pole_topology=HV.SymmetricMonopoleHVDC,
        terminals=[t1_p2p, t2_p2p],
        dc_lines=[line_p2p],
        detailed_semiconductor=semi,
        nominal_dc_voltage_v=800.0,
        stop_time_s=0.6e-3,
    )

    # 2. Point-to-point Bipole with Metallic Return (pole-to-pole 1600 V = +/- 800 V)
    t1_bi = HV.VSCHVDCTerminalSpec(
        identity=:bipole_rectifier_50hz,
        vsc_parameters=p50,
        control_mode=HV.DCVoltageRegulatingTerminal,
        dc_voltage_reference_v=1600.0,
        ac_frequency_hz=50.0,
    )
    t2_bi = HV.VSCHVDCTerminalSpec(
        identity=:bipole_inverter_60hz,
        vsc_parameters=p60,
        control_mode=HV.ActivePowerControlTerminal,
        active_power_reference_w=-16.0e3,
        reactive_power_reference_var=2.0e3,
        dc_voltage_reference_v=1600.0,
        ac_frequency_hz=60.0,
    )
    study_bipole = HV.SwitchingDetailedVSCHVDCStudy(
        identity=:p2p_bipole_metallic_return,
        pole_topology=HV.BipoleMetallicReturnHVDC,
        terminals=[t1_bi, t2_bi],
        dc_lines=[line_p2p],
        detailed_semiconductor=semi,
        nominal_dc_voltage_v=1600.0,
        stop_time_s=0.5e-3,
    )

    # 3. 3-Terminal Multiterminal VSC-HVDC Grid with Droop, DC Fault, Selective Breaker, Chopper & Block/Deblock
    t_mt1 = HV.VSCHVDCTerminalSpec(
        identity=:mt_station_1,
        vsc_parameters=p50,
        control_mode=HV.DCVoltageDroopTerminal,
        active_power_reference_w=10.0e3,
        dc_voltage_reference_v=800.0,
        dc_droop_gain_w_per_v=200.0,
        dc_smoothing_reactor_h=0.8e-3,
        block_time_s=0.35e-3,
        deblock_time_s=0.45e-3,
    )
    t_mt2 = HV.VSCHVDCTerminalSpec(
        identity=:mt_station_2,
        vsc_parameters=p50,
        control_mode=HV.DCVoltageDroopTerminal,
        active_power_reference_w=-6.0e3,
        dc_voltage_reference_v=800.0,
        dc_droop_gain_w_per_v=200.0,
        dc_smoothing_reactor_h=0.8e-3,
    )
    t_mt3 = HV.VSCHVDCTerminalSpec(
        identity=:mt_station_3,
        vsc_parameters=p60,
        control_mode=HV.ActivePowerControlTerminal,
        active_power_reference_w=-4.0e3,
        dc_voltage_reference_v=800.0,
        ac_frequency_hz=60.0,
    )
    l_mt12 = HV.DCLineSegmentSpec(
        identity=:dc_line_12,
        from_terminal=1,
        to_terminal=2,
        resistance_ohm=0.25,
        inductance_h=0.8e-3,
        current_limiting_inductance_h=0.4e-3,
        breaker_technology=HV.SolidStateDCBreaker,
        breaker_opening_delay_s=40.0e-6,
        breaker_overcurrent_trip_a=15.0,
    )
    l_mt23 = HV.DCLineSegmentSpec(
        identity=:dc_line_23,
        from_terminal=2,
        to_terminal=3,
        resistance_ohm=0.55,
        inductance_h=3.0e-3,
        breaker_technology=HV.MechanicalDCBreaker,
        breaker_overcurrent_trip_a=500.0,
    )
    chopper_1 = HV.DCChopperSpec(
        terminal_index=1,
        turn_on_voltage_v=790.0, # deliberately engages during initial transient to verify chopper dissipation
        turn_off_voltage_v=760.0,
        braking_resistance_ohm=12.0,
    )
    dc_fault_1 = HV.DCFaultSpec(
        target_terminal=1,
        fault_time_s=0.10e-3,
        clear_time_s=0.32e-3,
        fault_resistance_ohm=0.25,
        pole_to_pole=true,
    )
    study_mt3 = HV.SwitchingDetailedVSCHVDCStudy(
        identity=:multiterminal_3station_dc_grid,
        pole_topology=HV.SymmetricMonopoleHVDC,
        terminals=[t_mt1, t_mt2, t_mt3],
        dc_lines=[l_mt12, l_mt23],
        choppers=[chopper_1],
        dc_fault=dc_fault_1,
        detailed_semiconductor=semi,
        nominal_dc_voltage_v=800.0,
        stop_time_s=0.55e-3,
    )

    @testset "Public contracts, topology refusals, analytical DC-grid power flow, and auto-init" begin
        # Disconnected DC graph refusal
        @test_throws ArgumentError HV.SwitchingDetailedVSCHVDCStudy(
            terminals=[t_mt1, t_mt2, t_mt3],
            dc_lines=[l_mt12],
            detailed_semiconductor=semi,
        )
        # No DC-voltage/droop regulating terminal refusal
        @test_throws ArgumentError HV.SwitchingDetailedVSCHVDCStudy(
            terminals=[t2_p2p, t_mt3],
            dc_lines=[line_p2p],
            detailed_semiconductor=semi,
        )
        @test_throws ArgumentError HV.DCChopperSpec(turn_on_voltage_v=700.0, turn_off_voltage_v=750.0)

        # Readiness & valve inventory
        r_p2p = HV.vsc_hvdc_readiness(study_p2p)
        @test r_p2p.terminal_count == 2 && r_p2p.valve_count == 24 && !r_p2p.multiterminal
        r_bi = HV.vsc_hvdc_readiness(study_bipole)
        @test r_bi.pole_topology === HV.BipoleMetallicReturnHVDC && r_bi.valve_count == 48
        r_mt = HV.vsc_hvdc_readiness(study_mt3)
        @test r_mt.terminal_count == 3 && r_mt.valve_count == 36 && r_mt.multiterminal
        @test length(HV.vsc_hvdc_signature(study_mt3)) == 64

        # Independent analytical DC power-flow solver (2-terminal & 3-terminal droop grid)
        pf_p2p = HV.analytical_vsc_hvdc_dc_power_flow_reference(study_p2p)
        @test isapprox(pf_p2p.terminal_dc_voltage_v[1], 800.0; atol=1.0e-12)
        @test pf_p2p.terminal_dc_voltage_v[2] < 800.0 # power flows from terminal 1 -> terminal 2
        @test pf_p2p.dc_line_current_a[1] > 14.0
        @test pf_p2p.total_dc_loss_w > 0.0
        @test pf_p2p.power_balance_residual_w < 1.0e-10

        pf_mt = HV.analytical_vsc_hvdc_dc_power_flow_reference(study_mt3)
        @test pf_mt.terminal_dc_power_w[1] > 0.0 # station 1 injects into DC grid
        @test pf_mt.terminal_dc_power_w[3] < 0.0 # station 3 exports
        @test pf_mt.power_balance_residual_w < 1.0e-10

        flt_ref = HV.analytical_vsc_hvdc_fault_and_breaker_reference(study_mt3)
        @test flt_ref.initial_fault_didt_a_per_s > 1.0e5
        @test flt_ref.fastest_breaker_opening_delay_s == 40.0e-6
        @test flt_ref.chopper_peak_power_w > 50.0e3

        # Automatic initialization strategy selection & state-role discovery
        for s in (study_p2p, study_bipole, study_mt3)
            @test AIMORA.periodic_initialization_supported(s)
            sel = AIMORA.select_initialization_strategy(s)
            @test sel.selected_strategy === AIMORA.PeriodicInitialization
            @test !sel.override_applied
            sel_tr = AIMORA.select_initialization_strategy(s; strategy=AIMORA.TransientInitialization)
            @test sel_tr.selected_strategy === AIMORA.TransientInitialization && sel_tr.override_applied
            roles = AIMORA.discover_model_state_roles(s)
            @test sum(g.dimension for g in roles.differential_groups) >= 8
            @test !isempty(roles.discrete_switching_owners)
        end

        if !AIMORA.solver_available()
            @test AIMORA.initialize_model(study_p2p) isa AIMORA.SolverUnavailableResult
            @test AIMORA.initialize_model(study_mt3) isa AIMORA.SolverUnavailableResult
        end
    end

    if AIMORA.solver_available()
        E = AIMORA.EMTStudy

        @testset "Point-to-point asynchronous 50/60 Hz symmetric monopole VSC-HVDC and cold restart" begin
            init_p2p = AIMORA.initialize_model(study_p2p; periodic_warmup_steps=10)
            @test init_p2p.report.status === :warmup_only
            @test ismissing(init_p2p.report.converged)
            @test !init_p2p.report.periodic_equilibrium_verified
            @test init_p2p.report.last_kcl_residual_a <= 1.0e-5
            ig = init_p2p.prepared
            tr1 = E.run_vsc_hvdc_system!(ig; stop_time_s=0.35e-3)
            @test maximum(abs, tr1.kcl_residual_a) <= 1.0e-6
            @test all(v -> 650.0 < v < 950.0, tr1.terminal_dc_voltage_v)
            @test all(isfinite, tr1.energy_balance_residual_j)

            # Verify each terminal controller ran strictly on its own sampled control period (not every EMT step)
            for (ti, term) in enumerate(study_p2p.terminals)
                ctrl_steps = max(1, round(Int, term.vsc_parameters.controller.control_period_s / ig.timestep_s))
                expected_updates = div(ig.accepted_step_index - 1, ctrl_steps) + 1
                @test ig.runtime.controllers[ti].control_update_count == expected_updates
                @test ig.runtime.controllers[ti].control_update_count < ig.accepted_step_index
            end

            mktempdir() do dir
                ckpt = joinpath(dir, "hvdc_p2p.ckpt")
                E.write_vsc_hvdc_checkpoint(ckpt, ig)
                @test_throws ArgumentError E.read_vsc_hvdc_checkpoint(ckpt; expected_study=study_bipole)
                ig_rt = E.read_vsc_hvdc_checkpoint(ckpt; expected_study=study_p2p)
                tr_a = E.run_vsc_hvdc_system!(ig; stop_time_s=0.50e-3)
                tr_b = E.run_vsc_hvdc_system!(ig_rt; stop_time_s=0.50e-3)
                @test tr_a.terminal_dc_voltage_v == tr_b.terminal_dc_voltage_v
                @test tr_a.dc_line_current_a == tr_b.dc_line_current_a
                @test tr_a.kcl_residual_a == tr_b.kcl_residual_a
            end
        end

        @testset "Point-to-point bipole VSC-HVDC with metallic return and cold restart" begin
            ig_bi = E.prepare_vsc_hvdc_system(study_bipole)
            @test length(ig_bi.runtime.controllers[1].v_mod) == 2
            @test length(ig_bi.runtime.controllers[1].dc_integral_a) == 2
            tr_bi = E.run_vsc_hvdc_system!(ig_bi; stop_time_s=0.25e-3)
            @test maximum(abs, tr_bi.kcl_residual_a) <= 1.0e-6
            @test all(v -> 1300.0 < v < 1900.0, tr_bi.terminal_dc_voltage_v)
            mktempdir() do dir
                ckpt = joinpath(dir, "hvdc_bipole.ckpt")
                E.write_vsc_hvdc_checkpoint(ckpt, ig_bi)
                ig_rt = E.read_vsc_hvdc_checkpoint(ckpt; expected_study=study_bipole)
                tr_a = E.run_vsc_hvdc_system!(ig_bi; stop_time_s=0.35e-3)
                tr_b = E.run_vsc_hvdc_system!(ig_rt; stop_time_s=0.35e-3)
                @test tr_a.terminal_dc_voltage_v == tr_b.terminal_dc_voltage_v
                @test tr_a.metallic_return_current_a == tr_b.metallic_return_current_a
            end
        end

        @testset "3-terminal multiterminal VSC-HVDC grid: DC fault, selective breaker, chopper energy, and block/restart" begin
            ig_mt = E.prepare_vsc_hvdc_system(study_mt3)
            tr_mt = E.run_vsc_hvdc_system!(ig_mt; stop_time_s=0.50e-3)
            @test maximum(abs, tr_mt.kcl_residual_a) <= 1.0e-6
            # Selective Solid-State DC breaker on faulted line 1-2 tripped while healthy line 2-3 stayed closed!
            @test tr_mt.breaker_open[1, end] == true
            @test tr_mt.breaker_open[2, end] == false
            @test any(ev -> ev.kind === :dc_breaker_opened && ev.target === :dc_line_12, ig_mt.runtime.events)
            # Dynamic braking chopper absorbed positive energy
            @test tr_mt.chopper_energy_j[1, end] > 0.0
            @test any(ev -> ev.kind === :dc_chopper_activated, ig_mt.runtime.events)
            # Scheduled station 1 block & deblock/restart executed cleanly
            @test any(tr_mt.terminal_blocked[1, :])
            @test any(ev -> ev.kind === :terminal_block, ig_mt.runtime.events)
            @test any(ev -> ev.kind === :terminal_deblock, ig_mt.runtime.events)
            @test !tr_mt.terminal_blocked[1, end]

            # Cold checkpoint restart parity
            mktempdir() do dir
                ckpt = joinpath(dir, "hvdc_mt3.ckpt")
                E.write_vsc_hvdc_checkpoint(ckpt, ig_mt)
                ig_rt = E.read_vsc_hvdc_checkpoint(ckpt)
                tr_a = E.run_vsc_hvdc_system!(ig_mt; stop_time_s=0.55e-3)
                tr_b = E.run_vsc_hvdc_system!(ig_rt; stop_time_s=0.55e-3)
                @test tr_a.terminal_dc_voltage_v == tr_b.terminal_dc_voltage_v
                @test tr_a.dc_line_current_a == tr_b.dc_line_current_a
                @test tr_a.chopper_energy_j == tr_b.chopper_energy_j
            end
        end

        @testset "Input validation, live signature mutation rejection, and zero-step trace indexing" begin
            ig_val = E.prepare_vsc_hvdc_system(study_bipole)
            # Zero-step trace before advancing uses accepted_step_index (0) cleanly
            tr0 = E.vsc_hvdc_trace(ig_val)
            @test ig_val.accepted_step_index == 0
            @test tr0.time_s == [0.0]

            # Zero warmup steps reports 0 (never -1), negative periodic_warmup_steps is refused
            init0 = AIMORA.initialize_model(study_bipole; periodic_warmup_steps=0)
            @test init0.report.warmup_steps == 0
            @test_throws ArgumentError AIMORA.initialize_model(study_bipole; periodic_warmup_steps=-1)

            # Advance slightly, then verify backward / non-finite / non-commensurate stop_time_s throws without mutating state
            E.run_vsc_hvdc_system!(ig_val; stop_time_s=0.05e-3)
            t_before = ig_val.runtime.time_s
            step_before = ig_val.accepted_step_index
            @test_throws ArgumentError E.run_vsc_hvdc_system!(ig_val; stop_time_s=t_before - 5.0e-6)
            @test_throws ArgumentError E.run_vsc_hvdc_system!(ig_val; stop_time_s=NaN)
            @test_throws ArgumentError E.run_vsc_hvdc_system!(ig_val; stop_time_s=Inf)
            @test_throws ArgumentError E.run_vsc_hvdc_system!(ig_val; stop_time_s=t_before + 3.75e-6)
            @test ig_val.runtime.time_s == t_before
            @test ig_val.accepted_step_index == step_before

            # In-place mutation of expected_study.dc_lines or terminals must change live signature and fail checkpoint verification
            mktempdir() do dir
                ckpt = joinpath(dir, "hvdc_mut.ckpt")
                E.write_vsc_hvdc_checkpoint(ckpt, ig_val)
                # Unchanged study replays cleanly
                ig_ok = E.read_vsc_hvdc_checkpoint(ckpt; expected_study=study_bipole)
                @test ig_ok.accepted_step_index == step_before
                # In-place line edit must fail
                mut_line_study = deepcopy(study_bipole)
                orig_line = mut_line_study.dc_lines[1]
                mut_line_study.dc_lines[1] = HV.DCLineSegmentSpec(
                    identity=orig_line.identity,
                    from_terminal=orig_line.from_terminal,
                    to_terminal=orig_line.to_terminal,
                    length_km=orig_line.length_km,
                    resistance_ohm=orig_line.resistance_ohm * 1.5,
                    inductance_h=orig_line.inductance_h,
                    shunt_capacitance_f=orig_line.shunt_capacitance_f,
                    return_resistance_ohm=orig_line.return_resistance_ohm,
                    return_inductance_h=orig_line.return_inductance_h,
                    breaker_technology=orig_line.breaker_technology,
                    breaker_overcurrent_trip_a=orig_line.breaker_overcurrent_trip_a,
                )
                @test HV.vsc_hvdc_signature(mut_line_study) != HV.vsc_hvdc_signature(study_bipole)
                @test_throws ArgumentError E.read_vsc_hvdc_checkpoint(ckpt; expected_study=mut_line_study)
                # In-place terminal edit must also fail
                mut_term_study = deepcopy(study_bipole)
                orig_term = mut_term_study.terminals[1]
                mut_term_study.terminals[1] = HV.VSCHVDCTerminalSpec(
                    identity=orig_term.identity,
                    vsc_parameters=orig_term.vsc_parameters,
                    plant_request=orig_term.plant_request,
                    control_mode=orig_term.control_mode,
                    active_power_reference_w=orig_term.active_power_reference_w,
                    reactive_power_reference_var=orig_term.reactive_power_reference_var,
                    dc_voltage_reference_v=orig_term.dc_voltage_reference_v,
                    dc_droop_gain_w_per_v=orig_term.dc_droop_gain_w_per_v,
                    ac_frequency_hz=orig_term.ac_frequency_hz,
                    ac_source_phase_peak_voltage_v=orig_term.ac_source_phase_peak_voltage_v,
                    ac_source_resistance_ohm=orig_term.ac_source_resistance_ohm * 1.25,
                    ac_source_inductance_h=orig_term.ac_source_inductance_h,
                    dc_capacitance_f=orig_term.dc_capacitance_f,
                )
                @test HV.vsc_hvdc_signature(mut_term_study) != HV.vsc_hvdc_signature(study_bipole)
                @test_throws ArgumentError E.read_vsc_hvdc_checkpoint(ckpt; expected_study=mut_term_study)
            end
        end
    end
end
