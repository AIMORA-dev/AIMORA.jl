using Test
using AIMORA

include(joinpath(@__DIR__, "vsc_facts_test_helpers.jl"))

function _pq_test_vsc_params(;
    wire_form=AIMORA.SwitchDetailedVSC.ThreeWireForm,
    controller_family=AIMORA.SwitchDetailedVSC.SynchronousPLLGridFollowing,
    fixed_step_s::Float64=5.0e-6,
    carrier_frequency_hz::Float64=5.0e3,
)
    core = AIMORA.StudyCore
    vsc = AIMORA.SwitchDetailedVSC
    prov = core.ParameterProvenance(
        "AIMORA generic switching-detailed power-quality FACTS",
        "SI",
        "identity",
        "synthetic bounded parameters",
        "finite distribution power-quality EMT domain",
        core.PhysicalModelParameter,
    )
    return vsc.ExtendedVSCParameters(
        controller=vsc.ExtendedVSCControlParameters(
            family=controller_family,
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
        wire_form=wire_form,
        protection=vsc.ExtendedVSCProtectionParameters(
            ac_overcurrent_a=500.0,
            dc_undervoltage_v=300.0,
            dc_overvoltage_v=1_200.0,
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
        frequency_hz=50.0,
        rated_power_va=50_000.0,
        grid_line_line_rms_v=400.0,
        grid_source_resistance_ohm=0.20,
        grid_load_resistance_ohm=18.0,
        dc_source_voltage_v=800.0,
        dc_source_resistance_ohm=0.50,
        dc_link_capacitance_f=5.0e-3,
        current_limit_a=250.0,
        carrier_frequency_hz=carrier_frequency_hz,
        scheduler_tick_s=fixed_step_s,
        timestep_s=fixed_step_s,
        commutation_dead_time_s=fixed_step_s,
        minimum_gate_pulse_width_s=fixed_step_s,
    ), prov
end

function _pq_test_semiconductor(prov)
    return AIMORA.ConverterSystems.DetailedConverterSemiconductorParameters(;
        controlled_on_conductance_s=20.0,
        freewheel_on_conductance_s=20.0,
        recovered_charge_lifetime_s=100.0e-6,
        turn_off_tail_time_s=100.0e-6,
        switching_energy_current_domain_maximum_a=20_000.0,
        switching_energy_blocking_voltage_domain_maximum_v=1_000.0,
        thermal_resistance_k_per_w=(0.001, 0.004),
        provenance=prov,
    )
end

@testset "Power-Quality FACTS and Storage STATCOM Systems" begin
    PQ = AIMORA.PowerQualityFACTS
    V = AIMORA.SwitchDetailedVSC

    p3, prov = _pq_test_vsc_params(; wire_form=V.ThreeWireForm)
    p4, _ = _pq_test_vsc_params(; wire_form=V.FourWireForm)
    p_vsm, _ = _pq_test_vsc_params(;
        wire_form=V.ThreeWireForm,
        controller_family=V.VirtualSynchronousGridForming,
    )
    semi = _pq_test_semiconductor(prov)
    tx9 = _vsc_facts_test_sssc_transformer(prov, p3.timestep_s)

    dstat3 = PQ.SwitchingDetailedDSTATCOMStudy(
        identity=:dstatcom_3w,
        vsc_parameters=p3,
        detailed_semiconductor=semi,
        load_resistance_ohm=(20.0, 20.0, 20.0),
        load_inductance_h=(12.0e-3, 12.0e-3, 12.0e-3),
        reactive_power_reference_var=5.0e3,
        stop_time_s=1.0e-3,
    )
    dstat4 = PQ.SwitchingDetailedDSTATCOMStudy(
        identity=:dstatcom_4w,
        vsc_parameters=p4,
        detailed_semiconductor=semi,
        load_resistance_ohm=(12.0, 32.0, 32.0), # deliberately unbalanced single-phase-heavy load
        load_inductance_h=(8.0e-3, 16.0e-3, 16.0e-3),
        reactive_power_reference_var=4.0e3,
        neutral_current_compensation_gain=1.0,
        stop_time_s=1.0e-3,
    )
    storage = PQ.PowerQualityStorageParameters(
        open_circuit_voltage_v=800.0,
        internal_resistance_ohm=0.35,
        capacity_ah=40.0,
        initial_soc=0.65,
        inertia_constant_s=4.0,
        frequency_droop_w_per_hz=20.0e3,
        active_power_reference_w=4.0e3,
    )
    freq_drop = PQ.PowerQualityGridDisturbance(
        start_time_s=0.2e-3,
        end_time_s=1.0e-3,
        phase_retained_pu=(1.0, 1.0, 1.0),
        frequency_step_hz=-0.5,
        frequency_ramp_hz_per_s=-5.0,
    )
    estat_gfl = PQ.SwitchingDetailedESTATCOMStudy(
        identity=:estatcom_gfl,
        vsc_parameters=p3,
        detailed_semiconductor=semi,
        storage=storage,
        grid_forming=false,
        reactive_power_reference_var=3.0e3,
        disturbance=freq_drop,
        stop_time_s=1.0e-3,
    )
    estat_gfm = PQ.SwitchingDetailedESTATCOMStudy(
        identity=:estatcom_gfm,
        vsc_parameters=p_vsm,
        detailed_semiconductor=semi,
        storage=storage,
        grid_forming=true,
        reactive_power_reference_var=3.0e3,
        disturbance=freq_drop,
        stop_time_s=1.0e-3,
    )
    sag_bal = PQ.PowerQualityGridDisturbance(
        start_time_s=0.2e-3,
        end_time_s=1.0e-3,
        phase_retained_pu=(0.70, 0.70, 0.70),
    )
    sag_unbal = PQ.PowerQualityGridDisturbance(
        start_time_s=0.2e-3,
        end_time_s=1.0e-3,
        phase_retained_pu=(0.65, 1.0, 1.0),
    )
    dvr_bal = PQ.SwitchingDetailedDVRStudy(
        identity=:dvr_balanced_sag,
        vsc_parameters=p3,
        injection_transformer=tx9,
        detailed_semiconductor=semi,
        storage=storage,
        disturbance=sag_bal,
        stop_time_s=1.0e-3,
    )
    dvr_unbal = PQ.SwitchingDetailedDVRStudy(
        identity=:dvr_unbalanced_sag,
        vsc_parameters=p3,
        injection_transformer=tx9,
        detailed_semiconductor=semi,
        storage=storage,
        disturbance=sag_unbal,
        stop_time_s=1.0e-3,
    )
    dvr_bypass = PQ.SwitchingDetailedDVRStudy(
        identity=:dvr_bypass_trip,
        vsc_parameters=p3,
        injection_transformer=tx9,
        detailed_semiconductor=semi,
        storage=storage,
        bypass=PQ.PowerQualityBypassParameters(forced_bypass_time_s=0.3e-3),
        disturbance=sag_bal,
        stop_time_s=0.6e-3,
    )
    upqc = PQ.SwitchingDetailedUPQCStudy(
        identity=:upqc_shared_dc,
        shunt_vsc_parameters=p3,
        series_vsc_parameters=p3,
        injection_transformer=tx9,
        detailed_semiconductor=semi,
        disturbance=PQ.PowerQualityGridDisturbance(
            start_time_s=0.2e-3, end_time_s=1.0e-3, phase_retained_pu=(0.75, 0.75, 0.75),
        ),
        stop_time_s=1.0e-3,
    )

    @testset "Public contracts, refusals, analytical references, and automatic initialization selection" begin
        # Typed refusals
        @test_throws ArgumentError PQ.SwitchingDetailedDSTATCOMStudy(
            vsc_parameters=p3,
            detailed_semiconductor=semi,
            neutral_current_compensation_gain=0.5, # forbidden on 3-wire
        )
        @test_throws ArgumentError PQ.PowerQualityStorageParameters(initial_soc=1.2)
        @test_throws ArgumentError PQ.PowerQualityGridDisturbance(phase_retained_pu=(0.0, 1.0, 1.0))
        @test_throws ArgumentError PQ.PowerQualityBypassParameters(
            bypass_on_conductance_s=1.0, bypass_off_conductance_s=10.0,
        )

        # Readiness & signatures
        @test PQ.power_quality_facts_readiness(dstat3).valve_count == 12
        @test PQ.power_quality_facts_readiness(dstat4).valve_count == 16
        @test PQ.power_quality_facts_readiness(estat_gfl).family === PQ.EnergyStorageSTATCOMSystem
        @test PQ.power_quality_facts_readiness(dvr_bal).family === PQ.DynamicVoltageRestorerSystem
        @test PQ.power_quality_facts_readiness(upqc).valve_count == 24
        @test length(PQ.power_quality_facts_signature(upqc)) == 64

        # Independent analytical references (solver-free)
        ref4 = PQ.analytical_dstatcom_compensation_reference(dstat4)
        @test ref4.uncompensated_neutral_current_rms_a > 5.0
        @test ref4.compensated_neutral_current_rms_a < 1.0e-12
        @test isapprox(ref4.neutral_reduction_ratio, 1.0; atol=1.0e-12)
        ref3 = PQ.analytical_dstatcom_compensation_reference(dstat3)
        @test ref3.uncompensated_neutral_current_rms_a < 1.0e-10

        ref_e = PQ.analytical_estatcom_inertia_reference(estat_gfl)
        @test isapprox(ref_e.inertia_power_w, 40_000.0; rtol=1.0e-12)
        @test isapprox(ref_e.droop_power_w, 10_000.0; rtol=1.0e-12)
        @test ref_e.battery_current_a > 0.0
        @test ref_e.soc_rate_per_s < 0.0

        ref_dvr_b = PQ.analytical_dvr_sag_injection_reference(dvr_bal)
        @test all(v -> isapprox(v, 0.30 * (400.0 / sqrt(3.0)); rtol=1.0e-12),
            ref_dvr_b.injected_voltage_magnitude_rms_v)
        @test ref_dvr_b.injected_active_power_w > 0.0

        ref_dvr_u = PQ.analytical_dvr_sag_injection_reference(dvr_unbal)
        @test isapprox(ref_dvr_u.injected_voltage_magnitude_rms_v[1], 0.35 * (400.0 / sqrt(3.0)); rtol=1.0e-12)
        @test ref_dvr_u.injected_voltage_magnitude_rms_v[2] < 1.0e-12
        @test ref_dvr_u.injected_voltage_magnitude_rms_v[3] < 1.0e-12

        ref_upqc = PQ.analytical_upqc_power_balance_reference(upqc)
        @test isapprox(ref_upqc.required_shunt_dc_replenishment_w, ref_upqc.series_active_power_w; rtol=1.0e-12)

        # Automatic initialization strategy selection & state-role discovery
        for s in (dstat3, dstat4, estat_gfl, dvr_bal, upqc)
            @test AIMORA.periodic_initialization_supported(s)
            sel_auto = AIMORA.select_initialization_strategy(s)
            @test sel_auto.selected_strategy === AIMORA.PeriodicInitialization
            @test !sel_auto.override_applied
            sel_ovr = AIMORA.select_initialization_strategy(s; strategy=AIMORA.TransientInitialization)
            @test sel_ovr.selected_strategy === AIMORA.TransientInitialization
            @test sel_ovr.override_applied
            roles = AIMORA.discover_model_state_roles(s)
            @test sum(g.dimension for g in roles.differential_groups) >= 4
            @test !isempty(roles.inventory.differential)
            @test !isempty(roles.discrete_switching_owners)
        end
        # Immediate disturbance at t=0 selects TransientInitialization automatically
        dvr_t0 = PQ.SwitchingDetailedDVRStudy(
            vsc_parameters=p3,
            injection_transformer=tx9,
            detailed_semiconductor=semi,
            disturbance=PQ.PowerQualityGridDisturbance(start_time_s=0.0, end_time_s=1.0e-3, phase_retained_pu=(0.7, 0.7, 0.7)),
            stop_time_s=1.0e-3,
        )
        @test AIMORA.select_initialization_strategy(dvr_t0).selected_strategy === AIMORA.TransientInitialization

        if !AIMORA.solver_available()
            @test AIMORA.initialize_model(dstat3) isa AIMORA.SolverUnavailableResult
            @test AIMORA.initialize_model(upqc) isa AIMORA.SolverUnavailableResult
        end
    end

    if AIMORA.solver_available()
        E = AIMORA.EMTStudy
        pack_check = E.BatteryPackEquivalent(
            open_circuit_voltage_v=800.0,
            resistance_ohm=0.35,
            capacity_ah=40.0,
            initial_soc=0.65,
        )
        @test PQ.PowerQualityStorageParameters(
            pack_check;
            inertia_constant_s=4.0,
            frequency_droop_w_per_hz=20.0e3,
            active_power_reference_w=4.0e3,
        ) == storage
        @testset "3-wire and 4-wire D-STATCOM coupled EMT execution, neutral compensation, and cold restart" begin
            ig3 = E.prepare_power_quality_facts(dstat3)
            tr3 = E.run_power_quality_facts!(ig3; stop_time_s=0.4e-3)
            @test tr3.write_index == 81
            @test maximum(abs, tr3.kcl_residual_a) <= 1.0e-6
            @test all(isfinite, tr3.energy_balance_residual_j)
            @test all(v -> 700.0 < v < 900.0, tr3.dc_link_voltage_v)

            # Cold checkpoint restart bit-for-bit parity on 3-wire D-STATCOM
            mktempdir() do dir
                ckpt = joinpath(dir, "dstat3.ckpt")
                E.write_power_quality_facts_checkpoint(ckpt, ig3)
                ig3_rt = E.read_power_quality_facts_checkpoint(ckpt)
                tr3_a = E.run_power_quality_facts!(ig3; stop_time_s=0.5e-3)
                tr3_b = E.run_power_quality_facts!(ig3_rt; stop_time_s=0.5e-3)
                @test tr3_a.dc_link_voltage_v == tr3_b.dc_link_voltage_v
                @test tr3_a.shunt_converter_current_a == tr3_b.shunt_converter_current_a
                @test tr3_a.kcl_residual_a == tr3_b.kcl_residual_a
            end

            # 4-wire D-STATCOM with explicit neutral leg reduces grid neutral current vs uncompensated baseline
            dstat4_heavy = PQ.SwitchingDetailedDSTATCOMStudy(
                identity=:dstatcom_4w_heavy,
                vsc_parameters=p4,
                detailed_semiconductor=semi,
                load_resistance_ohm=(6.0, 40.0, 40.0),
                load_inductance_h=(4.0e-3, 18.0e-3, 18.0e-3),
                reactive_power_reference_var=4.0e3,
                neutral_current_compensation_gain=1.0,
                stop_time_s=1.0e-3,
            )
            dstat4_uncomp = PQ.SwitchingDetailedDSTATCOMStudy(
                identity=:dstatcom_4w_uncomp,
                vsc_parameters=p4,
                detailed_semiconductor=semi,
                load_resistance_ohm=(6.0, 40.0, 40.0),
                load_inductance_h=(4.0e-3, 18.0e-3, 18.0e-3),
                reactive_power_reference_var=4.0e3,
                neutral_current_compensation_gain=0.0,
                stop_time_s=1.0e-3,
            )
            ig4_comp = E.prepare_power_quality_facts(dstat4_heavy)
            ig4_uncomp = E.prepare_power_quality_facts(dstat4_uncomp)
            tr4_comp = E.run_power_quality_facts!(ig4_comp; stop_time_s=1.0e-3)
            tr4_uncomp = E.run_power_quality_facts!(ig4_uncomp; stop_time_s=1.0e-3)
            @test maximum(abs, tr4_comp.kcl_residual_a) <= 1.0e-6
            @test any(!iszero, tr4_comp.neutral_converter_current_a)
            rms_n_comp = sqrt(sum(abs2, tr4_comp.neutral_source_current_a[60:end]) / length(tr4_comp.neutral_source_current_a[60:end]))
            rms_n_uncomp = sqrt(sum(abs2, tr4_uncomp.neutral_source_current_a[60:end]) / length(tr4_uncomp.neutral_source_current_a[60:end]))
            @test rms_n_comp < rms_n_uncomp

            # Automatic initialization API (honest warmup-only reporting; does not claim periodic convergence)
            init4 = AIMORA.initialize_model(dstat4; periodic_warmup_cycles=1)
            @test init4.report.status === :warmup_only
            @test ismissing(init4.report.converged)
            @test !init4.report.periodic_equilibrium_verified
            @test init4.report.last_kcl_residual_a <= 1.0e-5
            @test init4.selection.selected_strategy === AIMORA.PeriodicInitialization
        end

        @testset "E-STATCOM battery SoC conservation, synthetic inertia, grid-forming mode, and cold restart" begin
            ig_gfl = E.prepare_power_quality_facts(estat_gfl)
            tr_gfl = E.run_power_quality_facts!(ig_gfl; stop_time_s=0.6e-3)
            @test maximum(abs, tr_gfl.kcl_residual_a) <= 1.0e-6
            @test tr_gfl.grid_frequency_hz[end] < 50.0
            # Verify exact trapezoidal State-of-Charge conservation
            dt = ig_gfl.timestep_s
            q_ah = estat_gfl.storage.capacity_ah
            expected_soc = estat_gfl.storage.initial_soc - sum(
                0.5 * (tr_gfl.battery_current_a[k] + tr_gfl.battery_current_a[k + 1]) * dt / (3600.0 * q_ah)
                for k in 1:(tr_gfl.write_index - 1)
            )
            @test isapprox(tr_gfl.battery_soc[end], expected_soc; atol=1.0e-12, rtol=1.0e-12)

            # Grid-forming VSM E-STATCOM with cold checkpoint restart
            ig_gfm = E.prepare_power_quality_facts(estat_gfm)
            tr_gfm1 = E.run_power_quality_facts!(ig_gfm; stop_time_s=0.3e-3)
            @test maximum(abs, tr_gfm1.kcl_residual_a) <= 1.0e-6
            mktempdir() do dir
                ckpt = joinpath(dir, "estat_gfm.ckpt")
                E.write_power_quality_facts_checkpoint(ckpt, ig_gfm)
                @test_throws ArgumentError E.read_power_quality_facts_checkpoint(ckpt; expected_study=estat_gfl)
                ig_gfm_rt = E.read_power_quality_facts_checkpoint(ckpt; expected_study=estat_gfm)
                tr_a = E.run_power_quality_facts!(ig_gfm; stop_time_s=0.45e-3)
                tr_b = E.run_power_quality_facts!(ig_gfm_rt; stop_time_s=0.45e-3)
                @test tr_a.battery_soc == tr_b.battery_soc
                @test tr_a.dc_link_voltage_v == tr_b.dc_link_voltage_v
                @test tr_a.shunt_converter_current_a == tr_b.shunt_converter_current_a
            end

            init_e = AIMORA.initialize_model(estat_gfl; strategy=AIMORA.TransientInitialization)
            @test init_e.selection.override_applied
            @test init_e.report.status === :transient_start
            @test ismissing(init_e.report.converged)
        end

        @testset "Switching-detailed DVR balanced/unbalanced sag restoration, bypass trip, and cold restart" begin
            # Balanced sag restoration vs zero-injection baseline
            dvr_off = PQ.SwitchingDetailedDVRStudy(
                identity=:dvr_zero_inj,
                vsc_parameters=p3,
                injection_transformer=tx9,
                detailed_semiconductor=semi,
                storage=storage,
                injection_gain=0.0,
                disturbance=sag_bal,
                stop_time_s=1.0e-3,
            )
            ig_on = E.prepare_power_quality_facts(dvr_bal)
            ig_off = E.prepare_power_quality_facts(dvr_off)
            tr_on = E.run_power_quality_facts!(ig_on; stop_time_s=0.6e-3)
            tr_off = E.run_power_quality_facts!(ig_off; stop_time_s=0.6e-3)
            @test maximum(abs, tr_on.kcl_residual_a) <= 1.0e-6
            @test any(!iszero, tr_on.injected_voltage_v[:, 45:end])
            # Injected series voltage actively increases load voltage during sag relative to zero-injection baseline
            vload_rms_on = sqrt(sum(abs2, tr_on.load_voltage_v[:, 60:end]) / length(tr_on.load_voltage_v[:, 60:end]))
            vload_rms_off = sqrt(sum(abs2, tr_off.load_voltage_v[:, 60:end]) / length(tr_off.load_voltage_v[:, 60:end]))
            @test vload_rms_on > vload_rms_off

            # Unbalanced single-phase sag execution
            ig_u = E.prepare_power_quality_facts(dvr_unbal)
            tr_u = E.run_power_quality_facts!(ig_u; stop_time_s=0.5e-3)
            @test maximum(abs, tr_u.kcl_residual_a) <= 1.0e-6

            # Bypass switch protection action
            ig_bp = E.prepare_power_quality_facts(dvr_bypass)
            tr_bp = E.run_power_quality_facts!(ig_bp; stop_time_s=0.5e-3)
            @test !tr_bp.bypassed[1]
            @test tr_bp.bypassed[end]
            @test any(ev -> ev.kind === :forced_bypass && ev.accepted, ig_bp.runtime.events)
            @test maximum(abs, tr_bp.kcl_residual_a) <= 1.0e-6

            # Cold checkpoint restart
            mktempdir() do dir
                ckpt = joinpath(dir, "dvr_bal.ckpt")
                E.write_power_quality_facts_checkpoint(ckpt, ig_on)
                ig_rt = E.read_power_quality_facts_checkpoint(ckpt; expected_study=dvr_bal)
                tr_a = E.run_power_quality_facts!(ig_on; stop_time_s=0.7e-3)
                tr_b = E.run_power_quality_facts!(ig_rt; stop_time_s=0.7e-3)
                @test tr_a.load_voltage_v == tr_b.load_voltage_v
                @test tr_a.injected_voltage_v == tr_b.injected_voltage_v
            end
        end

        @testset "Switching-detailed UPQC coupled shared-DC execution, automatic initialization, and cold restart" begin
            init_u = AIMORA.initialize_model(upqc; periodic_warmup_cycles=1)
            @test init_u.report.status === :warmup_only
            @test ismissing(init_u.report.converged)
            @test !init_u.report.periodic_equilibrium_verified
            @test init_u.report.last_kcl_residual_a <= 1.0e-5
            ig_u = init_u.prepared
            tr_u1 = E.run_power_quality_facts!(ig_u; stop_time_s=0.5e-3)
            @test maximum(abs, tr_u1.kcl_residual_a) <= 1.0e-6
            @test all(v -> 650.0 < v < 950.0, tr_u1.dc_link_voltage_v)
            @test any(!iszero, tr_u1.shunt_converter_current_a)
            @test any(!iszero, tr_u1.injected_voltage_v)

            mktempdir() do dir
                ckpt = joinpath(dir, "upqc.ckpt")
                E.write_power_quality_facts_checkpoint(ckpt, ig_u)
                ig_rt = E.read_power_quality_facts_checkpoint(ckpt; expected_study=upqc)
                tr_a = E.run_power_quality_facts!(ig_u; stop_time_s=0.6e-3)
                tr_b = E.run_power_quality_facts!(ig_rt; stop_time_s=0.6e-3)
                @test tr_a.dc_link_voltage_v == tr_b.dc_link_voltage_v
                @test tr_a.load_voltage_v == tr_b.load_voltage_v
                @test tr_a.shunt_converter_current_a == tr_b.shunt_converter_current_a
            end

            # Backward, non-finite, or non-commensurate stop_time_s must throw before mutating state
            t_before = ig_u.runtime.time_s
            step_before = ig_u.accepted_step_index
            @test_throws ArgumentError E.run_power_quality_facts!(ig_u; stop_time_s=t_before - 5.0e-6)
            @test_throws ArgumentError E.run_power_quality_facts!(ig_u; stop_time_s=NaN)
            @test_throws ArgumentError E.run_power_quality_facts!(ig_u; stop_time_s=Inf)
            @test_throws ArgumentError E.run_power_quality_facts!(ig_u; stop_time_s=t_before + 3.75e-6)
            @test ig_u.runtime.time_s == t_before
            @test ig_u.accepted_step_index == step_before

            # Negative periodic_warmup_cycles must be refused
            @test_throws ArgumentError AIMORA.initialize_model(upqc; periodic_warmup_cycles=-1)
        end
    end
end
