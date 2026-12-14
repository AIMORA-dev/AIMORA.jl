using Test
using LinearAlgebra
using Serialization
using AIMORA

include("vsc_facts_test_helpers.jl")

@testset "general model initialization strategy selection and SSSC periodic initialization" begin
    inv_params = AIMORA.Inverter.InverterParams()
    @test AIMORA.select_initialization_strategy(inv_params).selected_strategy ===
        AIMORA.SteadyStateInitialization
    if AIMORA.solver_available()
        inv_init = AIMORA.initialize_model(inv_params)
        @test inv_init.selection.selected_strategy === AIMORA.SteadyStateInitialization
        @test :id_a in inv_init.state_roles.inventory.differential
    else
        @test AIMORA.initialize_model(inv_params) isa AIMORA.SolverUnavailableResult
    end

    sssc_study = _vsc_facts_test_sssc_study(;
        fixed_step_s=5.0e-6,
        carrier_frequency_hz=2.0e3,
        stop_time_s=1.0e-3,
        island_start_s=1.5e-3,
        reconnect_time_s=1.6e-3,
        scenario_end_time_s=2.0e-3,
    )
    @test AIMORA.periodic_initialization_supported(sssc_study)
    @test AIMORA.select_initialization_strategy(sssc_study).selected_strategy ===
        AIMORA.PeriodicInitialization

    if AIMORA.solver_available()
        sssc_pol = AIMORA.ModelInitializationPolicy(
            strategy=:automatic,
            maximum_iterations=12,
            relative_state_tolerance=2.0e-2,
            first_step_scaled_discontinuity_tolerance=2.0e-2,
        )
        sssc_init = AIMORA.initialize_model(sssc_study, sssc_pol)
        @test sssc_init.report !== nothing && sssc_init.report.status === :converged

        sssc_full = deepcopy(sssc_init.prepared)
        sssc_half = deepcopy(sssc_init.prepared)
        AIMORA.advance_facts_lcc_system!(sssc_half, 100)
        sssc_restarted = mktempdir() do dir
            p = joinpath(dir, "sssc_periodic_half.bin")
            serialize(p, sssc_half)
            AIMORA.execute_facts_lcc_system!(deserialize(p))
        end
        sssc_unint = AIMORA.execute_facts_lcc_system!(sssc_full)
        @test sssc_unint.result.initialization !== nothing
        @test sssc_restarted.result.state.deterministic_signature_sha256 ==
            sssc_unint.result.state.deterministic_signature_sha256
    end
end

@testset "event_localized_trapezoidal backend capability compatibility" begin
    if AIMORA.solver_available()
        statcom_study = _vsc_facts_test_statcom_study(;
            fixed_step_s=5.0e-6,
            with_events=false,
        )
        statcom_off = AIMORA.EMTStudy.prepare_switching_detailed_statcom(
            statcom_study;
            subtick_pwm_enabled=false,
        )
        @test statcom_off isa AIMORA.EMTStudy.STATCOMIntegrator
        supports_evt_trap = AIMORA.EMTStudy._nonlinear_step_supports_event_localized_trapezoidal(
            statcom_off.runtime.network,
        )
        @test AIMORA.EMTStudy.advance_switching_detailed_statcom!(statcom_off, 1) === statcom_off
        @test statcom_off.accepted_step_index == 1

        statcom_on = AIMORA.EMTStudy.prepare_switching_detailed_statcom(
            statcom_study;
            subtick_pwm_enabled=true,
        )
        if supports_evt_trap
            @test statcom_on isa AIMORA.EMTStudy.STATCOMIntegrator
            @test AIMORA.EMTStudy.advance_switching_detailed_statcom!(statcom_on, 1) === statcom_on
            @test statcom_on.accepted_step_index == 1
        else
            @test statcom_on isa AIMORA.SolverUnavailableResult
            statcom_probe = deepcopy(statcom_off)
            statcom_probe.runtime.subtick_pwm_enabled = true
            step_before = statcom_probe.accepted_step_index
            time_before = statcom_probe.runtime.time_s
            res_adv = AIMORA.EMTStudy.advance_switching_detailed_statcom!(statcom_probe, 1)
            @test res_adv isa AIMORA.SolverUnavailableResult
            @test statcom_probe.accepted_step_index == step_before
            @test statcom_probe.runtime.time_s == time_before
        end

        upfc_study = _vsc_facts_test_shared_dc_study(
            AIMORA.FACTSLCCSystems.TwoLevelUnifiedPowerFlowControllerSystem;
            fixed_step_s=5.0e-6,
            stop_time_s=1.0e-3,
            island_start_s=1.5e-3,
            reconnect_time_s=1.6e-3,
            scenario_end_time_s=2.0e-3,
        )
        upfc_off = AIMORA.EMTStudy.prepare_switching_detailed_shared_dc_vsc_facts(
            upfc_study;
            subtick_pwm_enabled=false,
        )
        @test upfc_off isa AIMORA.EMTStudy.SharedDCVSCFACTSIntegrator
        @test AIMORA.EMTStudy.advance_switching_detailed_shared_dc_vsc_facts!(upfc_off, 1) === upfc_off
        @test upfc_off.accepted_step_index == 1

        upfc_on = AIMORA.EMTStudy.prepare_switching_detailed_shared_dc_vsc_facts(
            upfc_study;
            subtick_pwm_enabled=true,
        )
        if supports_evt_trap
            @test upfc_on isa AIMORA.EMTStudy.SharedDCVSCFACTSIntegrator
            @test AIMORA.EMTStudy.advance_switching_detailed_shared_dc_vsc_facts!(upfc_on, 1) === upfc_on
            @test upfc_on.accepted_step_index == 1
        else
            @test upfc_on isa AIMORA.SolverUnavailableResult
            upfc_probe = deepcopy(upfc_off)
            upfc_probe.runtime.units[1].subtick_pwm_enabled = true
            step_before = upfc_probe.accepted_step_index
            time_before = upfc_probe.runtime.time_s
            res_adv = AIMORA.EMTStudy.advance_switching_detailed_shared_dc_vsc_facts!(upfc_probe, 1)
            @test res_adv isa AIMORA.SolverUnavailableResult
            @test upfc_probe.accepted_step_index == step_before
            @test upfc_probe.runtime.time_s == time_before
        end
    else
        @test !AIMORA.solver_available()
    end
end
