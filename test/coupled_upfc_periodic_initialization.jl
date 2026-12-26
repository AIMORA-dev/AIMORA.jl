using Test
using LinearAlgebra
using Serialization
using AIMORA

include("vsc_facts_test_helpers.jl")

@testset "coupled UPFC periodic initialization and exact mid-run restart" begin
    upfc_study = _vsc_facts_test_shared_dc_study(
        AIMORA.FACTSLCCSystems.TwoLevelUnifiedPowerFlowControllerSystem;
        fixed_step_s=5.0e-6,
        carrier_frequency_hz=2.0e3,
        stop_time_s=1.0e-3,
    )
    @test AIMORA.periodic_initialization_supported(upfc_study)
    @test AIMORA.select_initialization_strategy(upfc_study).selected_strategy ===
        AIMORA.PeriodicInitialization

    if AIMORA.solver_available()
        upfc_roles = AIMORA.discover_model_state_roles(upfc_study)
        @test length(upfc_roles.covariant_delay_rings) == 2
        @test sum(sw.device_count for sw in upfc_roles.discrete_switching_owners) == 24

        multi_pol = AIMORA.ModelInitializationPolicy(
            strategy=:automatic,
            maximum_iterations=12,
            relative_state_tolerance=2.5e-2,
            first_step_scaled_discontinuity_tolerance=2.5e-2,
        )
        upfc_init = AIMORA.initialize_model(upfc_study, multi_pol)
        @test upfc_init.report !== nothing && upfc_init.report.status === :converged

        upfc_full = deepcopy(upfc_init.prepared)
        upfc_half = deepcopy(upfc_init.prepared)
        AIMORA.advance_facts_lcc_system!(upfc_half, 100)
        upfc_restarted = mktempdir() do dir
            p = joinpath(dir, "upfc_periodic_half.bin")
            serialize(p, upfc_half)
            AIMORA.execute_facts_lcc_system!(deserialize(p))
        end
        upfc_unint = AIMORA.execute_facts_lcc_system!(upfc_full)
        @test upfc_unint.result.initialization !== nothing
        @test upfc_restarted.result.state.deterministic_signature_sha256 ==
            upfc_unint.result.state.deterministic_signature_sha256
    end
end
