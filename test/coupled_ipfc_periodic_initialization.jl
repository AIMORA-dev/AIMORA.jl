using Test
using LinearAlgebra
using Serialization
using AIMORA

include("vsc_facts_test_helpers.jl")

@testset "coupled two-line IPFC periodic initialization and exact mid-run restart" begin
    ipfc_study = _vsc_facts_test_shared_dc_study(
        AIMORA.FACTSLCCSystems.TwoLineInterlinePowerFlowControllerSystem;
        fixed_step_s=5.0e-6,
        carrier_frequency_hz=2.0e3,
        stop_time_s=1.0e-3,
        island_start_s=1.5e-3,
        reconnect_time_s=1.6e-3,
        scenario_end_time_s=2.0e-3,
    )
    @test AIMORA.periodic_initialization_supported(ipfc_study)
    @test AIMORA.select_initialization_strategy(ipfc_study).selected_strategy ===
        AIMORA.PeriodicInitialization

    if AIMORA.solver_available()
        ipfc_roles = AIMORA.discover_model_state_roles(ipfc_study)
        @test length(ipfc_roles.covariant_delay_rings) == 2
        @test sum(sw.device_count for sw in ipfc_roles.discrete_switching_owners) == 24

        multi_pol = AIMORA.ModelInitializationPolicy(
            strategy=:automatic,
            maximum_iterations=12,
            relative_state_tolerance=2.5e-2,
            first_step_scaled_discontinuity_tolerance=2.5e-2,
        )
        ipfc_init = AIMORA.initialize_model(ipfc_study, multi_pol)
        @test ipfc_init.report !== nothing && ipfc_init.report.status === :converged

        ipfc_full = deepcopy(ipfc_init.prepared)
        ipfc_half = deepcopy(ipfc_init.prepared)
        AIMORA.advance_facts_lcc_system!(ipfc_half, 100)
        ipfc_restarted = mktempdir() do dir
            p = joinpath(dir, "ipfc_periodic_half.bin")
            serialize(p, ipfc_half)
            AIMORA.execute_facts_lcc_system!(deserialize(p))
        end
        ipfc_unint = AIMORA.execute_facts_lcc_system!(ipfc_full)
        @test ipfc_unint.result.initialization !== nothing
        @test ipfc_restarted.result.state.deterministic_signature_sha256 ==
            ipfc_unint.result.state.deterministic_signature_sha256
    end
end
