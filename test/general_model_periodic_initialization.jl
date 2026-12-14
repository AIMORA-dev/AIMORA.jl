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
