using Test
using Serialization
using AIMORA

@testset "Versioned initialization evidence, invalidation, and cross-version robustness" begin
    gc = AIMORA.GeneralCircuits

    function build_parametric_pwm_converter(;
        frequency_hz::Float64=50.0,
        carrier_frequency_hz::Float64=2000.0,
        v_dc::Float64=240.0,
        c_dc::Float64=2.0e-3,
        r_filter::Float64=0.25,
        l_filter::Float64=4.0e-3,
        r_load::Float64=18.0,
        kp::Float64=0.04,
        ki::Float64=12.0,
        i_ref_amp::Float64=6.0,
        timestep_s::Union{Symbol,Float64}=:automatic,
        hardware_fixed_grid::Bool=false,
    )
        cb = gc.CircuitBuilder(:parametric_pwm_robustness_converter)
        gc.add_voltage_source!(cb, :V_dc, 1, 0; dc_offset_v=v_dc, series_resistance_ohm=0.05)
        gc.add_capacitor!(cb, :C_dc, 1, 0; capacitance_f=c_dc, initial_voltage_v=v_dc)
        gc.add_half_bridge_leg!(
            cb, :leg_a, 1, 2, 0;
            kind=:igbt, on_resistance_ohm=3.0e-3,
            snubber_resistance_ohm=200.0, snubber_capacitance_f=5.0e-9,
            initially_upper_on=true,
        )
        gc.add_half_bridge_leg!(
            cb, :leg_b, 1, 3, 0;
            kind=:igbt, on_resistance_ohm=3.0e-3,
            snubber_resistance_ohm=200.0, snubber_capacitance_f=5.0e-9,
            initially_upper_on=false,
        )
        gc.add_series_rl!(cb, :L_filt, 2, 4; resistance_ohm=r_filter, inductance_h=l_filter)
        gc.add_resistor!(cb, :R_load, 4, 3; resistance_ohm=r_load)
        gc.add_probe!(cb, gc.BranchCurrentProbe(:i_out, :L_filt))
        gc.add_control!(cb, gc.ReferenceSignalBlock(:i_ref_blk, :i_ref; amplitude=i_ref_amp, frequency_hz=frequency_hz))
        gc.add_control!(cb, gc.PIControllerBlock(
            :pi_i, :i_ref, :i_out, :m_a;
            kp=kp, ki=ki, output_limits=(-0.85, 0.85), sample_period_s=100.0e-6,
        ))
        gc.add_control!(cb, gc.SummingJunctionBlock(:m_inv, :m_b, [(:m_a, -1.0)]))
        gc.add_control!(cb, gc.CarrierPWMModulatorBlock(
            :pwm_a, :m_a, :leg_a; carrier_frequency_hz=carrier_frequency_hz, hardware_fixed_grid=hardware_fixed_grid,
        ))
        gc.add_control!(cb, gc.CarrierPWMModulatorBlock(
            :pwm_b, :m_b, :leg_b; carrier_frequency_hz=carrier_frequency_hz, hardware_fixed_grid=hardware_fixed_grid,
        ))
        return gc.CircuitStudy(
            gc.build_circuit(cb);
            start_time_s=0.0,
            stop_time_s=1.0 / frequency_hz,
            timestep_s=timestep_s,
            integration_method=:automatic,
        )
    end

    function build_imbalanced_three_phase_inverter(;
        frequency_hz::Float64=50.0,
        r_a::Float64=12.0,
        r_b::Float64=20.0,
        r_c::Float64=28.0,
    )
        cb = gc.CircuitBuilder(:imbalanced_three_phase_robustness_inverter)
        gc.add_voltage_source!(cb, :V_dc, 1, 0; dc_offset_v=400.0, series_resistance_ohm=0.02)
        gc.add_capacitor!(cb, :C_dc, 1, 0; capacitance_f=3.0e-3, initial_voltage_v=400.0)
        for (idx, (nm, pnode)) in enumerate(((:leg_a, 2), (:leg_b, 3), (:leg_c, 4), (:leg_n, 5)))
            gc.add_half_bridge_leg!(
                cb, nm, 1, pnode, 0;
                kind=:igbt, on_resistance_ohm=2.5e-3,
                snubber_resistance_ohm=200.0, snubber_capacitance_f=5.0e-9,
                initially_upper_on=isodd(idx),
            )
        end
        gc.add_series_rl!(cb, :L_a, 2, 6; resistance_ohm=0.20, inductance_h=3.5e-3)
        gc.add_series_rl!(cb, :L_b, 3, 7; resistance_ohm=0.20, inductance_h=3.5e-3)
        gc.add_series_rl!(cb, :L_c, 4, 8; resistance_ohm=0.20, inductance_h=3.5e-3)
        gc.add_series_rl!(cb, :L_n, 5, 9; resistance_ohm=0.20, inductance_h=3.5e-3)
        gc.add_resistor!(cb, :R_a, 6, 9; resistance_ohm=r_a)
        gc.add_resistor!(cb, :R_b, 7, 9; resistance_ohm=r_b)
        gc.add_resistor!(cb, :R_c, 8, 9; resistance_ohm=r_c)
        gc.add_resistor!(cb, :R_ng, 9, 0; resistance_ohm=100.0)
        gc.add_control!(cb, gc.ReferenceSignalBlock(:ref_a, :m_a; amplitude=0.60, frequency_hz=frequency_hz, phase_rad=0.0))
        gc.add_control!(cb, gc.ReferenceSignalBlock(:ref_b, :m_b; amplitude=0.60, frequency_hz=frequency_hz, phase_rad=-2.0 * pi / 3.0))
        gc.add_control!(cb, gc.ReferenceSignalBlock(:ref_c, :m_c; amplitude=0.60, frequency_hz=frequency_hz, phase_rad=2.0 * pi / 3.0))
        gc.add_control!(cb, gc.ConstantSignalBlock(:ref_n, :m_n, 0.0))
        for (pnm, sig, leg) in ((:pwm_a, :m_a, :leg_a), (:pwm_b, :m_b, :leg_b), (:pwm_c, :m_c, :leg_c), (:pwm_n, :m_n, :leg_n))
            gc.add_control!(cb, gc.CarrierPWMModulatorBlock(
                pnm, sig, leg; carrier_frequency_hz=3000.0, hardware_fixed_grid=false,
            ))
        end
        return gc.CircuitStudy(
            gc.build_circuit(cb);
            start_time_s=0.0,
            stop_time_s=1.0 / frequency_hz,
            timestep_s=:automatic,
            integration_method=:automatic,
        )
    end

    @testset "Deterministic fingerprinting and single-parameter invalidation" begin
        base = build_parametric_pwm_converter()
        base_dup = build_parametric_pwm_converter()
        policy = ModelInitializationPolicy()

        fp1 = compute_initialization_fingerprint(base; policy=policy, engine_revision="revA", solver_revision="srev1")
        fp2 = compute_initialization_fingerprint(base_dup; policy=policy, engine_revision="revA", solver_revision="srev1")
        @test fp1.schema === :aimora_initialization_evidence_fingerprint_v2
        @test length(fp1.combined_sha256) == 64
        @test fp1 == fp2
        @test initialization_evidence_compatible(fp1, fp2).compatible

        # Every single physical or control perturbation must invalidate `:model_parameters`:
        perturbations = (
            (:frequency_hz, build_parametric_pwm_converter(; frequency_hz=60.0)),
            (:small_freq_perturbation, build_parametric_pwm_converter(; frequency_hz=50.001)),
            (:carrier_frequency_hz, build_parametric_pwm_converter(; carrier_frequency_hz=2500.0)),
            (:v_dc, build_parametric_pwm_converter(; v_dc=245.0)),
            (:c_dc, build_parametric_pwm_converter(; c_dc=2.05e-3)),
            (:r_filter, build_parametric_pwm_converter(; r_filter=0.26)),
            (:l_filter, build_parametric_pwm_converter(; l_filter=4.1e-3)),
            (:r_load, build_parametric_pwm_converter(; r_load=18.2)),
            (:kp, build_parametric_pwm_converter(; kp=0.041)),
            (:ki, build_parametric_pwm_converter(; ki=12.5)),
            (:i_ref_amp, build_parametric_pwm_converter(; i_ref_amp=6.1)),
            (:timestep_s, build_parametric_pwm_converter(; timestep_s=20.0e-6)),
            (:hardware_fixed_grid, build_parametric_pwm_converter(; hardware_fixed_grid=true)),
        )
        for (label, variant) in perturbations
            fp_var = compute_initialization_fingerprint(variant; policy=policy, engine_revision="revA", solver_revision="srev1")
            cmp = initialization_evidence_compatible(fp1, fp_var)
            @test !cmp.compatible
            @test :model_parameters in cmp.mismatched_components
        end

        # Policy changes invalidate `:policy`:
        tight_policy = ModelInitializationPolicy(absolute_state_tolerance=1.0e-6)
        fp_policy = compute_initialization_fingerprint(base; policy=tight_policy, engine_revision="revA", solver_revision="srev1")
        cmp_pol = initialization_evidence_compatible(fp1, fp_policy)
        @test !cmp_pol.compatible
        @test :policy in cmp_pol.mismatched_components

        # Execution semantics / revision / precision / backend changes invalidate `:execution_semantics`:
        for kwargs in (
            (; numerical_precision=:Float32, engine_revision="revA", solver_revision="srev1"),
            (; execution_backend_id=:cuda, engine_revision="revA", solver_revision="srev1"),
            (; engine_revision="revB", solver_revision="srev1"),
            (; engine_revision="revA", solver_revision="srev2"),
        )
            fp_sem = compute_initialization_fingerprint(base; policy=policy, kwargs...)
            cmp_sem = initialization_evidence_compatible(fp1, fp_sem)
            @test !cmp_sem.compatible
            @test :execution_semantics in cmp_sem.mismatched_components
        end
    end

    @testset "Cache hit, automatic stale eviction, and bounded capacity" begin
        cache = InitializationEvidenceCache(; max_entries=2)
        base = build_parametric_pwm_converter()
        perturbed = build_parametric_pwm_converter(; r_load=19.0)
        imb = build_imbalanced_three_phase_inverter()
        sel = select_initialization_strategy(base)

        mock_res = InitializedModelResult(
            (mock_prepared=true,),
            sel,
            base.analysis.state_roles,
            (status=:converged, converged=true),
        )
        rec = record_initialization_evidence!(cache, base, mock_res; target_key="pwm_slot", engine_revision="revA")
        @test rec.clean_seed

        hit = lookup_initialization_evidence(cache, base; target_key="pwm_slot", engine_revision="revA")
        @test hit.hit
        @test !hit.invalidated
        @test hit.record !== rec
        @test hit.record.fingerprint == rec.fingerprint
        @test cache.hit_count == 1

        # Perturbing one physical parameter automatically invalidates and evicts the stale slot:
        stale = lookup_initialization_evidence(cache, perturbed; target_key="pwm_slot", engine_revision="revA")
        @test !stale.hit
        @test stale.invalidated
        @test :model_parameters in stale.mismatched_components
        @test cache.invalidation_count == 1
        @test !haskey(cache.entries, "pwm_slot")

        # Bounded capacity evicts oldest entry cleanly:
        record_initialization_evidence!(cache, base, mock_res; target_key="k1")
        record_initialization_evidence!(cache, perturbed, mock_res; target_key="k2")
        record_initialization_evidence!(cache, imb, mock_res; target_key="k3")
        @test length(cache.entries) == 2
        @test !haskey(cache.entries, "k1")
        @test haskey(cache.entries, "k2") && haskey(cache.entries, "k3")
        @test invalidate_initialization_evidence!(cache; target_key="k2") == 1
        @test invalidate_initialization_evidence!(cache) == 1
        @test isempty(cache.entries)
    end

    @testset "Negative tests for incompatible and non-periodic operating conditions" begin
        # 1. Incommensurate frequencies (50 Hz + sqrt(2)*50 Hz):
        cb_inc = gc.CircuitBuilder(:neg_incommensurate_circuit)
        gc.add_voltage_source!(cb_inc, :V1, 1, 0; amplitude_v=100.0, frequency_hz=50.0, series_resistance_ohm=0.2)
        gc.add_voltage_source!(cb_inc, :V2, 2, 0; amplitude_v=50.0, frequency_hz=50.0 * sqrt(2.0), series_resistance_ohm=0.2)
        gc.add_resistor!(cb_inc, :R12, 1, 2; resistance_ohm=10.0)
        st_inc = gc.CircuitStudy(gc.build_circuit(cb_inc); start_time_s=0.0, stop_time_s=0.02, timestep_s=25.0e-6)
        sel_inc = select_initialization_strategy(st_inc)
        @test sel_inc.selected_strategy === TransientInitialization
        err_inc = try
            select_initialization_strategy(st_inc; strategy=PeriodicInitialization)
            nothing
        catch e
            e
        end
        @test err_inc isa gc.CircuitPeriodicInitializationError
        @test err_inc.diagnostic_code === :incommensurate_frequencies

        # 2. Non-integer fixed steps per period:
        cb_nonint = gc.CircuitBuilder(:neg_noninteger_steps)
        gc.add_voltage_source!(cb_nonint, :V1, 1, 0; amplitude_v=100.0, frequency_hz=50.0, series_resistance_ohm=0.2)
        gc.add_resistor!(cb_nonint, :R1, 1, 0; resistance_ohm=10.0)
        st_nonint = gc.CircuitStudy(gc.build_circuit(cb_nonint); start_time_s=0.0, stop_time_s=0.02, timestep_s=33.0e-6)
        err_nonint = try
            select_initialization_strategy(st_nonint; strategy=PeriodicInitialization)
            nothing
        catch e
            e
        end
        @test err_nonint isa gc.CircuitPeriodicInitializationError
        @test err_nonint.diagnostic_code === :non_integer_steps_per_period

        # 3. Pure DC source rejecting PeriodicInitialization override:
        cb_dc = gc.CircuitBuilder(:neg_pure_dc)
        gc.add_voltage_source!(cb_dc, :Vdc, 1, 0; dc_offset_v=120.0, series_resistance_ohm=0.2)
        gc.add_resistor!(cb_dc, :Rdc, 1, 0; resistance_ohm=12.0)
        st_dc = gc.CircuitStudy(gc.build_circuit(cb_dc); start_time_s=0.0, stop_time_s=0.02, timestep_s=50.0e-6)
        @test select_initialization_strategy(st_dc).selected_strategy === SteadyStateInitialization
        err_dc = try
            select_initialization_strategy(st_dc; strategy=PeriodicInitialization)
            nothing
        catch e
            e
        end
        @test err_dc isa gc.CircuitPeriodicInitializationError
        @test err_dc.diagnostic_code === :stationary_dc_circuit
    end

    @testset "Review hardening: closures, mutable isolation, revisions, kwargs, non-convergence, BigFloat" begin
        # 1. Two closures from the same factory with different captured gains MUST have distinct fingerprints:
        make_ctrl_fn(gain::Float64) = (s, u, t, dt) -> (s, Float64[gain * u[1]])
        cb_a = gc.CircuitBuilder(:closure_a)
        gc.add_voltage_source!(cb_a, :Vs, 1, 0; amplitude_v=100.0, frequency_hz=50.0, series_resistance_ohm=0.2)
        gc.add_resistor!(cb_a, :R1, 1, 0; resistance_ohm=10.0)
        push!(cb_a.controls, gc.CustomEquationControlBlock(:Ctrl, [:v1], [:cmd], make_ctrl_fn(1.5)))
        st_a = gc.CircuitStudy(gc.build_circuit(cb_a); start_time_s=0.0, stop_time_s=0.02, timestep_s=50.0e-6)

        cb_b = gc.CircuitBuilder(:closure_a)
        gc.add_voltage_source!(cb_b, :Vs, 1, 0; amplitude_v=100.0, frequency_hz=50.0, series_resistance_ohm=0.2)
        gc.add_resistor!(cb_b, :R1, 1, 0; resistance_ohm=10.0)
        push!(cb_b.controls, gc.CustomEquationControlBlock(:Ctrl, [:v1], [:cmd], make_ctrl_fn(2.5)))
        st_b = gc.CircuitStudy(gc.build_circuit(cb_b); start_time_s=0.0, stop_time_s=0.02, timestep_s=50.0e-6)

        fp_a = compute_initialization_fingerprint(st_a)
        fp_b = compute_initialization_fingerprint(st_b)
        @test fp_a.model_sha256 != fp_b.model_sha256
        @test fp_a.combined_sha256 != fp_b.combined_sha256

        # 2. Mutating a stored or returned cached object MUST NOT mutate the cache entry:
        cache = InitializationEvidenceCache(; max_entries=8)
        sel_a = select_initialization_strategy(st_a)
        mutable_payload = InitializedModelResult(
            (state=Float64[1.0, 2.0, 3.0],),
            sel_a,
            st_a.analysis.state_roles,
            (status=:converged, converged=true),
        )
        rec_stored = record_initialization_evidence!(cache, st_a, mutable_payload; target_key="mut_iso")
        mutable_payload.prepared.state[1] = 999.0
        rec_stored.result.prepared.state[2] = -888.0
        hit1 = lookup_initialization_evidence(cache, st_a; target_key="mut_iso")
        @test hit1.hit
        @test hit1.record.result.prepared.state == [1.0, 2.0, 3.0]
        hit1.record.result.prepared.state[3] = 777.0
        hit2 = lookup_initialization_evidence(cache, st_a; target_key="mut_iso")
        @test hit2.hit
        @test hit2.record.result.prepared.state == [1.0, 2.0, 3.0]

        # 3. Default revisions are auto-populated and non-empty; explicit empty revisions are refused for caching:
        @test_throws ArgumentError record_initialization_evidence!(
            cache, st_a, mutable_payload; target_key="empty_rev", engine_revision="",
        )
        @test_throws ArgumentError lookup_initialization_evidence(
            cache, st_a; target_key="empty_rev", solver_revision="",
        )

        # 4. Different keyword options (extra_options) MUST produce distinct fingerprints and invalidate cache:
        fp_opt1 = compute_initialization_fingerprint(st_a; extra_options=(warmup_periods=1,))
        fp_opt2 = compute_initialization_fingerprint(st_a; extra_options=(warmup_periods=2,))
        @test fp_opt1.policy_sha256 != fp_opt2.policy_sha256
        @test fp_opt1.combined_sha256 != fp_opt2.combined_sha256
        record_initialization_evidence!(
            cache, st_a, mutable_payload; target_key="opt_slot", extra_options=(warmup_periods=1,),
        )
        miss_opt = lookup_initialization_evidence(
            cache, st_a; target_key="opt_slot", extra_options=(warmup_periods=2,),
        )
        @test !miss_opt.hit
        @test miss_opt.invalidated
        @test :policy in miss_opt.mismatched_components

        # 5. Non-converged, unavailable, missing-prepared, unknown, or contradictory results MUST be refused without clobbering valid entries:
        sel = select_initialization_strategy(st_a)
        unavail = AIMORA.SolverUnavailableResult(:initialize_model, :periodic_initialization, :open_core, "no solver")
        invalid_candidates = Any[
            nothing,
            unavail,
            (foo=1,),
            (converged=true,),
            (converged=false, status=:failed, prepared=nothing),
            (converged=true, status=:failed, prepared=(ok=true,)),
            (converged=false, status=:converged, prepared=(ok=true,)),
            (converged=true, prepared=nothing),
            (converged=true, prepared=unavail),
            InitializedModelResult(nothing, sel, st_a.analysis.state_roles, (status=:converged, converged=true)),
            InitializedModelResult(unavail, sel, st_a.analysis.state_roles, (status=:converged, converged=true)),
            InitializedModelResult((dummy_prepared=true,), sel, st_a.analysis.state_roles, nothing),
            InitializedModelResult((dummy_prepared=true,), sel, st_a.analysis.state_roles, (status=:non_convergent, converged=false)),
            InitializedModelResult((dummy_prepared=true,), sel, st_a.analysis.state_roles, (status=:converged, converged=false)),
            InitializedModelResult((dummy_prepared=true,), sel, st_a.analysis.state_roles, (status=:failed, converged=true)),
        ]
        for bad in invalid_candidates
            @test_throws ArgumentError record_initialization_evidence!(
                cache, st_a, bad; target_key="nonconv_slot",
            )
            @test !haskey(cache.entries, "nonconv_slot")
            # Rejecting an invalid write onto an existing valid slot must preserve the valid entry:
            @test_throws ArgumentError record_initialization_evidence!(
                cache, st_a, bad; target_key="mut_iso",
            )
        end
        preserved = lookup_initialization_evidence(cache, st_a; target_key="mut_iso")
        @test preserved.hit
        @test preserved.record.result.prepared.state == [1.0, 2.0, 3.0]

        # Lookup also defends against invalid/corrupted records in cache and evicts them with :result_validity:
        fp_valid = compute_initialization_fingerprint(st_a)
        cache.entries["poisoned"] = InitializationEvidenceRecord(fp_valid, sel, unavail, true, "")
        push!(cache.insertion_order, "poisoned")
        poison_lookup = lookup_initialization_evidence(cache, st_a; target_key="poisoned")
        @test !poison_lookup.hit
        @test poison_lookup.invalidated
        @test :result_validity in poison_lookup.mismatched_components
        @test !haskey(cache.entries, "poisoned")

        # 6. BigFloat precision beyond Float64 mantissa is preserved in the fingerprint:
        bf1 = setprecision(BigFloat, 256) do; BigFloat(1) + ldexp(BigFloat(1), -100); end
        bf2 = setprecision(BigFloat, 256) do; BigFloat(1) + ldexp(BigFloat(1), -101); end
        @test Float64(bf1) == Float64(bf2)
        fp_bf1 = compute_initialization_fingerprint((x=bf1,))
        fp_bf2 = compute_initialization_fingerprint((x=bf2,))
        @test fp_bf1.model_sha256 != fp_bf2.model_sha256

        # 7. Redefining a function and changing a value held only in a type parameter both change the fingerprint:
        model_sha(x) = compute_initialization_fingerprint(x).model_sha256
        scratch = Module(:InitializationEvidenceScratch)
        Core.eval(scratch, :(law(u) = 2.0 * u))
        law = Core.eval(scratch, :law)
        original = Base.invokelatest(model_sha, (f=law,))
        @test Base.invokelatest(model_sha, (f=law,)) == original
        Core.eval(scratch, :(law(u) = 3.0 * u))
        @test Base.invokelatest(model_sha, (f=law,)) != original
        @test model_sha((v=Val(1),)) == model_sha((v=Val(1),))
        @test model_sha((v=Val(1),)) != model_sha((v=Val(2),))

        # 8. The default engine revision covers every engine source file, including the initialization solver:
        source = mktempdir()
        cp(joinpath(pkgdir(AIMORA), "src"), source; force=true)
        chmod(source, 0o755; recursive=true)
        solver_file = joinpath(source, "studies", "emt", "consistent_initialization", "general_framework.jl")
        before = AIMORA._engine_source_revision(source)
        @test before == AIMORA._engine_source_revision(source)
        open(io -> println(io, "# changed"), solver_file, "a")
        @test AIMORA._engine_source_revision(source) != before
    end

    if AIMORA.solver_available()
        @testset "With-solver perturbation robustness, clean-seed cache invalidation, and cold restart" begin
            cache = InitializationEvidenceCache(; max_entries=16)
            policy = ModelInitializationPolicy(
                strategy=AutomaticInitialization,
                maximum_iterations=16,
                relative_state_tolerance=5.0e-3,
                first_step_scaled_discontinuity_tolerance=1.0e-2,
            )

            # 1. Baseline 50 Hz converter: clean-seed default never serves cache even when populated.
            s50 = build_parametric_pwm_converter(; frequency_hz=50.0, r_load=18.0, kp=0.04)
            run1 = initialize_model_with_evidence(
                s50; policy=policy, cache=cache, target_key="conv", allow_cached=false, engine_revision="rev1",
            )
            @test run1.clean_seed
            @test !run1.from_cache
            @test run1.result.report !== nothing
            @test run1.result.report.status === :converged
            @test run1.result.report.maximum_kcl_residual_a <= 1.0e-7

            # Second call with allow_cached=false MUST still execute clean-seed (stale cache cannot mask regressions):
            run1_clean = initialize_model_with_evidence(
                s50; policy=policy, cache=cache, target_key="conv", allow_cached=false, engine_revision="rev1",
            )
            @test run1_clean.clean_seed
            @test !run1_clean.from_cache
            @test run1_clean.fingerprint == run1.fingerprint

            # Explicit allow_cached=true hits exact matching fingerprint and returns an isolated copy:
            run1_cached = initialize_model_with_evidence(
                s50; policy=policy, cache=cache, target_key="conv", allow_cached=true, engine_revision="rev1",
            )
            @test run1_cached.from_cache
            @test !run1_cached.invalidated
            @test run1_cached.fingerprint == run1.fingerprint
            AIMORA.advance_circuit_study!(run1_cached.result.prepared, 5)
            run1_cached_again = initialize_model_with_evidence(
                s50; policy=policy, cache=cache, target_key="conv", allow_cached=true, engine_revision="rev1",
            )
            @test run1_cached_again.from_cache
            @test run1_cached_again.result.prepared !== run1_cached.result.prepared
            @test run1_cached_again.result.prepared.accepted_step_index == run1.result.prepared.accepted_step_index
            @test run1_cached.result.prepared.accepted_step_index == run1.result.prepared.accepted_step_index + 5

            # Perturb R_load (+5%) and kp (+10%) with allow_cached=true -> automatic invalidation + clean-seed re-convergence!
            s50_pert = build_parametric_pwm_converter(; frequency_hz=50.0, r_load=18.9, kp=0.044)
            run_pert = initialize_model_with_evidence(
                s50_pert; policy=policy, cache=cache, target_key="conv", allow_cached=true, engine_revision="rev1",
            )
            @test !run_pert.from_cache
            @test run_pert.invalidated
            @test :model_parameters in run_pert.invalidated_components
            @test run_pert.clean_seed
            @test run_pert.result.report.status === :converged
            @test run_pert.result.report.maximum_kcl_residual_a <= 1.0e-7

            # Engine revision bump with identical model -> automatic invalidation of `:execution_semantics`!
            run_rev2 = initialize_model_with_evidence(
                s50_pert; policy=policy, cache=cache, target_key="conv", allow_cached=true, engine_revision="rev2",
            )
            @test !run_rev2.from_cache
            @test run_rev2.invalidated
            @test :execution_semantics in run_rev2.invalidated_components
            @test run_rev2.result.report.status === :converged

            # 2. Cross-frequency (60 Hz) + weaker/stronger filter impedance + 2400 Hz switching robustness:
            s60 = build_parametric_pwm_converter(;
                frequency_hz=60.0, carrier_frequency_hz=2400.0, v_dc=260.0, l_filter=5.0e-3, r_load=20.0,
            )
            run60 = initialize_model_with_evidence(s60; policy=policy, cache=cache, target_key="conv60")
            @test run60.result.selection.selected_strategy === PeriodicInitialization
            @test isapprox(run60.result.selection.fundamental_frequency_hz, 60.0; atol=1.0e-9)
            @test run60.result.report.status === :converged
            @test run60.result.report.maximum_kcl_residual_a <= 1.0e-7

            # Bit-for-bit cold restart on the 60 Hz perturbed converter:
            prep_full = deepcopy(run60.result.prepared)
            prep_half = deepcopy(run60.result.prepared)
            half_steps = div(round(Int, (1.0 / 60.0) / s60.timestep_s), 2)
            AIMORA.advance_circuit_study!(prep_half, half_steps)
            res_rt = mktempdir() do dir
                p = joinpath(dir, "rob60_half.bin")
                serialize(p, prep_half)
                AIMORA.execute_circuit_study!(deserialize(p))
            end
            res_full = AIMORA.execute_circuit_study!(prep_full)
            @test res_full.maximum_kcl_residual_a <= 1.0e-7
            @test res_rt.deterministic_signature_sha256 == res_full.deterministic_signature_sha256

            # 3. Phase-imbalanced 4-leg 60 Hz converter robustness:
            s_imb = build_imbalanced_three_phase_inverter(; frequency_hz=60.0, r_a=12.0, r_b=20.0, r_c=28.0)
            run_imb = initialize_model_with_evidence(s_imb; policy=policy, cache=cache, target_key="imb60")
            @test run_imb.result.report.status === :converged
            @test run_imb.result.report.maximum_kcl_residual_a <= 1.0e-7

            # 4. Transparent negative diagnostic on genuinely non-periodic (incommensurate-frequency) circuit:
            cb_inc_neg = gc.CircuitBuilder(:neg_diag_incommensurate)
            gc.add_voltage_source!(cb_inc_neg, :V1, 1, 0; amplitude_v=100.0, frequency_hz=50.0, series_resistance_ohm=0.2)
            gc.add_voltage_source!(cb_inc_neg, :V2, 2, 0; amplitude_v=50.0, frequency_hz=50.0 * sqrt(2.0), series_resistance_ohm=0.2)
            gc.add_resistor!(cb_inc_neg, :R12, 1, 2; resistance_ohm=10.0)
            st_inc_neg = gc.CircuitStudy(gc.build_circuit(cb_inc_neg); start_time_s=0.0, stop_time_s=0.02, timestep_s=25.0e-6)
            diag_res = initialize_model_with_evidence(
                st_inc_neg;
                strategy=PeriodicInitialization,
                cache=cache,
                target_key="neg_fail",
                on_nonconvergence=:diagnostic_report,
            )
            @test diag_res.result.prepared === nothing
            @test diag_res.result.report.status === :non_convergent
            @test diag_res.result.report.diagnostic_code === :incommensurate_frequencies
            @test !haskey(cache.entries, "neg_fail")
        end
    end
end
