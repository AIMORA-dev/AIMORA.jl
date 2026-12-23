import SHA

"""Reproducible cryptographic fingerprint binding an accepted initialization result to its physical model, policy, and execution semantics."""
struct InitializationEvidenceFingerprint
    schema::Symbol
    target_type::String
    model_sha256::String
    policy_sha256::String
    execution_semantics_sha256::String
    combined_sha256::String
    numerical_precision::Symbol
    solver_backend_name::String
    preserve_hardware_fixed_grid::Bool
end

"""Versioned cache entry pairing an initialization fingerprint with its accepted result and provenance metadata."""
struct InitializationEvidenceRecord
    fingerprint::InitializationEvidenceFingerprint
    selection::ModelInitializationSelection
    result::Any
    clean_seed::Bool
    recorded_at_utc::String
end

"""Bounded in-memory cache of versioned initialization evidence with automatic invalidation on material changes."""
mutable struct InitializationEvidenceCache
    max_entries::Int
    entries::Dict{String,InitializationEvidenceRecord}
    insertion_order::Vector{String}
    hit_count::Int
    miss_count::Int
    invalidation_count::Int
end

function InitializationEvidenceCache(; max_entries::Int=64)
    max_entries >= 1 || throw(ArgumentError("max_entries must be >= 1"))
    return InitializationEvidenceCache(
        max_entries,
        Dict{String,InitializationEvidenceRecord}(),
        String[],
        0,
        0,
        0,
    )
end

export InitializationEvidenceFingerprint,
       InitializationEvidenceRecord,
       InitializationEvidenceCache,
       compute_initialization_fingerprint,
       initialization_evidence_compatible,
       lookup_initialization_evidence,
       record_initialization_evidence!,
       invalidate_initialization_evidence!,
       initialize_model_with_evidence

function _canonical_type_tag(x)::String
    T = typeof(x)
    return string(Base.parentmodule(T), ".", nameof(T))
end

function _feed_canonical_bytes!(ctx::SHA.SHA256_CTX, x, seen::IdDict{Any,Int})
    if x === nothing
        SHA.update!(ctx, b"N;")
        return nothing
    elseif x isa Bool
        SHA.update!(ctx, x ? b"B1;" : b"B0;")
        return nothing
    elseif x isa Symbol
        s = String(x)
        SHA.update!(ctx, b"Y:")
        SHA.update!(ctx, Vector{UInt8}(codeunits(string(ncodeunits(s), ":", s, ";"))))
        return nothing
    elseif x isa AbstractString
        s = String(x)
        SHA.update!(ctx, b"S:")
        SHA.update!(ctx, Vector{UInt8}(codeunits(string(ncodeunits(s), ":", s, ";"))))
        return nothing
    elseif x isa Integer
        SHA.update!(ctx, b"I:")
        SHA.update!(ctx, Vector{UInt8}(codeunits(string(typeof(x), ":", x, ";"))))
        return nothing
    elseif x isa AbstractFloat
        v = Float64(x)
        # Normalize -0.0 to +0.0 and canonicalize NaN while keeping bit-exact sensitivity to finite values.
        bits = isnan(v) ? UInt64(0x7ff8000000000000) : (v == 0.0 ? UInt64(0) : reinterpret(UInt64, v))
        SHA.update!(ctx, b"F:")
        SHA.update!(ctx, reinterpret(UInt8, [htol(bits)]))
        SHA.update!(ctx, b";")
        return nothing
    elseif x isa Complex
        SHA.update!(ctx, b"C(")
        _feed_canonical_bytes!(ctx, real(x), seen)
        _feed_canonical_bytes!(ctx, imag(x), seen)
        SHA.update!(ctx, b");")
        return nothing
    elseif x isa Enum
        SHA.update!(ctx, b"E:")
        SHA.update!(ctx, Vector{UInt8}(codeunits(string(_canonical_type_tag(x), ":", Integer(x), ";"))))
        return nothing
    elseif x isa DataType || x isa UnionAll
        SHA.update!(ctx, b"T:")
        SHA.update!(ctx, Vector{UInt8}(codeunits(string(x, ";"))))
        return nothing
    elseif x isa Function
        SHA.update!(ctx, b"Fn:")
        SHA.update!(ctx, Vector{UInt8}(codeunits(string(typeof(x), ";"))))
        return nothing
    elseif x isa Tuple
        SHA.update!(ctx, b"Tu[")
        SHA.update!(ctx, Vector{UInt8}(codeunits(string(length(x), ":"))))
        for item in x
            _feed_canonical_bytes!(ctx, item, seen)
        end
        SHA.update!(ctx, b"];")
        return nothing
    elseif x isa NamedTuple
        SHA.update!(ctx, b"NT{")
        for (k, v) in pairs(x)
            _feed_canonical_bytes!(ctx, k, seen)
            _feed_canonical_bytes!(ctx, v, seen)
        end
        SHA.update!(ctx, b"};")
        return nothing
    elseif x isa AbstractArray
        SHA.update!(ctx, b"A[")
        SHA.update!(ctx, Vector{UInt8}(codeunits(string(size(x), ":"))))
        for item in x
            _feed_canonical_bytes!(ctx, item, seen)
        end
        SHA.update!(ctx, b"];")
        return nothing
    elseif x isa AbstractDict
        SHA.update!(ctx, b"D{")
        ks = sort!(collect(keys(x)); by=k -> string(typeof(k), ":", k))
        for k in ks
            _feed_canonical_bytes!(ctx, k, seen)
            _feed_canonical_bytes!(ctx, x[k], seen)
        end
        SHA.update!(ctx, b"};")
        return nothing
    elseif x isa AbstractSet
        SHA.update!(ctx, b"Set{")
        elems = sort!(collect(x); by=v -> string(typeof(v), ":", v))
        for v in elems
            _feed_canonical_bytes!(ctx, v, seen)
        end
        SHA.update!(ctx, b"};")
        return nothing
    end

    # Composite struct (immutable or mutable); break reference cycles deterministically.
    T = typeof(x)
    if ismutabletype(T)
        if haskey(seen, x)
            SHA.update!(ctx, Vector{UInt8}(codeunits(string("Ref:", seen[x], ";"))))
            return nothing
        end
        seen[x] = length(seen) + 1
    end
    SHA.update!(ctx, b"St:")
    SHA.update!(ctx, Vector{UInt8}(codeunits(_canonical_type_tag(x))))
    SHA.update!(ctx, b"{")
    for fname in fieldnames(T)
        SHA.update!(ctx, Vector{UInt8}(codeunits(String(fname))))
        SHA.update!(ctx, b"=")
        if isdefined(x, fname)
            _feed_canonical_bytes!(ctx, getfield(x, fname), seen)
        else
            SHA.update!(ctx, b"#undef;")
        end
    end
    SHA.update!(ctx, b"};")
    return nothing
end

function _canonical_sha256(x)::String
    ctx = SHA.SHA256_CTX()
    _feed_canonical_bytes!(ctx, x, IdDict{Any,Int}())
    return bytes2hex(SHA.digest!(ctx))
end

function _fingerprint_target_object(target)
    if hasproperty(target, :runtime) && hasproperty(target.runtime, :study)
        return target.runtime.study
    end
    return target
end

function _backend_descriptor_string(backend)::String
    backend === nothing && return "open_core:none"
    return string(_canonical_type_tag(backend))
end

"""Compute a reproducible SHA-256 initialization fingerprint binding model physics, policy, scheduling, precision, and backend semantics."""
function compute_initialization_fingerprint(
    target;
    policy::ModelInitializationPolicy=ModelInitializationPolicy(),
    backend=active_solver_backend(),
    numerical_precision::Symbol=:Float64,
    execution_backend_id::Symbol=:cpu,
    engine_revision::AbstractString="",
    solver_revision::AbstractString="",
)::InitializationEvidenceFingerprint
    canonical_target = _fingerprint_target_object(target)
    target_type = _canonical_type_tag(canonical_target)
    model_sha = _canonical_sha256(canonical_target)
    policy_sha = _canonical_sha256(policy)

    backend_name = _backend_descriptor_string(backend)
    semantics_payload = (
        solver_backend=backend_name,
        numerical_precision=numerical_precision,
        execution_backend_id=execution_backend_id,
        preserve_hardware_fixed_grid=policy.preserve_hardware_fixed_grid,
        adaptive_substepping=policy.adaptive_substepping,
        subtick_switching_resolution=policy.subtick_switching_resolution,
        engine_revision=String(engine_revision),
        solver_revision=String(solver_revision),
    )
    semantics_sha = _canonical_sha256(semantics_payload)

    combined_ctx = SHA.SHA256_CTX()
    for part in (
        "aimora_initialization_evidence_fingerprint_v1",
        target_type,
        model_sha,
        policy_sha,
        semantics_sha,
    )
        SHA.update!(combined_ctx, Vector{UInt8}(codeunits(part)))
        SHA.update!(combined_ctx, b"\n")
    end
    combined_sha = bytes2hex(SHA.digest!(combined_ctx))

    return InitializationEvidenceFingerprint(
        :aimora_initialization_evidence_fingerprint_v1,
        target_type,
        model_sha,
        policy_sha,
        semantics_sha,
        combined_sha,
        numerical_precision,
        backend_name,
        policy.preserve_hardware_fixed_grid,
    )
end

"""Check whether a cached initialization fingerprint or record remains valid for `target`, returning mismatched domains on invalidation."""
function initialization_evidence_compatible(
    stored::InitializationEvidenceFingerprint,
    current::InitializationEvidenceFingerprint,
)
    mismatches = Symbol[]
    stored.schema === current.schema || push!(mismatches, :schema)
    stored.target_type == current.target_type || push!(mismatches, :target_type)
    stored.model_sha256 == current.model_sha256 || push!(mismatches, :model_parameters)
    stored.policy_sha256 == current.policy_sha256 || push!(mismatches, :policy)
    stored.execution_semantics_sha256 == current.execution_semantics_sha256 ||
        push!(mismatches, :execution_semantics)
    compatible = isempty(mismatches) && stored.combined_sha256 == current.combined_sha256
    if !compatible && isempty(mismatches)
        push!(mismatches, :combined_digest)
    end
    return (compatible=compatible, mismatched_components=mismatches)
end

function initialization_evidence_compatible(
    record::InitializationEvidenceRecord,
    target;
    policy::ModelInitializationPolicy=ModelInitializationPolicy(),
    backend=active_solver_backend(),
    numerical_precision::Symbol=:Float64,
    execution_backend_id::Symbol=:cpu,
    engine_revision::AbstractString="",
    solver_revision::AbstractString="",
)
    current = compute_initialization_fingerprint(
        target;
        policy=policy,
        backend=backend,
        numerical_precision=numerical_precision,
        execution_backend_id=execution_backend_id,
        engine_revision=engine_revision,
        solver_revision=solver_revision,
    )
    return initialization_evidence_compatible(record.fingerprint, current)
end

function _cache_slot_key(target_key::Union{Nothing,AbstractString}, fp::InitializationEvidenceFingerprint)::String
    return target_key === nothing ? fp.combined_sha256 : String(target_key)
end

"""Look up a versioned initialization record, automatically invalidating and evicting stale entries whose fingerprint no longer matches."""
function lookup_initialization_evidence(
    cache::InitializationEvidenceCache,
    target;
    target_key::Union{Nothing,AbstractString}=nothing,
    policy::ModelInitializationPolicy=ModelInitializationPolicy(),
    backend=active_solver_backend(),
    numerical_precision::Symbol=:Float64,
    execution_backend_id::Symbol=:cpu,
    engine_revision::AbstractString="",
    solver_revision::AbstractString="",
)
    current_fp = compute_initialization_fingerprint(
        target;
        policy=policy,
        backend=backend,
        numerical_precision=numerical_precision,
        execution_backend_id=execution_backend_id,
        engine_revision=engine_revision,
        solver_revision=solver_revision,
    )
    slot = _cache_slot_key(target_key, current_fp)
    if !haskey(cache.entries, slot)
        cache.miss_count += 1
        return (
            hit=false,
            invalidated=false,
            mismatched_components=Symbol[],
            fingerprint=current_fp,
            record=nothing,
        )
    end
    stored = cache.entries[slot]
    compat = initialization_evidence_compatible(stored.fingerprint, current_fp)
    if compat.compatible
        cache.hit_count += 1
        return (
            hit=true,
            invalidated=false,
            mismatched_components=Symbol[],
            fingerprint=current_fp,
            record=stored,
        )
    end
    delete!(cache.entries, slot)
    filter!(!=(slot), cache.insertion_order)
    cache.invalidation_count += 1
    cache.miss_count += 1
    return (
        hit=false,
        invalidated=true,
        mismatched_components=compat.mismatched_components,
        fingerprint=current_fp,
        record=nothing,
    )
end

"""Store a verified initialization result under its versioned fingerprint, enforcing bounded cache capacity."""
function record_initialization_evidence!(
    cache::InitializationEvidenceCache,
    target,
    result;
    target_key::Union{Nothing,AbstractString}=nothing,
    policy::ModelInitializationPolicy=ModelInitializationPolicy(),
    backend=active_solver_backend(),
    numerical_precision::Symbol=:Float64,
    execution_backend_id::Symbol=:cpu,
    engine_revision::AbstractString="",
    solver_revision::AbstractString="",
    clean_seed::Bool=true,
    recorded_at_utc::AbstractString="",
)::InitializationEvidenceRecord
    fp = compute_initialization_fingerprint(
        target;
        policy=policy,
        backend=backend,
        numerical_precision=numerical_precision,
        execution_backend_id=execution_backend_id,
        engine_revision=engine_revision,
        solver_revision=solver_revision,
    )
    selection = hasproperty(result, :selection) ? result.selection : select_initialization_strategy(
        target;
        strategy=policy.strategy,
        preserve_hardware_fixed_grid=policy.preserve_hardware_fixed_grid,
    )
    record = InitializationEvidenceRecord(
        fp,
        selection,
        result,
        clean_seed,
        String(recorded_at_utc),
    )
    slot = _cache_slot_key(target_key, fp)
    if haskey(cache.entries, slot)
        filter!(!=(slot), cache.insertion_order)
    elseif length(cache.entries) >= cache.max_entries && !isempty(cache.insertion_order)
        evicted = popfirst!(cache.insertion_order)
        delete!(cache.entries, evicted)
    end
    cache.entries[slot] = record
    push!(cache.insertion_order, slot)
    return record
end

"""Explicitly invalidate one slot or all entries in an initialization evidence cache."""
function invalidate_initialization_evidence!(
    cache::InitializationEvidenceCache;
    target_key::Union{Nothing,AbstractString}=nothing,
)::Int
    if target_key === nothing
        removed = length(cache.entries)
        empty!(cache.entries)
        empty!(cache.insertion_order)
        cache.invalidation_count += removed
        return removed
    end
    slot = String(target_key)
    if haskey(cache.entries, slot)
        delete!(cache.entries, slot)
        filter!(!=(slot), cache.insertion_order)
        cache.invalidation_count += 1
        return 1
    end
    return 0
end

"""Initialize a model with versioned evidence fingerprinting; defaults to clean-seed execution (`allow_cached=false`) so cached results never mask regressions."""
function initialize_model_with_evidence(
    target;
    strategy::Union{ModelInitializationStrategy,Symbol}=AutomaticInitialization,
    policy::Union{Nothing,ModelInitializationPolicy}=nothing,
    cache::Union{Nothing,InitializationEvidenceCache}=nothing,
    target_key::Union{Nothing,AbstractString}=nothing,
    allow_cached::Bool=false,
    numerical_precision::Symbol=:Float64,
    execution_backend_id::Symbol=:cpu,
    engine_revision::AbstractString="",
    solver_revision::AbstractString="",
    on_nonconvergence::Symbol=:throw,
    kwargs...,
)
    resolved_policy = if policy === nothing
        ModelInitializationPolicy(; strategy=strategy)
    elseif strategy === AutomaticInitialization || model_initialization_strategy(strategy) === policy.strategy
        policy
    else
        ModelInitializationPolicy(
            strategy=strategy,
            maximum_iterations=policy.maximum_iterations,
            absolute_state_tolerance=policy.absolute_state_tolerance,
            relative_state_tolerance=policy.relative_state_tolerance,
            first_step_scaled_discontinuity_tolerance=
                policy.first_step_scaled_discontinuity_tolerance,
            fast_slow_acceleration=policy.fast_slow_acceleration,
            linear_propagator_closure=policy.linear_propagator_closure,
            subtick_switching_resolution=policy.subtick_switching_resolution,
            adaptive_substepping=policy.adaptive_substepping,
            preserve_hardware_fixed_grid=policy.preserve_hardware_fixed_grid,
            fast_mode_decay_threshold=policy.fast_mode_decay_threshold,
        )
    end
    backend = active_solver_backend()
    fp = compute_initialization_fingerprint(
        target;
        policy=resolved_policy,
        backend=backend,
        numerical_precision=numerical_precision,
        execution_backend_id=execution_backend_id,
        engine_revision=engine_revision,
        solver_revision=solver_revision,
    )

    invalidated_components = Symbol[]
    if cache !== nothing && allow_cached
        lookup = lookup_initialization_evidence(
            cache,
            target;
            target_key=target_key,
            policy=resolved_policy,
            backend=backend,
            numerical_precision=numerical_precision,
            execution_backend_id=execution_backend_id,
            engine_revision=engine_revision,
            solver_revision=solver_revision,
        )
        if lookup.hit && lookup.record !== nothing
            return (
                result=lookup.record.result,
                fingerprint=lookup.fingerprint,
                from_cache=true,
                invalidated=false,
                invalidated_components=Symbol[],
                clean_seed=false,
            )
        elseif lookup.invalidated
            append!(invalidated_components, lookup.mismatched_components)
        end
    end

    result = initialize_model(
        target;
        strategy=resolved_policy.strategy,
        policy=resolved_policy,
        on_nonconvergence=on_nonconvergence,
        kwargs...,
    )
    if cache !== nothing && result isa InitializedModelResult && result.prepared !== nothing
        record_initialization_evidence!(
            cache,
            target,
            result;
            target_key=target_key,
            policy=resolved_policy,
            backend=backend,
            numerical_precision=numerical_precision,
            execution_backend_id=execution_backend_id,
            engine_revision=engine_revision,
            solver_revision=solver_revision,
            clean_seed=true,
        )
    end
    return (
        result=result,
        fingerprint=fp,
        from_cache=false,
        invalidated=!isempty(invalidated_components),
        invalidated_components=invalidated_components,
        clean_seed=true,
    )
end
