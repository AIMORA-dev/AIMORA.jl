import SHA

"""Reproducible cryptographic fingerprint binding an accepted initialization result to its physical model, policy, options, and execution semantics."""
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

"""Versioned cache entry pairing an initialization fingerprint with an isolated snapshot of its accepted result and provenance metadata."""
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
       initialization_fingerprint_payload,
       compute_initialization_fingerprint,
       initialization_evidence_compatible,
       lookup_initialization_evidence,
       record_initialization_evidence!,
       invalidate_initialization_evidence!,
       initialize_model_with_evidence

const _ENGINE_REVISION_CACHE = Ref{Union{Nothing,String}}(nothing)

function _default_engine_revision()::String
    cached = _ENGINE_REVISION_CACHE[]
    cached !== nothing && return cached
    rev = _engine_source_revision(dirname(@__DIR__))
    _ENGINE_REVISION_CACHE[] = rev
    return rev
end

function _engine_source_revision(pkg_dir::AbstractString)::String
    ctx = SHA.SHA256_CTX()
    SHA.update!(ctx, b"aimora_engine_rev_v1\n")
    # Any engine source file can change the numerical result, so all of them count.
    for (directory, subdirectories, files) in walkdir(pkg_dir)
        sort!(subdirectories)
        for file in sort!(files)
            endswith(file, ".jl") || continue
            path = joinpath(directory, file)
            SHA.update!(ctx, Vector{UInt8}(codeunits(replace(relpath(path, pkg_dir), '\\' => '/'))))
            SHA.update!(ctx, b"\0")
            SHA.update!(ctx, read(path))
            SHA.update!(ctx, b"\n")
        end
    end
    return "aimora-src-" * bytes2hex(SHA.digest!(ctx))[1:16]
end

function _default_solver_revision(backend)::String
    backend === nothing && return "open_core:none"
    meta = try
        backend_metadata(backend)
    catch
        nothing
    end
    name_str = meta isa NamedTuple && hasproperty(meta, :name) ? string(meta.name) : _canonical_type_tag(backend)
    ver_str = meta isa NamedTuple && hasproperty(meta, :version) ? string(meta.version) : "0.0.0"
    sig_hex = try
        sig = _solver_checkpoint_source_signature(backend)
        sig isa AbstractVector{UInt8} ? bytes2hex(sig)[1:16] : string(sig)
    catch
        "nosig"
    end
    return string(name_str, "@", ver_str, ":", sig_hex)
end

function _resolve_revisions(
    engine_revision::Union{Nothing,AbstractString},
    solver_revision::Union{Nothing,AbstractString},
    backend;
    require_nonempty::Bool=false,
)
    eng = engine_revision === nothing ? _default_engine_revision() : String(engine_revision)
    sol = solver_revision === nothing ? _default_solver_revision(backend) : String(solver_revision)
    if require_nonempty
        isempty(strip(eng)) && throw(ArgumentError(
            "engine_revision must be non-empty when caching or looking up initialization evidence",
        ))
        isempty(strip(sol)) && throw(ArgumentError(
            "solver_revision must be non-empty when caching or looking up initialization evidence",
        ))
    end
    return eng, sol
end

function _canonical_type_tag(x)::String
    T = typeof(x)
    return string(Base.parentmodule(T), ".", nameof(T))
end

# `:module => nothing` prints fully qualified names, so the text does not depend on what `Main` imports.
_canonical_type_string(T)::String = sprint(show, T; context=:module => nothing)

# Feed the lowered body of each method that the function's own module defines, so redefining the
# function changes the digest. Code that the function calls is not followed.
function _feed_function_code!(ctx::SHA.SHA256_CTX, f::Function)
    if f isa Core.Builtin
        SHA.update!(ctx, Vector{UInt8}(codeunits(string(f, ";"))))
        return nothing
    end
    owner = parentmodule(typeof(f))
    for method in methods(f)
        method.module === owner || continue
        SHA.update!(ctx, Vector{UInt8}(codeunits(string(_canonical_type_string(method.sig), "="))))
        if isdefined(method, :source) && method.source !== nothing
            code = Base.uncompressed_ast(method).code
            SHA.update!(ctx, Vector{UInt8}(codeunits(sprint(show, code; context=:module => nothing))))
        end
        SHA.update!(ctx, b";")
    end
    return nothing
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
    elseif x isa Float64
        bits = isnan(x) ? UInt64(0x7ff8000000000000) : (x == 0.0 ? UInt64(0) : reinterpret(UInt64, x))
        SHA.update!(ctx, b"F64:")
        SHA.update!(ctx, reinterpret(UInt8, [htol(bits)]))
        SHA.update!(ctx, b";")
        return nothing
    elseif x isa Float32
        bits = isnan(x) ? UInt32(0x7fc00000) : (x == 0.0f0 ? UInt32(0) : reinterpret(UInt32, x))
        SHA.update!(ctx, b"F32:")
        SHA.update!(ctx, reinterpret(UInt8, [htol(bits)]))
        SHA.update!(ctx, b";")
        return nothing
    elseif x isa Float16
        bits = isnan(x) ? UInt16(0x7e00) : (x == Float16(0) ? UInt16(0) : reinterpret(UInt16, x))
        SHA.update!(ctx, b"F16:")
        SHA.update!(ctx, reinterpret(UInt8, [htol(bits)]))
        SHA.update!(ctx, b";")
        return nothing
    elseif x isa BigFloat
        SHA.update!(ctx, b"BF:")
        if isnan(x)
            SHA.update!(ctx, Vector{UInt8}(codeunits(string(precision(x), ":NaN;"))))
        elseif iszero(x)
            SHA.update!(ctx, Vector{UInt8}(codeunits(string(precision(x), ":0;"))))
        elseif isinf(x)
            SHA.update!(ctx, Vector{UInt8}(codeunits(string(precision(x), ":", signbit(x) ? "-Inf;" : "+Inf;"))))
        else
            SHA.update!(ctx, Vector{UInt8}(codeunits(string(precision(x), ":", string(x), ";"))))
        end
        return nothing
    elseif x isa AbstractFloat
        SHA.update!(ctx, b"F:")
        SHA.update!(ctx, Vector{UInt8}(codeunits(string(_canonical_type_tag(x), ":", isnan(x) ? "NaN" : (iszero(x) ? "0" : string(x)), ";"))))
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
        T = typeof(x)
        SHA.update!(ctx, b"Fn:")
        SHA.update!(ctx, Vector{UInt8}(codeunits(string(T, "{"))))
        _feed_function_code!(ctx, x)
        # Hash captured closure fields so closures with distinct captured values never collide.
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
        SHA.update!(ctx, Vector{UInt8}(codeunits(string(eltype(x), ":", size(x), ":"))))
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
    # The full type, because a value such as `Val(1)` exists only as a type parameter.
    SHA.update!(ctx, b"St:")
    SHA.update!(ctx, Vector{UInt8}(codeunits(_canonical_type_string(T))))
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

"""Return the canonical model payload hashed by `compute_initialization_fingerprint`; study types may specialize this hook to expose a stable public state/parameter description."""
function initialization_fingerprint_payload(target)
    if hasproperty(target, :runtime) && hasproperty(target.runtime, :study)
        return target.runtime.study
    end
    return target
end

function _backend_descriptor_string(backend)::String
    backend === nothing && return "open_core:none"
    return string(_canonical_type_tag(backend))
end

function _canonical_options_pairs(extra_options)
    pairs_vec = Pair{Symbol,Any}[Symbol(k) => v for (k, v) in pairs(extra_options)]
    sort!(pairs_vec; by=p -> String(p.first))
    return Tuple(pairs_vec)
end

const _VALID_INITIALIZATION_SUCCESS_STATUSES = (:converged, :prepared)

function _initialization_report_valid(rep)::Bool
    rep === nothing && return false
    rep isa SolverUnavailableResult && return false
    has_conv = hasproperty(rep, :converged)
    has_stat = hasproperty(rep, :status)
    if has_conv
        rep.converged === true || return false
    end
    if has_stat
        rep.status in _VALID_INITIALIZATION_SUCCESS_STATUSES || return false
    end
    return has_conv || has_stat
end

function _initialization_result_converged(result)::Bool
    result === nothing && return false
    result isa SolverUnavailableResult && return false
    if result isa InitializedModelResult
        result.prepared === nothing && return false
        result.prepared isa SolverUnavailableResult && return false
        rep = result.report
        rep === nothing && return false
        if hasproperty(rep, :converged) || hasproperty(rep, :status)
            return _initialization_report_valid(rep)
        end
        return result.selection.selected_strategy === SteadyStateInitialization
    end
    hasproperty(result, :prepared) || return false
    prep = result.prepared
    (prep === nothing || prep isa SolverUnavailableResult) && return false
    has_conv = hasproperty(result, :converged)
    has_stat = hasproperty(result, :status)
    has_rep = hasproperty(result, :report) && result.report !== nothing
    if has_conv
        result.converged === true || return false
    end
    if has_stat
        result.status in _VALID_INITIALIZATION_SUCCESS_STATUSES || return false
    end
    if has_rep
        _initialization_report_valid(result.report) || return false
    end
    return has_conv || has_stat || has_rep
end

function _clone_evidence_record(record::InitializationEvidenceRecord)::InitializationEvidenceRecord
    return InitializationEvidenceRecord(
        record.fingerprint,
        deepcopy(record.selection),
        deepcopy(record.result),
        record.clean_seed,
        record.recorded_at_utc,
    )
end

"""Compute a reproducible SHA-256 initialization fingerprint binding model physics, policy, keyword options, scheduling, precision, and backend revisions."""
function compute_initialization_fingerprint(
    target;
    policy::ModelInitializationPolicy=ModelInitializationPolicy(),
    backend=active_solver_backend(),
    numerical_precision::Symbol=:Float64,
    execution_backend_id::Symbol=:cpu,
    engine_revision::Union{Nothing,AbstractString}=nothing,
    solver_revision::Union{Nothing,AbstractString}=nothing,
    extra_options::NamedTuple=NamedTuple(),
)::InitializationEvidenceFingerprint
    canonical_target = initialization_fingerprint_payload(target)
    target_type = _canonical_type_tag(canonical_target)
    model_sha = _canonical_sha256(canonical_target)
    policy_sha = _canonical_sha256((policy=policy, extra_options=_canonical_options_pairs(extra_options)))

    eng_rev, sol_rev = _resolve_revisions(engine_revision, solver_revision, backend; require_nonempty=false)
    backend_name = _backend_descriptor_string(backend)
    semantics_payload = (
        solver_backend=backend_name,
        numerical_precision=numerical_precision,
        execution_backend_id=execution_backend_id,
        preserve_hardware_fixed_grid=policy.preserve_hardware_fixed_grid,
        adaptive_substepping=policy.adaptive_substepping,
        subtick_switching_resolution=policy.subtick_switching_resolution,
        engine_revision=eng_rev,
        solver_revision=sol_rev,
    )
    semantics_sha = _canonical_sha256(semantics_payload)

    combined_ctx = SHA.SHA256_CTX()
    for part in (
        "aimora_initialization_evidence_fingerprint_v2",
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
        :aimora_initialization_evidence_fingerprint_v2,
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
    engine_revision::Union{Nothing,AbstractString}=nothing,
    solver_revision::Union{Nothing,AbstractString}=nothing,
    extra_options::NamedTuple=NamedTuple(),
)
    current = compute_initialization_fingerprint(
        target;
        policy=policy,
        backend=backend,
        numerical_precision=numerical_precision,
        execution_backend_id=execution_backend_id,
        engine_revision=engine_revision,
        solver_revision=solver_revision,
        extra_options=extra_options,
    )
    return initialization_evidence_compatible(record.fingerprint, current)
end

function _cache_slot_key(target_key::Union{Nothing,AbstractString}, fp::InitializationEvidenceFingerprint)::String
    return target_key === nothing ? fp.combined_sha256 : String(target_key)
end

"""Look up a versioned initialization record, returning an isolated deep copy and automatically evicting stale entries whose fingerprint no longer matches."""
function lookup_initialization_evidence(
    cache::InitializationEvidenceCache,
    target;
    target_key::Union{Nothing,AbstractString}=nothing,
    policy::ModelInitializationPolicy=ModelInitializationPolicy(),
    backend=active_solver_backend(),
    numerical_precision::Symbol=:Float64,
    execution_backend_id::Symbol=:cpu,
    engine_revision::Union{Nothing,AbstractString}=nothing,
    solver_revision::Union{Nothing,AbstractString}=nothing,
    extra_options::NamedTuple=NamedTuple(),
)
    eng_rev, sol_rev = _resolve_revisions(engine_revision, solver_revision, backend; require_nonempty=true)
    current_fp = compute_initialization_fingerprint(
        target;
        policy=policy,
        backend=backend,
        numerical_precision=numerical_precision,
        execution_backend_id=execution_backend_id,
        engine_revision=eng_rev,
        solver_revision=sol_rev,
        extra_options=extra_options,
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
    if !_initialization_result_converged(stored.result)
        delete!(cache.entries, slot)
        filter!(!=(slot), cache.insertion_order)
        cache.invalidation_count += 1
        cache.miss_count += 1
        return (
            hit=false,
            invalidated=true,
            mismatched_components=Symbol[:result_validity],
            fingerprint=current_fp,
            record=nothing,
        )
    end
    compat = initialization_evidence_compatible(stored.fingerprint, current_fp)
    if compat.compatible
        cache.hit_count += 1
        return (
            hit=true,
            invalidated=false,
            mismatched_components=Symbol[],
            fingerprint=current_fp,
            record=_clone_evidence_record(stored),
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

"""Store an isolated snapshot of a converged initialization result under its versioned fingerprint, enforcing bounded cache capacity and non-empty revisions."""
function record_initialization_evidence!(
    cache::InitializationEvidenceCache,
    target,
    result;
    target_key::Union{Nothing,AbstractString}=nothing,
    policy::ModelInitializationPolicy=ModelInitializationPolicy(),
    backend=active_solver_backend(),
    numerical_precision::Symbol=:Float64,
    execution_backend_id::Symbol=:cpu,
    engine_revision::Union{Nothing,AbstractString}=nothing,
    solver_revision::Union{Nothing,AbstractString}=nothing,
    extra_options::NamedTuple=NamedTuple(),
    clean_seed::Bool=true,
    recorded_at_utc::AbstractString="",
)::InitializationEvidenceRecord
    if !_initialization_result_converged(result)
        throw(ArgumentError(
            "cannot record unsupported, unavailable, non-converged, or inconsistent initialization result in InitializationEvidenceCache",
        ))
    end
    eng_rev, sol_rev = _resolve_revisions(engine_revision, solver_revision, backend; require_nonempty=true)
    fp = compute_initialization_fingerprint(
        target;
        policy=policy,
        backend=backend,
        numerical_precision=numerical_precision,
        execution_backend_id=execution_backend_id,
        engine_revision=eng_rev,
        solver_revision=sol_rev,
        extra_options=extra_options,
    )
    selection = hasproperty(result, :selection) ? result.selection : select_initialization_strategy(
        target;
        strategy=policy.strategy,
        preserve_hardware_fixed_grid=policy.preserve_hardware_fixed_grid,
    )
    stored_record = InitializationEvidenceRecord(
        fp,
        deepcopy(selection),
        deepcopy(result),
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
    cache.entries[slot] = stored_record
    push!(cache.insertion_order, slot)
    return _clone_evidence_record(stored_record)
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
    engine_revision::Union{Nothing,AbstractString}=nothing,
    solver_revision::Union{Nothing,AbstractString}=nothing,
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
    extra_opts = merge((on_nonconvergence=on_nonconvergence,), NamedTuple(kwargs))
    backend = active_solver_backend()
    eng_rev, sol_rev = _resolve_revisions(
        engine_revision,
        solver_revision,
        backend;
        require_nonempty=(cache !== nothing),
    )
    fp = compute_initialization_fingerprint(
        target;
        policy=resolved_policy,
        backend=backend,
        numerical_precision=numerical_precision,
        execution_backend_id=execution_backend_id,
        engine_revision=eng_rev,
        solver_revision=sol_rev,
        extra_options=extra_opts,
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
            engine_revision=eng_rev,
            solver_revision=sol_rev,
            extra_options=extra_opts,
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
    if cache !== nothing &&
       result isa InitializedModelResult &&
       result.prepared !== nothing &&
       _initialization_result_converged(result)
        record_initialization_evidence!(
            cache,
            target,
            result;
            target_key=target_key,
            policy=resolved_policy,
            backend=backend,
            numerical_precision=numerical_precision,
            execution_backend_id=execution_backend_id,
            engine_revision=eng_rev,
            solver_revision=sol_rev,
            extra_options=extra_opts,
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
