const _EMT_CHECKPOINT_MAGIC = collect(codeunits("AIMORA-EMT-CHECKPOINT"))
const _EMT_CHECKPOINT_SCHEMA = UInt32(1)
const _EMT_MACHINE_CHECKPOINT_SCHEMA = UInt32(2)
const _EMT_CHECKPOINT_DIGEST_BYTES = 32
const _EMT_CHECKPOINT_HEADER_BYTES =
    length(_EMT_CHECKPOINT_MAGIC) + sizeof(UInt32) + sizeof(UInt64) +
    _EMT_CHECKPOINT_DIGEST_BYTES

struct EMTBinaryCheckpoint{W}
    schema::UInt32
    julia_major::UInt32
    julia_minor::UInt32
    julia_patch::UInt32
    word_size::Int
    little_endian::Bool
    topology_fingerprint::String
    workspace::W
end

function _write_checkpoint_integer(io::IO, value::T) where {T<:Unsigned}
    for shift in 0:8:(8 * sizeof(T) - 8)
        write(io, UInt8((value >> shift) & T(0xff)))
    end
    return nothing
end

function _read_checkpoint_integer(io::IO, ::Type{T}) where {T<:Unsigned}
    value = zero(T)
    for shift in 0:8:(8 * sizeof(T) - 8)
        eof(io) && throw(ArgumentError("EMT checkpoint header is truncated"))
        value |= T(read(io, UInt8)) << shift
    end
    return value
end

function _emt_checkpoint_topology_fingerprint(workspace::EMTStudyWorkspace)
    context = workspace.runtime.context
    element_owner_names = String[
        String(nameof(typeof(element)))
        for element in context.system.elements
    ]
    fields = String[
        "aimora.emt.topology.v1",
        string(context.dt_s),
        string(context.system.node_count),
        join(string.(context.node_names), "\u001f"),
        join(string.(context.element_names), "\u001f"),
        join(element_owner_names, "\u001f"),
        join(string.(workspace.runtime.plan.switch_names), "\u001f"),
        join(string.(workspace.runtime.plan.source_names), "\u001f"),
    ]
    return bytes2hex(sha256(codeunits(join(fields, "\u001e"))))
end

function _validate_emt_checkpoint_workspace(workspace::EMTStudyWorkspace)
    workspace.execution_mode === :monolithic || throw(ArgumentError(
        workspace.execution_mode === :hybrid ?
        "local trusted EMT checkpoints cannot capture hybrid execution without its coordinating integrator; use a portable hybrid snapshot" :
        "local trusted EMT checkpoints require a completed monolithic execution",
    ))
    workspace.ready && throw(ArgumentError(
        "EMT checkpoint requires an evaluated workspace",
    ))
    context = workspace.runtime.context
    context.step_index == context.step_count + 1 || throw(ArgumentError(
        "EMT checkpoint requires a completed timestep horizon",
    ))
    context.trace_write_index == length(context.recorded_step_indices) + 1 ||
        throw(ArgumentError("EMT checkpoint trace storage is incomplete"))
    isempty(context.recorded_step_indices) && throw(ArgumentError(
        "EMT checkpoint requires at least one accepted trace sample",
    ))
    last(context.recorded_step_indices) == context.step_count || throw(ArgumentError(
        "EMT checkpoint does not contain its final accepted timestep",
    ))
    all(isfinite, context.system.v) ||
        throw(ArgumentError("EMT checkpoint node state is nonfinite"))
    _check_prepared_runtime_aliases(workspace.runtime)
    return workspace
end

function _emt_checkpoint_topology_fingerprint(workspace::_SynchronousMachineDeckWorkspace)
    context = workspace.context
    return bytes2hex(_emt_initialization_state_digest((
        workspace.model_fingerprint, workspace.parameters, workspace.network.terminal_nodes,
        context.node_names, context.element_names, [string(typeof(element)) for element in context.system.elements],
        context.dt_s, context.step_count, context.recorded_step_indices,
    )))
end

function _validate_emt_checkpoint_workspace(workspace::_SynchronousMachineDeckWorkspace)
    workspace.usable && workspace.model_fingerprint !== nothing || throw(ArgumentError(
        "machine checkpoint requires an accepted prepared Type 59 workspace",
    ))
    DeckParser.assert_deck_valid!(workspace.parsed)
    workspace.network.source_type == 59 &&
        _machine_deck_model_fingerprint(workspace.parsed) == workspace.model_fingerprint ||
        throw(ArgumentError("machine checkpoint model fingerprint does not match its deck"))
    context = workspace.context
    step = workspace.accepted_step
    0 < step <= context.step_count && context.step_index == step + 1 &&
        context.dt_s == workspace.parameters.dt_s &&
        context.t_s == min(step + 1, context.step_count) * context.dt_s ||
        throw(ArgumentError("machine checkpoint has an inconsistent accepted step or clock"))
    records = workspace.records
    records.recorded_steps == context.recorded_step_indices ||
        throw(ArgumentError("machine checkpoint recorder schedules disagree"))
    position = searchsortedlast(records.recorded_steps, step) + 1
    workspace.next_record_position == context.trace_write_index == position ||
        throw(ArgumentError("machine checkpoint has an inconsistent recorder cursor"))
    workspace.state.call_count == step + 1 ||
        throw(ArgumentError("machine checkpoint has an inconsistent machine call count"))
    control = workspace.control_runtime
    expected_control_count = control === nothing ? 0 : step + 1
    workspace.control_system_step_count == expected_control_count &&
        (control === nothing || control.state.deltat_s == context.dt_s) ||
        throw(ArgumentError("machine checkpoint has an inconsistent control clock"))
    all(isfinite, context.system.v) && all(isfinite, workspace.state.current_history) ||
        throw(ArgumentError("machine checkpoint has a nonfinite accepted state"))
    _check_emt_context_aliases(context)
    return workspace
end

"""
    write_emt_checkpoint(path, workspace)

Write a completed typed Julia EMT workspace to an integrity-checked binary
checkpoint. The format owns Julia state and deliberately does not reproduce a
Fortran COMMON-memory dump. Checkpoint files are trusted simulation artifacts,
not a safe interchange format for untrusted input.
"""
function write_emt_checkpoint(
    path::AbstractString,
    workspace::EMTStudyWorkspace,
)
    return _write_emt_checkpoint(path, workspace, _EMT_CHECKPOINT_SCHEMA)
end

function write_emt_checkpoint(path::AbstractString, workspace::_SynchronousMachineDeckWorkspace)
    return _write_emt_checkpoint(path, workspace, _EMT_MACHINE_CHECKPOINT_SCHEMA)
end

function _write_emt_checkpoint(path::AbstractString, workspace, schema::UInt32)
    _validate_emt_checkpoint_workspace(workspace)
    payload = EMTBinaryCheckpoint(
        schema,
        VERSION.major,
        VERSION.minor,
        VERSION.patch,
        Sys.WORD_SIZE,
        ENDIAN_BOM == 0x04030201,
        _emt_checkpoint_topology_fingerprint(workspace),
        workspace,
    )
    payload_io = IOBuffer()
    serialize(payload_io, payload)
    payload_bytes = take!(payload_io)
    digest = sha256(payload_bytes)
    output_path = abspath(String(path))
    mkpath(dirname(output_path))
    temporary_path, io = mktemp(dirname(output_path))
    try
        write(io, _EMT_CHECKPOINT_MAGIC)
        _write_checkpoint_integer(io, schema)
        _write_checkpoint_integer(io, UInt64(length(payload_bytes)))
        write(io, digest)
        write(io, payload_bytes)
        close(io)
        mv(temporary_path, output_path; force = true)
    catch
        isopen(io) && close(io)
        isfile(temporary_path) && rm(temporary_path; force = true)
        rethrow()
    end
    return output_path
end

"""
    read_emt_checkpoint(path; max_payload_bytes=8_000_000_000)

Read and validate an AIMORA EMT checkpoint in a fresh Julia process.
"""
function read_emt_checkpoint(
    path::AbstractString;
    max_payload_bytes::Integer = 8_000_000_000,
)
    max_payload_bytes > 0 ||
        throw(ArgumentError("checkpoint payload limit must be positive"))
    input_path = abspath(String(path))
    isfile(input_path) ||
        throw(ArgumentError("EMT checkpoint file does not exist: $input_path"))
    filesize(input_path) >= _EMT_CHECKPOINT_HEADER_BYTES ||
        throw(ArgumentError("EMT checkpoint file is shorter than its header"))
    schema, payload_bytes = open(input_path, "r") do io
        magic = read(io, length(_EMT_CHECKPOINT_MAGIC))
        magic == _EMT_CHECKPOINT_MAGIC ||
            throw(ArgumentError("file is not an AIMORA EMT checkpoint"))
        schema = _read_checkpoint_integer(io, UInt32)
        schema in (_EMT_CHECKPOINT_SCHEMA, _EMT_MACHINE_CHECKPOINT_SCHEMA) || throw(ArgumentError(
            "unsupported EMT checkpoint schema $schema",
        ))
        payload_length = _read_checkpoint_integer(io, UInt64)
        payload_length <= UInt64(max_payload_bytes) || throw(ArgumentError(
            "EMT checkpoint payload exceeds the configured byte limit",
        ))
        payload_length <= UInt64(typemax(Int)) || throw(ArgumentError(
            "EMT checkpoint payload cannot be addressed by this Julia process",
        ))
        expected_size = UInt64(_EMT_CHECKPOINT_HEADER_BYTES) + payload_length
        UInt64(filesize(input_path)) == expected_size || throw(ArgumentError(
            "EMT checkpoint payload length does not match the file size",
        ))
        expected_digest = read(io, _EMT_CHECKPOINT_DIGEST_BYTES)
        length(expected_digest) == _EMT_CHECKPOINT_DIGEST_BYTES ||
            throw(ArgumentError("EMT checkpoint digest is truncated"))
        bytes = read(io, Int(payload_length))
        sha256(bytes) == expected_digest ||
            throw(ArgumentError("EMT checkpoint integrity digest does not match"))
        return schema, bytes
    end
    checkpoint = try
        deserialize(IOBuffer(payload_bytes))
    catch error
        throw(ArgumentError(
            "EMT checkpoint payload could not be decoded: " *
            sprint(showerror, error),
        ))
    end
    checkpoint isa EMTBinaryCheckpoint || throw(ArgumentError(
        "EMT checkpoint payload has an unexpected root type",
    ))
    checkpoint.schema == schema ||
        throw(ArgumentError("EMT checkpoint payload schema is inconsistent"))
    (checkpoint.julia_major, checkpoint.julia_minor, checkpoint.julia_patch) ==
    (VERSION.major, VERSION.minor, VERSION.patch) || throw(ArgumentError(
        "EMT checkpoint was written by Julia " *
        "$(checkpoint.julia_major).$(checkpoint.julia_minor).$(checkpoint.julia_patch), " *
        "but this process uses $VERSION",
    ))
    checkpoint.word_size == Sys.WORD_SIZE || throw(ArgumentError(
        "EMT checkpoint word size $(checkpoint.word_size) does not match " *
        "this $(Sys.WORD_SIZE)-bit process",
    ))
    checkpoint.little_endian == (ENDIAN_BOM == 0x04030201) ||
        throw(ArgumentError("EMT checkpoint byte order does not match this process"))
    workspace = checkpoint.workspace
    workspace_type = schema == _EMT_CHECKPOINT_SCHEMA ?
        EMTStudyWorkspace : _SynchronousMachineDeckWorkspace
    workspace isa workspace_type || throw(ArgumentError(
        "EMT checkpoint body does not match its workspace schema",
    ))
    _validate_emt_checkpoint_workspace(workspace)
    fingerprint = _emt_checkpoint_topology_fingerprint(workspace)
    fingerprint == checkpoint.topology_fingerprint || throw(ArgumentError(
        "EMT checkpoint topology fingerprint does not match its workspace",
    ))
    workspace isa _SynchronousMachineDeckWorkspace && return workspace
    # The workspace retains the original parsed cards, so legacy labels can
    # be upgraded without moving any rows or reinterpreting untyped artifacts.
    names = workspace.runtime.context.output_channel_names
    legacy_names = _deck_requested_electrical_output_names(workspace.parsed; legacy_power_labels = true)
    for (old, new) in zip(legacy_names, _deck_requested_electrical_output_names(workspace.parsed))
        old == new && continue
        index = findfirst(==(old), names)
        index === nothing && continue
        new in names && throw(ArgumentError(
            "EMT checkpoint contains both legacy and current names for report channel $new",
        ))
        names[index] = new
    end
    return workspace
end

"""
    read_emt_checkpoint(path, expected_deck; kwargs...)

Read a detailed Type 59 checkpoint and verify its deck identity before resuming.
"""
function read_emt_checkpoint(
    path::AbstractString, expected_deck::DeckParser.DeckParseResult; kwargs...,
)
    workspace = read_emt_checkpoint(path; kwargs...)
    workspace isa _SynchronousMachineDeckWorkspace || throw(ArgumentError(
        "expected a detailed Type 59 checkpoint",
    ))
    _machine_deck_model_fingerprint(expected_deck) == workspace.model_fingerprint ||
        throw(ArgumentError("machine checkpoint was written for a different deck"))
    return workspace
end

function restart_emt_study!(
    workspace::_SynchronousMachineDeckWorkspace,
    request::DeckParser.DeckRestartRequest;
    additional_time_s::Real,
    recorded_step_indices = nothing,
)
    _validate_emt_checkpoint_workspace(workspace)
    isempty(request.switch_mutations) && isempty(request.control_source_mutations) ||
        throw(ArgumentError("machine checkpoint restart does not accept restart mutations"))
    recorded_step_indices === nothing ||
        throw(ArgumentError("machine checkpoint restart retains its prepared recorder schedule"))
    context = workspace.context
    additional_steps = fixed_step_count(context.dt_s, Float64(additional_time_s))
    additional_steps > 0 && additional_steps == context.step_count - workspace.accepted_step ||
        throw(ArgumentError("machine restart must complete the remaining prepared horizon"))
    return evaluate_emt_study!(workspace)
end

"""
    restart_emt_checkpoint(path, request; additional_time_s, ...)

Import a completed checkpoint, apply restart cards, resume the solver, and
optionally write the restart report and the continued checkpoint.
"""
function restart_emt_checkpoint(
    path::AbstractString,
    request::DeckParser.DeckRestartRequest;
    additional_time_s::Real,
    recorded_step_indices = nothing,
    report_path::Union{Nothing,AbstractString} = nothing,
    continued_checkpoint_path::Union{Nothing,AbstractString} = nothing,
)
    workspace = read_emt_checkpoint(path)
    workspace isa _SynchronousMachineDeckWorkspace && report_path !== nothing &&
        throw(ArgumentError("use the returned machine trace for reports from a machine checkpoint"))
    run = restart_emt_study!(
        workspace,
        request;
        additional_time_s = additional_time_s,
        recorded_step_indices = recorded_step_indices,
    )
    written_report = report_path === nothing ?
        nothing : write_emt_restart_report(report_path, run)
    written_checkpoint = continued_checkpoint_path === nothing ?
        nothing : write_emt_checkpoint(continued_checkpoint_path, workspace)
    return (
        workspace = workspace,
        run = run,
        report_path = written_report,
        continued_checkpoint_path = written_checkpoint,
    )
end

function restart_emt_checkpoint(
    request::DeckParser.DeckRestartRequest;
    kwargs...,
)
    request.checkpoint_path === nothing && throw(ArgumentError(
        "START AGAIN request does not name an AIMORA checkpoint",
    ))
    return restart_emt_checkpoint(request.checkpoint_path, request; kwargs...)
end
