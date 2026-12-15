"""
Cooperative execution of a trusted local simulation. The run directory is the
unit of ownership. All writers, including revision changes, use the same lock.
Only HEAD commits a step. An interrupted or rejected trial leaves the previous
verified checkpoint in force.
"""
module SimulationRuns

using SHA
using TOML
using UUIDs
import ..AIMORA

export SimulationAdapter, simulation_revision, simulation_status, request_pause!,
       start_simulation!, resume_simulation!, migrate_simulation!, read_simulation

"""
A study owns its step, checkpoint format, validation and state identity.
`advance!(state)` must return true after exactly one accepted transition.
`inspect(state)` must check the study invariants and return the nonnegative
accepted index and a SHA-256 of the complete scientific continuation state.
`save(path,state)` and `load(path)` must reconstruct an isolated instance.
The model digest covers topology, inputs, schedules, methods and tolerances.
"""
struct SimulationAdapter{A,S,L,I}
    schema::String
    model::String
    advance!::A
    save::S
    load::L
    inspect::I
    function SimulationAdapter(schema, model, advance!, save, load, inspect)
        isempty(strip(schema)) && throw(ArgumentError("missing checkpoint schema"))
        _digest(model)
        new{typeof(advance!),typeof(save),typeof(load),typeof(inspect)}(
            schema, model, advance!, save, load, inspect)
    end
end

function _digest(x)
    x isa AbstractString && occursin(r"\A[0-9a-f]{64}\z", x) ||
        throw(ArgumentError("expected lowercase SHA-256"))
    return String(x)
end

# Bind to the package sources included in this build. A fresh Julia process
# must be used when changing revisions.
const _ENGINE = let root = dirname(@__DIR__), data = IOBuffer()
    for (dir, _, files) in walkdir(root)
        for file in sort(files)
            endswith(file, ".jl") || continue
            path = joinpath(dir, file)
            Base.include_dependency(path)
            println(data, replace(relpath(path, root), '\\' => '/'), '\0',
                    bytes2hex(open(sha256, path)))
        end
    end
    bytes2hex(sha256(take!(data)))
end

# Capture the backend package at activation, including dynamically included
# numerical files outside src/. Do not infer identity from a package version.
const _BACKEND_SOURCE = Ref{Union{Nothing,String}}(nothing)
function _bind_backend!(backend)
    root = pkgdir(parentmodule(typeof(backend)))
    _BACKEND_SOURCE[] = nothing
    root === nothing && return
    inventory = IOBuffer()
    for (dir, subdirs, files) in walkdir(root)
        filter!(subdirs) do name
            !startswith(name, ".") && name ∉ ("test", "tests", "docs")
        end
        for file in sort(files)
            endswith(file, ".jl") || file == "Project.toml" || continue
            path = joinpath(dir, file)
            println(inventory, replace(relpath(path, root), '\\' => '/'), '\0',
                    bytes2hex(open(sha256, path)))
        end
    end
    _BACKEND_SOURCE[] = bytes2hex(sha256(take!(inventory)))
end

"""Identity of the loaded Engine, active backend and Julia serialization ABI."""
function simulation_revision()
    backend = AIMORA.active_solver_backend()
    solver = if backend === nothing
        "none"
    else
        package = _BACKEND_SOURCE[]
        isnothing(package) && error("backend has no verified source inventory")
        source = AIMORA._solver_checkpoint_source_signature(backend)
        bytes2hex(sha256(package * ":" * _digest(bytes2hex(source)) * ":" * string(typeof(backend))))
    end
    return (engine=_ENGINE, solver=solver, julia=string(VERSION), machine=Sys.MACHINE)
end

# Never unlink the lock inode. The kernel drops ownership even on process death.
function _exclusive(f, root)
    lockfile = joinpath(root, "writer.lock")
    if Sys.iswindows()
        handle = ccall((:CreateFileW, "kernel32"), stdcall, Ptr{Cvoid},
            (Cwstring, UInt32, UInt32, Ptr{Cvoid}, UInt32, UInt32, Ptr{Cvoid}),
            lockfile, 0xc0000000, 0, C_NULL, 4, 0x80, C_NULL)
        handle == Ptr{Cvoid}(typemax(UInt)) && error("cannot acquire simulation writer")
        try
            return f()
        finally
            ccall((:CloseHandle, "kernel32"), stdcall, Cint, (Ptr{Cvoid},), handle)
        end
    end
    open(lockfile, "a") do io
        ccall(:flock, Cint, (Cint, Cint), fd(io), 2 | 4) == 0 ||
            error("cannot acquire simulation writer")
        return f()
    end
end

function _install(src, dst)
    open(src, "r+") do io
        flush(io)
        rc = Sys.iswindows() ? ccall(:_commit, Cint, (Cint,), fd(io)) :
            ccall(:fsync, Cint, (Cint,), fd(io))
        Base.systemerror("checkpoint sync", rc != 0)
    end
    if Sys.iswindows()
        ccall((:MoveFileExW, "kernel32"), stdcall, Cint,
            (Cwstring, Cwstring, UInt32), src, dst, 0x9) != 0 ||
            error("checkpoint replacement failed")
    else
        Base.systemerror("checkpoint rename", ccall(:rename, Cint,
            (Cstring, Cstring), src, dst) != 0)
        dir = ccall(:open, Cint, (Cstring, Cint), dirname(dst), 0)
        Base.systemerror("open checkpoint directory", dir < 0)
        try
            Base.systemerror("sync checkpoint directory",
                ccall(:fsync, Cint, (Cint,), dir) != 0)
        finally
            ccall(:close, Cint, (Cint,), dir)
        end
    end
end

function _atomic(path, text)
    mktemp(dirname(path)) do tmp, io
        write(io, text)
        close(io)
        _install(tmp, path)
    end
end

function _head(dir)
    raw = read(joinpath(dir, "HEAD"), String)
    checksum, data = split(raw, '\n'; limit=2)
    bytes2hex(sha256(data)) == checksum || error("checkpoint manifest digest mismatch")
    h = TOML.parse(data)
    h["format"] == 1 || error("unsupported checkpoint format")
    revision = (engine=_digest(h["engine"]), solver=h["solver"],
                julia=h["julia"], machine=h["machine"])
    return (; revision, index=h["index"], model=_digest(h["model"]), schema=h["schema"],
        state=_digest(h["state"]), payload=_digest(h["payload"]), pause=h["pause"],
        generation=String(checksum), parent=h["parent"])
end

"""Read the last committed receipt without acquiring the writer lease."""
simulation_status(dir) = _head(dir)

"""Request a pause at the next accepted boundary. Returns the acknowledgement token."""
function request_pause!(dir)
    token = string(uuid4())
    _atomic(joinpath(dir, "pause"), token)
    return token
end

function _inspect(adapter, state)
    index, witness = adapter.inspect(state)
    index isa Int && index >= 0 || error("invalid accepted cursor")
    return index, _digest(witness)
end

function _restore(adapter, path, digest, signature)
    isfile(path) && !islink(path) && bytes2hex(open(sha256, path)) == digest ||
        error("checkpoint file missing or damaged")
    state = mktempdir(dirname(path)) do scratch
        copy = joinpath(scratch, "candidate")
        cp(path, copy)
        value = adapter.load(copy)
        bytes2hex(open(sha256, copy)) == digest || error("loader modified checkpoint")
        value
    end
    _inspect(adapter, state) == signature || error("checkpoint state mismatch")
    return state
end

_path(dir, digest) = joinpath(dir, digest * ".checkpoint")

function _load(dir, adapter, head)
    adapter.schema == head.schema && adapter.model == head.model ||
        throw(ArgumentError("checkpoint model, settings or schema mismatch"))
    return _restore(adapter, _path(dir, head.payload), head.payload, (head.index, head.state))
end

"""Read a verified, isolated copy under the same runtime revision."""
function read_simulation(dir, adapter)
    dir = realpath(dir)
    _exclusive(dir) do
        h = _head(dir)
        h.revision == simulation_revision() || error("explicit migration required")
        _load(dir, adapter, h)
    end
end

function _publish(dir, adapter, state, revision, index, parent, pause; verify=nothing, source=nothing)
    signature = _inspect(adapter, state)
    signature[1] == index || error("step was skipped or repeated")
    digest = mktempdir(dir) do stage
        path = joinpath(stage, "candidate")
        adapter.save(path, state)
        hash = bytes2hex(open(sha256, path))
        copy = _restore(adapter, path, hash, signature)
        if verify !== nothing
            verify(copy, source) === true || error("candidate migration rejected")
            _inspect(adapter, copy) == signature || error("verifier modified successor")
            bytes2hex(open(sha256, path)) == hash || error("candidate payload changed")
        end
        _inspect(adapter, state) == signature || error("checkpoint mutated its source")
        _install(path, _path(dir, hash))
        hash
    end
    simulation_revision() == revision || error("solver changed during a simulation")
    return _commit(dir, revision, index, parent, pause, signature[2], adapter.schema,
                   adapter.model, digest)
end

function _commit(dir, revision, index, parent, pause, witness, schema, model, digest)
    fields = Dict{String,Any}(string(k) => v for (k,v) in pairs(revision))
    merge!(fields, Dict("format"=>1, "parent"=>parent, "index"=>index,
        "state"=>witness, "schema"=>schema, "model"=>model,
        "payload"=>digest, "pause"=>pause))
    data = sprint(io -> TOML.print(io, fields; sorted=true))
    _atomic(joinpath(dir, "HEAD"), bytes2hex(sha256(data)) * "\n" * data)
    return _head(dir)
end

function _pause(dir)
    path = joinpath(dir, "pause")
    return isfile(path) ? string(UUID(read(path, String))) : ""
end

function _run(dir, adapter, state, head, revision, target, verify)
    target isa Int && target >= head.index || throw(ArgumentError("invalid target step"))
    while true
        token = _pause(dir)
        if token != head.pause
            verify === nothing || error("pause pending, migration deferred")
            return _commit(dir, head.revision, head.index, head.generation, token,
                           head.state, head.schema, head.model, head.payload)
        end
        head.index == target && return head
        adapter.advance!(state) === true || error("step refused, committed state retained")
        index = Base.checked_add(head.index, 1)
        old = head
        head = _publish(dir, adapter, state, revision, index, old.generation, old.pause;
                        verify, source=old)
        verify = nothing
        # A failed publication never removes the last verified state.
        if old.revision == revision && old.payload != head.payload
            rm(_path(dir, old.payload); force=true)
        end
        yield()
    end
end

"""Create a new trusted run. The initial state stays with the caller."""
function start_simulation!(dir, adapter, initial; target=first(_inspect(adapter, initial)))
    mkpath(dir; mode=0o700)
    dir = realpath(dir)
    _exclusive(dir) do
        ispath(joinpath(dir, "HEAD")) && error("simulation already exists")
        revision = simulation_revision()
        index = first(_inspect(adapter, initial))
        target isa Int && target >= index || throw(ArgumentError("invalid target step"))
        h = _publish(dir, adapter, initial, revision, index, "", "")
        _run(dir, adapter, _load(dir, adapter, h), h, revision, target, nothing)
    end
end

"""Resume exactly the current verified revision from a committed checkpoint."""
function resume_simulation!(dir, adapter, target; expected=nothing)
    dir = realpath(dir)
    _exclusive(dir) do
        h = _head(dir)
        isnothing(expected) || expected == h.generation || error("stale simulation receipt")
        h.revision == simulation_revision() || error("explicit migration required")
        _run(dir, adapter, _load(dir, adapter, h), h, h.revision, target, nothing)
    end
end

"""
Advance one step in a fresh compatible process using the explicitly approved
source receipt and target revision. The source schema, complete state, Julia
and platform must match. The receiving owner must independently verify the
successor before commit. A rejected trial leaves the old revision resumable.
After an I/O failure, check simulation_status before retrying. Atomic rename
is the commit point, even when directory sync or cleanup fails afterwards.
"""
function migrate_simulation!(dir, adapter, source, destination, verify)
    dir = realpath(dir)
    _exclusive(dir) do
        h = _head(dir)
        h == source || error("stale migration request")
        destination == simulation_revision() || error("wrong receiving revision")
        h.revision.julia == destination.julia && h.revision.machine == destination.machine ||
            error("incompatible serialization environment")
        verify === nothing && throw(ArgumentError("migration requires a verifier"))
        state = _load(dir, adapter, h)
        _run(dir, adapter, state, h, destination, Base.checked_add(h.index, 1), verify)
    end
end

end
