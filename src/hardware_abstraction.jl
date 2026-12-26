# SPDX-License-Identifier: PolyForm-Noncommercial-1.0.0
#
# Vendor-independent hardware abstraction layer (HAL), extensible compute backend
# registry, automatic resource discovery, bounded calibration profiles with
# deterministic fingerprint invalidation, and end-to-end adaptive execution policy.

using Dates
using Libdl
using LinearAlgebra
import SHA
using TOML

@enum ComputeBackendKind begin
    CPUBackend
    CUDABackend
    ROCmBackend
    OneAPIBackend
    MetalBackend
    VulkanComputeBackend
    OpenCLBackend
    CustomComputeBackend
end

@enum ComputeDeviceKind begin
    CPUDevice
    DiscreteGPUDevice
    IntegratedGPUDevice
    AcceleratorDevice
end

@enum BackendQualificationStatus begin
    BackendUnqualified
    BackendImplemented
    BackendExperimentallyTested
    BackendIndependentlyVerified
    BackendIntegrated
    BackendPublished
end

struct ComputeDeviceDescriptor
    device_id::String
    backend_kind::ComputeBackendKind
    device_kind::ComputeDeviceKind
    vendor::Symbol
    architecture::String
    name::String
    ordinal::Int
    physical_cores::Int
    logical_threads::Int
    compute_units::Int
    total_memory_bytes::Int
    free_memory_bytes::Int
    unified_memory::Bool
    supports_fp64::Bool
    supports_complex_fp64::Bool
    supports_dense_linalg::Bool
    supports_sparse_linalg::Bool
    supports_async_execution::Bool
    driver_version::String
    runtime_version::String
    qualification_status::BackendQualificationStatus
    limitations::Vector{String}

    function ComputeDeviceDescriptor(;
        device_id::AbstractString,
        backend_kind::ComputeBackendKind,
        device_kind::ComputeDeviceKind,
        vendor::Symbol=:unknown,
        architecture::AbstractString="unknown",
        name::AbstractString="Compute Device",
        ordinal::Integer=0,
        physical_cores::Integer=0,
        logical_threads::Integer=0,
        compute_units::Integer=0,
        total_memory_bytes::Integer=0,
        free_memory_bytes::Integer=0,
        unified_memory::Bool=false,
        supports_fp64::Bool=false,
        supports_complex_fp64::Bool=false,
        supports_dense_linalg::Bool=false,
        supports_sparse_linalg::Bool=false,
        supports_async_execution::Bool=false,
        driver_version::AbstractString="unknown",
        runtime_version::AbstractString="unknown",
        qualification_status::BackendQualificationStatus=BackendUnqualified,
        limitations::AbstractVector{<:AbstractString}=String[],
    )
        id = strip(String(device_id))
        isempty(id) && throw(ArgumentError("compute device_id must not be empty"))
        ord = Int(ordinal)
        pcores = Int(physical_cores)
        lthreads = Int(logical_threads)
        cunits = Int(compute_units)
        total_mem = Int(total_memory_bytes)
        free_mem = Int(free_memory_bytes)
        ord >= 0 || throw(ArgumentError("compute device ordinal must be nonnegative"))
        pcores >= 0 && lthreads >= 0 && cunits >= 0 ||
            throw(ArgumentError("compute unit and core counts must be nonnegative"))
        total_mem >= 0 && free_mem >= 0 ||
            throw(ArgumentError("device memory sizes must be nonnegative"))
        free_mem <= total_mem || throw(ArgumentError(
            "device free_memory_bytes cannot exceed total_memory_bytes",
        ))
        supports_complex_fp64 && !supports_fp64 && throw(ArgumentError(
            "supports_complex_fp64 requires supports_fp64",
        ))
        return new(
            id,
            backend_kind,
            device_kind,
            vendor,
            String(architecture),
            String(name),
            ord,
            pcores,
            lthreads,
            cunits,
            total_mem,
            free_mem,
            unified_memory,
            supports_fp64,
            supports_complex_fp64,
            supports_dense_linalg,
            supports_sparse_linalg,
            supports_async_execution,
            String(driver_version),
            String(runtime_version),
            qualification_status,
            String[String(s) for s in limitations],
        )
    end
end

function _current_os_family()::Symbol
    Sys.islinux() && return :linux
    Sys.isapple() && return :macos
    Sys.iswindows() && return :windows
    return :other
end

function _current_cpu_architecture()::Symbol
    Sys.ARCH === :x86_64 && return :x86_64
    Sys.ARCH === :aarch64 && return :aarch64
    return Sys.ARCH
end

function _estimate_physical_cpu_cores()::Int
    logical = max(1, Int(Sys.CPU_THREADS))
    if Sys.islinux() && isfile("/proc/cpuinfo")
        try
            phys_ids = Set{Tuple{String,String}}()
            phys_id = ""
            core_id = ""
            for line in eachline("/proc/cpuinfo")
                if startswith(line, "physical id")
                    parts = split(line, ':')
                    length(parts) >= 2 && (phys_id = strip(parts[2]))
                elseif startswith(line, "core id")
                    parts = split(line, ':')
                    length(parts) >= 2 && (core_id = strip(parts[2]))
                elseif isempty(strip(line))
                    if !isempty(core_id)
                        push!(phys_ids, (phys_id, core_id))
                    end
                    phys_id = ""
                    core_id = ""
                end
            end
            !isempty(core_id) && push!(phys_ids, (phys_id, core_id))
            !isempty(phys_ids) && return min(logical, length(phys_ids))
        catch
        end
    end
    return logical
end

function _compute_hardware_fingerprint(
    os_family::Symbol,
    cpu_arch::Symbol,
    cpu_physical_cores::Int,
    cpu_logical_threads::Int,
    system_total_memory_bytes::Int,
    devices::AbstractVector{ComputeDeviceDescriptor},
)::String
    ctx = SHA.SHA2_256_CTX()
    SHA.update!(ctx, codeunits("aimora-hal-v1\n"))
    SHA.update!(ctx, codeunits("julia=$(VERSION)\n"))
    SHA.update!(ctx, codeunits("os=$(os_family);arch=$(cpu_arch);pcores=$(cpu_physical_cores);lthreads=$(cpu_logical_threads);ram=$(system_total_memory_bytes)\n"))
    sorted_devs = sort(collect(devices); by=d -> d.device_id)
    for d in sorted_devs
        row = join((
            d.device_id,
            string(d.backend_kind),
            string(d.device_kind),
            string(d.vendor),
            d.architecture,
            d.name,
            string(d.ordinal),
            string(d.compute_units),
            string(d.total_memory_bytes),
            string(d.unified_memory),
            string(d.supports_fp64),
            string(d.supports_complex_fp64),
            string(d.supports_dense_linalg),
            string(d.supports_sparse_linalg),
            d.driver_version,
            d.runtime_version,
            string(d.qualification_status),
        ), '|')
        SHA.update!(ctx, codeunits(row * "\n"))
    end
    return bytes2hex(SHA.digest!(ctx))
end

struct HardwareDiscoverySnapshot
    os_family::Symbol
    cpu_architecture::Symbol
    cpu_physical_cores::Int
    cpu_logical_threads::Int
    julia_threads::Int
    system_total_memory_bytes::Int
    system_free_memory_bytes::Int
    distributed_workers::Int
    devices::Vector{ComputeDeviceDescriptor}
    environment_fingerprint_sha256::String

    function HardwareDiscoverySnapshot(;
        os_family::Symbol=_current_os_family(),
        cpu_architecture::Symbol=_current_cpu_architecture(),
        cpu_physical_cores::Integer=_estimate_physical_cpu_cores(),
        cpu_logical_threads::Integer=max(1, Int(Sys.CPU_THREADS)),
        julia_threads::Integer=Threads.nthreads(),
        system_total_memory_bytes::Integer=Int(Sys.total_memory()),
        system_free_memory_bytes::Integer=min(Int(Sys.free_memory()), Int(Sys.total_memory())),
        distributed_workers::Integer=0,
        devices::AbstractVector{ComputeDeviceDescriptor}=ComputeDeviceDescriptor[],
        environment_fingerprint_sha256::Union{Nothing,AbstractString}=nothing,
    )
        pcores = Int(cpu_physical_cores)
        lthreads = Int(cpu_logical_threads)
        jthreads = Int(julia_threads)
        tot_ram = Int(system_total_memory_bytes)
        free_ram = Int(system_free_memory_bytes)
        dworkers = Int(distributed_workers)
        pcores > 0 && lthreads > 0 && jthreads > 0 ||
            throw(ArgumentError("CPU core and thread counts must be positive"))
        tot_ram >= 0 && free_ram >= 0 && free_ram <= tot_ram ||
            throw(ArgumentError("system memory sizes must satisfy 0 <= free <= total"))
        dworkers >= 0 || throw(ArgumentError("distributed_workers must be nonnegative"))
        devs = ComputeDeviceDescriptor[d for d in devices]
        length(unique(getfield.(devs, :device_id))) == length(devs) ||
            throw(ArgumentError("discovered compute device_ids must be unique"))
        fp = environment_fingerprint_sha256 === nothing ?
            _compute_hardware_fingerprint(os_family, cpu_architecture, pcores, lthreads, tot_ram, devs) :
            lowercase(String(environment_fingerprint_sha256))
        occursin(r"^[0-9a-f]{64}$", fp) || throw(ArgumentError(
            "environment_fingerprint_sha256 must be 64 lowercase hex characters",
        ))
        return new(
            os_family,
            cpu_architecture,
            pcores,
            lthreads,
            jthreads,
            tot_ram,
            free_ram,
            dworkers,
            devs,
            fp,
        )
    end
end

abstract type AbstractComputeBackendProvider end

backend_kind(::AbstractComputeBackendProvider)::ComputeBackendKind = CustomComputeBackend
backend_qualification_status(::AbstractComputeBackendProvider)::BackendQualificationStatus =
    BackendUnqualified
discover_backend_devices(::AbstractComputeBackendProvider)::Vector{ComputeDeviceDescriptor} =
    ComputeDeviceDescriptor[]

struct CPUComputeBackendProvider <: AbstractComputeBackendProvider end

backend_kind(::CPUComputeBackendProvider)::ComputeBackendKind = CPUBackend
backend_qualification_status(::CPUComputeBackendProvider)::BackendQualificationStatus =
    BackendPublished

function _detect_cpu_vendor()::Symbol
    info = try
        Sys.cpu_info()
    catch
        return :unknown
    end
    isempty(info) && return :unknown
    model = lowercase(info[1].model)
    occursin("intel", model) && return :intel
    occursin("amd", model) && return :amd
    occursin("apple", model) && return :apple
    occursin("arm", model) && return :arm
    return :unknown
end

function _detect_cpu_model_name()::String
    info = try
        Sys.cpu_info()
    catch
        return "CPU"
    end
    return isempty(info) ? "CPU" : strip(String(info[1].model))
end

function discover_backend_devices(::CPUComputeBackendProvider)::Vector{ComputeDeviceDescriptor}
    total_ram = Int(Sys.total_memory())
    free_ram = min(Int(Sys.free_memory()), total_ram)
    pcores = _estimate_physical_cpu_cores()
    lthreads = max(1, Int(Sys.CPU_THREADS))
    return [
        ComputeDeviceDescriptor(;
            device_id="cpu:0",
            backend_kind=CPUBackend,
            device_kind=CPUDevice,
            vendor=_detect_cpu_vendor(),
            architecture=string(_current_cpu_architecture()),
            name=_detect_cpu_model_name(),
            ordinal=0,
            physical_cores=pcores,
            logical_threads=lthreads,
            compute_units=pcores,
            total_memory_bytes=total_ram,
            free_memory_bytes=free_ram,
            unified_memory=true,
            supports_fp64=true,
            supports_complex_fp64=true,
            supports_dense_linalg=true,
            supports_sparse_linalg=true,
            supports_async_execution=Threads.nthreads() > 1,
            driver_version="native-os",
            runtime_version="julia-$(VERSION)",
            qualification_status=BackendPublished,
            limitations=Threads.nthreads() > 1 ? String[] : String[
                "Julia is running with 1 thread; start with -t auto or -t N to enable threaded CPU batch execution.",
            ],
        ),
    ]
end

const _COMPUTE_BACKEND_REGISTRY_LOCK = ReentrantLock()
const _COMPUTE_BACKEND_PROVIDERS = AbstractComputeBackendProvider[CPUComputeBackendProvider()]

function register_compute_backend_provider!(provider::AbstractComputeBackendProvider)
    lock(_COMPUTE_BACKEND_REGISTRY_LOCK) do
        idx = findfirst(p -> typeof(p) === typeof(provider) && backend_kind(p) === backend_kind(provider), _COMPUTE_BACKEND_PROVIDERS)
        if idx === nothing
            push!(_COMPUTE_BACKEND_PROVIDERS, provider)
        else
            _COMPUTE_BACKEND_PROVIDERS[idx] = provider
        end
    end
    return provider
end

function unregister_compute_backend_provider!(kind::ComputeBackendKind)
    kind === CPUBackend && throw(ArgumentError("the built-in CPU backend provider cannot be unregistered"))
    lock(_COMPUTE_BACKEND_REGISTRY_LOCK) do
        filter!(p -> backend_kind(p) !== kind, _COMPUTE_BACKEND_PROVIDERS)
    end
    return nothing
end

function registered_compute_backend_providers()::Vector{AbstractComputeBackendProvider}
    return lock(_COMPUTE_BACKEND_REGISTRY_LOCK) do
        copy(_COMPUTE_BACKEND_PROVIDERS)
    end
end

function _discover_apple_silicon_metal_devices()::Vector{ComputeDeviceDescriptor}
    (Sys.isapple() && Sys.ARCH === :aarch64) || return ComputeDeviceDescriptor[]
    total_ram = Int(Sys.total_memory())
    free_ram = min(Int(Sys.free_memory()), total_ram)
    return [
        ComputeDeviceDescriptor(;
            device_id="metal:0",
            backend_kind=MetalBackend,
            device_kind=IntegratedGPUDevice,
            vendor=:apple,
            architecture="apple_silicon_metal",
            name="Apple Silicon Integrated GPU (Metal)",
            ordinal=0,
            compute_units=0,
            total_memory_bytes=total_ram,
            free_memory_bytes=free_ram,
            unified_memory=true,
            supports_fp64=false,
            supports_complex_fp64=false,
            supports_dense_linalg=false,
            supports_sparse_linalg=false,
            supports_async_execution=true,
            driver_version="macos-metal",
            runtime_version="metal-probe",
            qualification_status=BackendUnqualified,
            limitations=String[
                "Apple Metal hardware lacks native IEEE-754 Float64; FP64-required physics remains on the qualified CPU backend.",
                "Metal backend is not yet independently qualified for AIMORA production studies.",
            ],
        ),
    ]
end

function _discover_portable_gpu_runtimes()::Vector{ComputeDeviceDescriptor}
    found = ComputeDeviceDescriptor[]
    # Apple Silicon Metal discovery on macOS ARM64
    append!(found, _discover_apple_silicon_metal_devices())

    # AMD ROCm/HIP non-invasive runtime probe
    hip_lib = Libdl.find_library(["libamdhip64", "libamdhip64.so", "amdhip64"])
    if !isempty(hip_lib)
        handle = Libdl.dlopen(hip_lib; throw_error=false)
        if handle !== nothing
            try
                sym = Libdl.dlsym(handle, :hipGetDeviceCount; throw_error=false)
                if sym !== nothing
                    count_ref = Ref{Cint}(0)
                    st = ccall(sym, Cint, (Ptr{Cint},), count_ref)
                    if st == 0 && count_ref[] > 0
                        for ord in 0:(Int(count_ref[]) - 1)
                            push!(found, ComputeDeviceDescriptor(;
                                device_id="rocm:$(ord)",
                                backend_kind=ROCmBackend,
                                device_kind=DiscreteGPUDevice,
                                vendor=:amd,
                                architecture="rocm_hip",
                                name="AMD ROCm/HIP GPU #$(ord)",
                                ordinal=ord,
                                supports_fp64=true,
                                supports_complex_fp64=true,
                                supports_dense_linalg=false,
                                supports_sparse_linalg=false,
                                supports_async_execution=true,
                                driver_version="rocm-hip",
                                runtime_version=basename(hip_lib),
                                qualification_status=BackendUnqualified,
                                limitations=String[
                                    "AMD ROCm/HIP backend is discovered but not yet implemented and independently qualified on AMD GPU hardware.",
                                ],
                            ))
                        end
                    end
                end
            finally
                Libdl.dlclose(handle)
            end
        end
    end

    # Intel oneAPI / Level Zero non-invasive runtime probe
    ze_lib = Libdl.find_library(["libze_loader", "libze_loader.so.1", "ze_loader"])
    if !isempty(ze_lib)
        push!(found, ComputeDeviceDescriptor(;
            device_id="oneapi:0",
            backend_kind=OneAPIBackend,
            device_kind=AcceleratorDevice,
            vendor=:intel,
            architecture="oneapi_level_zero",
            name="Intel oneAPI / Level Zero GPU Runtime",
            ordinal=0,
            supports_fp64=false,
            supports_complex_fp64=false,
            supports_dense_linalg=false,
            supports_sparse_linalg=false,
            supports_async_execution=true,
            driver_version="level-zero",
            runtime_version=basename(ze_lib),
            qualification_status=BackendUnqualified,
            limitations=String[
                "Intel oneAPI/SYCL backend is discovered but not yet implemented and independently qualified on Intel GPU hardware.",
            ],
        ))
    end

    return found
end

function discover_backend_devices(::AbstractAIMORASolverBackend)::Vector{ComputeDeviceDescriptor}
    return ComputeDeviceDescriptor[]
end

function discover_compute_hardware(;
    backend::Union{Nothing,AbstractAIMORASolverBackend}=active_solver_backend(),
    include_portable_probes::Bool=true,
)::HardwareDiscoverySnapshot
    devices = ComputeDeviceDescriptor[]
    seen = Set{String}()
    for provider in registered_compute_backend_providers()
        for dev in discover_backend_devices(provider)
            if !(dev.device_id in seen)
                push!(devices, dev)
                push!(seen, dev.device_id)
            end
        end
    end
    if backend !== nothing
        for dev in discover_backend_devices(backend)
            if !(dev.device_id in seen)
                push!(devices, dev)
                push!(seen, dev.device_id)
            end
        end
    end
    if include_portable_probes
        for dev in _discover_portable_gpu_runtimes()
            if !(dev.device_id in seen)
                push!(devices, dev)
                push!(seen, dev.device_id)
            end
        end
    end
    dworkers = 0
    if backend !== nothing
        snap = performance_device_snapshot(backend)
        dworkers = snap.distributed_workers
    end
    return HardwareDiscoverySnapshot(;
        distributed_workers=dworkers,
        devices=devices,
    )
end

const HARDWARE_CALIBRATION_SCHEMA_VERSION = "aimora-hardware-calibration-v1"

struct DeviceCalibrationMetrics
    device_id::String
    host_to_device_gb_per_s::Float64
    device_to_host_gb_per_s::Float64
    kernel_launch_overhead_us::Float64
    dense_fp64_gflops::Float64
    sparse_fp64_gflops::Float64
    measured_crossover_nodes::Union{Nothing,Int}
    measured_crossover_batch::Union{Nothing,Int}
    calibrated_workloads::Vector{Symbol}

    function DeviceCalibrationMetrics(;
        device_id::AbstractString,
        host_to_device_gb_per_s::Real=0.0,
        device_to_host_gb_per_s::Real=0.0,
        kernel_launch_overhead_us::Real=0.0,
        dense_fp64_gflops::Real=0.0,
        sparse_fp64_gflops::Real=0.0,
        measured_crossover_nodes::Union{Nothing,Integer}=nothing,
        measured_crossover_batch::Union{Nothing,Integer}=nothing,
        calibrated_workloads::AbstractVector{Symbol}=Symbol[],
    )
        id = strip(String(device_id))
        isempty(id) && throw(ArgumentError("calibration device_id must not be empty"))
        vals = Float64.((
            host_to_device_gb_per_s,
            device_to_host_gb_per_s,
            kernel_launch_overhead_us,
            dense_fp64_gflops,
            sparse_fp64_gflops,
        ))
        all(v -> isfinite(v) && v >= 0.0, vals) ||
            throw(ArgumentError("calibration metrics must be finite and nonnegative"))
        cn = measured_crossover_nodes === nothing ? nothing : Int(measured_crossover_nodes)
        cb = measured_crossover_batch === nothing ? nothing : Int(measured_crossover_batch)
        cn === nothing || cn > 0 || throw(ArgumentError("measured_crossover_nodes must be positive"))
        cb === nothing || cb > 0 || throw(ArgumentError("measured_crossover_batch must be positive"))
        return new(
            id,
            vals...,
            cn,
            cb,
            Symbol[w for w in calibrated_workloads],
        )
    end
end

struct MultiDeviceCalibrationMetrics
    device_ids::Vector{String}
    calibrated_workloads::Vector{Symbol}
    coordination_overhead_ms::Float64
    measured_end_to_end_speedup_vs_best_single::Float64

    function MultiDeviceCalibrationMetrics(;
        device_ids::AbstractVector{<:AbstractString},
        calibrated_workloads::AbstractVector{Symbol}=Symbol[],
        coordination_overhead_ms::Real=0.0,
        measured_end_to_end_speedup_vs_best_single::Real=1.0,
    )
        ids = String[strip(String(id)) for id in device_ids]
        length(ids) >= 2 || throw(ArgumentError(
            "multi-device calibration requires at least two device_ids",
        ))
        all(!isempty, ids) || throw(ArgumentError("multi-device calibration device_ids must not be empty"))
        length(unique(ids)) == length(ids) || throw(ArgumentError(
            "multi-device calibration contains duplicate device_ids",
        ))
        coord = Float64(coordination_overhead_ms)
        speedup = Float64(measured_end_to_end_speedup_vs_best_single)
        isfinite(coord) && coord >= 0.0 || throw(ArgumentError(
            "coordination_overhead_ms must be finite and nonnegative",
        ))
        isfinite(speedup) && speedup > 0.0 || throw(ArgumentError(
            "measured_end_to_end_speedup_vs_best_single must be finite and positive",
        ))
        return new(ids, Symbol[w for w in calibrated_workloads], coord, speedup)
    end
end

struct HardwareCalibrationProfile
    schema_version::String
    environment_fingerprint_sha256::String
    created_utc::String
    calibration_budget_seconds::Float64
    device_metrics::Vector{DeviceCalibrationMetrics}
    multi_device_metrics::Vector{MultiDeviceCalibrationMetrics}

    function HardwareCalibrationProfile(;
        schema_version::AbstractString=HARDWARE_CALIBRATION_SCHEMA_VERSION,
        environment_fingerprint_sha256::AbstractString,
        created_utc::AbstractString=Dates.format(Dates.now(Dates.UTC), dateformat"yyyy-mm-ddTHH:MM:SSZ"),
        calibration_budget_seconds::Real=5.0,
        device_metrics::AbstractVector{DeviceCalibrationMetrics}=DeviceCalibrationMetrics[],
        multi_device_metrics::AbstractVector{MultiDeviceCalibrationMetrics}=MultiDeviceCalibrationMetrics[],
    )
        fp = lowercase(String(environment_fingerprint_sha256))
        occursin(r"^[0-9a-f]{64}$", fp) ||
            throw(ArgumentError("calibration profile fingerprint must be 64 lowercase hex characters"))
        budget = Float64(calibration_budget_seconds)
        isfinite(budget) && budget > 0.0 ||
            throw(ArgumentError("calibration_budget_seconds must be finite and positive"))
        metrics = DeviceCalibrationMetrics[m for m in device_metrics]
        length(unique(getfield.(metrics, :device_id))) == length(metrics) ||
            throw(ArgumentError("calibration profile contains duplicate device_id entries"))
        multi = MultiDeviceCalibrationMetrics[m for m in multi_device_metrics]
        return new(String(schema_version), fp, String(created_utc), budget, metrics, multi)
    end
end

function calibration_profile_valid(
    profile::HardwareCalibrationProfile,
    snapshot::HardwareDiscoverySnapshot,
)::Bool
    profile.schema_version == HARDWARE_CALIBRATION_SCHEMA_VERSION || return false
    profile.environment_fingerprint_sha256 == snapshot.environment_fingerprint_sha256 || return false
    known_ids = Set(d.device_id for d in snapshot.devices)
    all(m -> !isempty(m.device_id) && m.device_id in known_ids, profile.device_metrics) || return false
    allunique(m.device_id for m in profile.device_metrics) || return false
    return all(
        combo -> length(combo.device_ids) >= 2 &&
            all(id -> !isempty(id) && id in known_ids, combo.device_ids) &&
            allunique(combo.device_ids),
        profile.multi_device_metrics,
    )
end

function save_hardware_calibration_profile(
    path::AbstractString,
    profile::HardwareCalibrationProfile,
)
    mkpath(dirname(abspath(String(path))))
    payload = Dict{String,Any}(
        "schema_version" => profile.schema_version,
        "environment_fingerprint_sha256" => profile.environment_fingerprint_sha256,
        "created_utc" => profile.created_utc,
        "calibration_budget_seconds" => profile.calibration_budget_seconds,
        "devices" => [
            Dict{String,Any}(
                "device_id" => m.device_id,
                "host_to_device_gb_per_s" => m.host_to_device_gb_per_s,
                "device_to_host_gb_per_s" => m.device_to_host_gb_per_s,
                "kernel_launch_overhead_us" => m.kernel_launch_overhead_us,
                "dense_fp64_gflops" => m.dense_fp64_gflops,
                "sparse_fp64_gflops" => m.sparse_fp64_gflops,
                "measured_crossover_nodes" => m.measured_crossover_nodes === nothing ? 0 : m.measured_crossover_nodes,
                "measured_crossover_batch" => m.measured_crossover_batch === nothing ? 0 : m.measured_crossover_batch,
                "calibrated_workloads" => String[string(w) for w in m.calibrated_workloads],
            )
            for m in profile.device_metrics
        ],
        "multi_devices" => [
            Dict{String,Any}(
                "device_ids" => copy(m.device_ids),
                "calibrated_workloads" => String[string(w) for w in m.calibrated_workloads],
                "coordination_overhead_ms" => m.coordination_overhead_ms,
                "measured_end_to_end_speedup_vs_best_single" => m.measured_end_to_end_speedup_vs_best_single,
            )
            for m in profile.multi_device_metrics
        ],
    )
    tmp = String(path) * ".tmp.$(getpid())"
    open(tmp, "w") do io
        TOML.print(io, payload)
    end
    mv(tmp, String(path); force=true)
    return String(path)
end

function load_hardware_calibration_profile(
    path::AbstractString,
    snapshot::HardwareDiscoverySnapshot,
)::Union{Nothing,HardwareCalibrationProfile}
    isfile(path) || return nothing
    parsed = try
        TOML.parsefile(String(path))
    catch
        return nothing
    end
    get(parsed, "schema_version", "") == HARDWARE_CALIBRATION_SCHEMA_VERSION || return nothing
    fp = lowercase(String(get(parsed, "environment_fingerprint_sha256", "")))
    fp == snapshot.environment_fingerprint_sha256 || return nothing
    raw_devices = get(parsed, "devices", Any[])
    metrics = DeviceCalibrationMetrics[]
    for row in raw_devices
        row isa AbstractDict || return nothing
        cn_raw = Int(get(row, "measured_crossover_nodes", 0))
        cb_raw = Int(get(row, "measured_crossover_batch", 0))
        push!(metrics, DeviceCalibrationMetrics(;
            device_id=String(row["device_id"]),
            host_to_device_gb_per_s=Float64(get(row, "host_to_device_gb_per_s", 0.0)),
            device_to_host_gb_per_s=Float64(get(row, "device_to_host_gb_per_s", 0.0)),
            kernel_launch_overhead_us=Float64(get(row, "kernel_launch_overhead_us", 0.0)),
            dense_fp64_gflops=Float64(get(row, "dense_fp64_gflops", 0.0)),
            sparse_fp64_gflops=Float64(get(row, "sparse_fp64_gflops", 0.0)),
            measured_crossover_nodes=cn_raw > 0 ? cn_raw : nothing,
            measured_crossover_batch=cb_raw > 0 ? cb_raw : nothing,
            calibrated_workloads=Symbol[Symbol(s) for s in get(row, "calibrated_workloads", String[])],
        ))
    end
    raw_multi = get(parsed, "multi_devices", Any[])
    multi_metrics = MultiDeviceCalibrationMetrics[]
    for row in raw_multi
        row isa AbstractDict || return nothing
        push!(multi_metrics, MultiDeviceCalibrationMetrics(;
            device_ids=String[String(id) for id in get(row, "device_ids", String[])],
            calibrated_workloads=Symbol[Symbol(s) for s in get(row, "calibrated_workloads", String[])],
            coordination_overhead_ms=Float64(get(row, "coordination_overhead_ms", 0.0)),
            measured_end_to_end_speedup_vs_best_single=Float64(get(row, "measured_end_to_end_speedup_vs_best_single", 1.0)),
        ))
    end
    profile = HardwareCalibrationProfile(;
        schema_version=HARDWARE_CALIBRATION_SCHEMA_VERSION,
        environment_fingerprint_sha256=fp,
        created_utc=String(get(parsed, "created_utc", "")),
        calibration_budget_seconds=Float64(get(parsed, "calibration_budget_seconds", 5.0)),
        device_metrics=metrics,
        multi_device_metrics=multi_metrics,
    )
    return calibration_profile_valid(profile, snapshot) ? profile : nothing
end

function calibrate_compute_hardware(
    ::AbstractAIMORASolverBackend,
    snapshot::HardwareDiscoverySnapshot;
    budget_seconds::Real=5.0,
)::HardwareCalibrationProfile
    return _calibrate_cpu_baseline_profile(snapshot; budget_seconds)
end

function _calibrate_cpu_baseline_profile(
    snapshot::HardwareDiscoverySnapshot;
    budget_seconds::Real=5.0,
)::HardwareCalibrationProfile
    budget = Float64(budget_seconds)
    isfinite(budget) && budget > 0.0 ||
        throw(ArgumentError("calibration budget_seconds must be positive"))
    # Small bounded representative FP64 dense solve to measure host CPU throughput
    n = 64
    b = 32
    A = Matrix{Float64}(undef, n, n)
    B = Matrix{Float64}(undef, n, b)
    for j in 1:n, i in 1:n
        A[i, j] = i == j ? 4.0 : (abs(i - j) == 1 ? -0.5 : 0.0)
    end
    for j in 1:b, i in 1:n
        B[i, j] = sin(0.1 * i + 0.05 * j)
    end
    F = lu(A)
    X = F \ B
    t0 = time_ns()
    iters = 10
    for _ in 1:iters
        ldiv!(X, F, B)
    end
    elapsed_s = max((time_ns() - t0) * 1.0e-9, 1.0e-9)
    # 2 * n^2 * b flops per triangular back-solve
    gflops = (iters * 2.0 * n * n * b) / (elapsed_s * 1.0e9)
    metrics = DeviceCalibrationMetrics[]
    cpu_dev = findfirst(d -> d.backend_kind === CPUBackend, snapshot.devices)
    if cpu_dev !== nothing
        push!(metrics, DeviceCalibrationMetrics(;
            device_id=snapshot.devices[cpu_dev].device_id,
            dense_fp64_gflops=gflops,
            sparse_fp64_gflops=gflops,
            calibrated_workloads=Symbol[:admittance_batch_float64],
        ))
    end
    return HardwareCalibrationProfile(;
        environment_fingerprint_sha256=snapshot.environment_fingerprint_sha256,
        calibration_budget_seconds=budget,
        device_metrics=metrics,
    )
end

function calibrate_compute_hardware(;
    budget_seconds::Real=5.0,
    snapshot::Union{Nothing,HardwareDiscoverySnapshot}=nothing,
)::HardwareCalibrationProfile
    backend = active_solver_backend()
    snap = snapshot === nothing ? discover_compute_hardware(; backend) : snapshot
    backend === nothing && return _calibrate_cpu_baseline_profile(snap; budget_seconds)
    return calibrate_compute_hardware(backend, snap; budget_seconds)
end

struct ComputeWorkloadProfile
    domain::Symbol
    node_count::Int
    batch_count::Int
    resident_step_count::Int
    matrix_value_type::Symbol
    matrix_structure::Symbol
    fixed_topology::Bool
    switching_event_density::Float64
    requires_fp64::Bool
    estimated_device_bytes::Int
    memory_headroom_fraction::Float64

    function ComputeWorkloadProfile(;
        domain::Symbol=:emt_network,
        node_count::Integer,
        batch_count::Integer=1,
        resident_step_count::Integer=1,
        matrix_value_type::Symbol=:float64,
        matrix_structure::Symbol=:sparse,
        fixed_topology::Bool=true,
        switching_event_density::Real=0.0,
        requires_fp64::Bool=true,
        estimated_device_bytes::Union{Nothing,Integer}=nothing,
        memory_headroom_fraction::Real=0.80,
    )
        n = Int(node_count)
        b = Int(batch_count)
        steps = Int(resident_step_count)
        n > 0 && b > 0 && steps > 0 ||
            throw(ArgumentError("node_count, batch_count, and resident_step_count must be positive"))
        matrix_value_type in (:float64, :complex_float64) ||
            throw(ArgumentError("matrix_value_type must be :float64 or :complex_float64"))
        matrix_structure in (:sparse, :dense) ||
            throw(ArgumentError("matrix_structure must be :sparse or :dense"))
        ev_density = Float64(switching_event_density)
        isfinite(ev_density) && 0.0 <= ev_density <= 1.0 ||
            throw(ArgumentError("switching_event_density must lie in [0, 1]"))
        headroom = Float64(memory_headroom_fraction)
        isfinite(headroom) && 0.0 < headroom <= 1.0 ||
            throw(ArgumentError("memory_headroom_fraction must lie in (0, 1]"))
        est = estimated_device_bytes === nothing ?
            estimate_admittance_batch_device_bytes(n, b; matrix_value_type) :
            Int(estimated_device_bytes)
        est > 0 || throw(ArgumentError("estimated_device_bytes must be positive"))
        return new(
            domain,
            n,
            b,
            steps,
            matrix_value_type,
            matrix_structure,
            fixed_topology,
            ev_density,
            requires_fp64,
            est,
            headroom,
        )
    end
end

struct ComputeExecutionRequest
    mode::PerformanceExecutionMode
    selected_device_id::Union{Nothing,String}
    job_count::Int
    worker_count::Int
    memory_limit_bytes::Int
    deterministic::Bool
    allow_pre_execution_cpu_fallback::Bool
    require_qualified_backend::Bool

    function ComputeExecutionRequest(
        mode::PerformanceExecutionMode;
        selected_device_id::Union{Nothing,AbstractString}=nothing,
        job_count::Integer=1,
        worker_count::Integer=1,
        memory_limit_bytes::Integer=14 * 1024^3,
        deterministic::Bool=true,
        allow_pre_execution_cpu_fallback::Bool=true,
        require_qualified_backend::Bool=true,
    )
        jobs = Int(job_count)
        workers = Int(worker_count)
        mem = Int(memory_limit_bytes)
        jobs > 0 && workers > 0 && workers <= jobs ||
            throw(ArgumentError("invalid job_count / worker_count"))
        mem > 0 || throw(ArgumentError("memory_limit_bytes must be positive"))
        deterministic || throw(ArgumentError(
            "AIMORA compute execution must preserve deterministic state ownership",
        ))
        dev_id = selected_device_id === nothing ? nothing : strip(String(selected_device_id))
        if mode === ExplicitDeviceExecution && (dev_id === nothing || isempty(dev_id))
            throw(ArgumentError("ExplicitDeviceExecution requires a non-empty selected_device_id"))
        end
        return new(
            mode,
            dev_id,
            jobs,
            workers,
            mem,
            deterministic,
            allow_pre_execution_cpu_fallback,
            require_qualified_backend,
        )
    end
end

struct ComputeDeviceEvaluation
    device_id::String
    backend_kind::ComputeBackendKind
    admitted::Bool
    code::Symbol
    reason::String
    estimated_end_to_end_ms::Union{Nothing,Float64}
end

struct ComputeExecutionDecision
    request::ComputeExecutionRequest
    selected_mode::PerformanceExecutionMode
    selected_device_ids::Vector{String}
    workload::ComputeWorkloadProfile
    discovery::HardwareDiscoverySnapshot
    evaluations::Vector{ComputeDeviceEvaluation}
    unsupported_capabilities::Vector{String}
    used_calibration_profile::Bool
    fallback_reason::Union{Nothing,String}
    selection_reason::String
end

function _find_device_metrics(
    calibration::Union{Nothing,HardwareCalibrationProfile},
    device_id::String,
)::Union{Nothing,DeviceCalibrationMetrics}
    calibration === nothing && return nothing
    idx = findfirst(m -> m.device_id == device_id, calibration.device_metrics)
    return idx === nothing ? nothing : calibration.device_metrics[idx]
end

function _workload_calibration_key(
    matrix_structure::Symbol,
    matrix_value_type::Symbol,
)::Symbol
    if matrix_structure === :sparse
        return matrix_value_type === :complex_float64 ?
            :sparse_admittance_batch_complex_float64 :
            :sparse_admittance_batch_float64
    end
    return matrix_value_type === :complex_float64 ?
        :admittance_batch_complex_float64 :
        :admittance_batch_float64
end

function _estimate_device_e2e_ms(
    dev::ComputeDeviceDescriptor,
    workload::ComputeWorkloadProfile,
    metrics::Union{Nothing,DeviceCalibrationMetrics},
)::Union{Nothing,Float64}
    metrics === nothing && return nothing
    required_key = _workload_calibration_key(
        workload.matrix_structure,
        workload.matrix_value_type,
    )
    (required_key in metrics.calibrated_workloads) || return nothing
    elem_bytes = workload.matrix_value_type === :complex_float64 ? 16 : 8
    flop_mult = workload.matrix_value_type === :complex_float64 ? 4.0 : 1.0
    solve_flops = flop_mult * 2.0 * workload.node_count * workload.node_count *
        workload.batch_count * workload.resident_step_count
    gflops = workload.matrix_structure === :sparse ?
        metrics.sparse_fp64_gflops : metrics.dense_fp64_gflops
    gflops > 0.0 || return nothing
    solve_ms = (solve_flops / (gflops * 1.0e9)) * 1.0e3
    if dev.backend_kind === CPUBackend
        return solve_ms
    end
    if !dev.unified_memory &&
       (metrics.host_to_device_gb_per_s <= 0.0 || metrics.device_to_host_gb_per_s <= 0.0)
        return nothing
    end
    transfer_bytes = Float64(elem_bytes * workload.node_count * workload.batch_count)
    # Switching-event density increases host-device synchronization frequency.
    sync_trips = 1.0 + workload.switching_event_density * workload.resident_step_count
    h2d_ms = dev.unified_memory ? 0.0 :
        (sync_trips * transfer_bytes / (metrics.host_to_device_gb_per_s * 1.0e9)) * 1.0e3
    d2h_ms = dev.unified_memory ? 0.0 :
        (sync_trips * transfer_bytes / (metrics.device_to_host_gb_per_s * 1.0e9)) * 1.0e3
    launch_ms = (metrics.kernel_launch_overhead_us * workload.resident_step_count) * 1.0e-3
    return solve_ms + h2d_ms + d2h_ms + launch_ms
end

function _evaluate_device_for_workload(
    dev::ComputeDeviceDescriptor,
    request::ComputeExecutionRequest,
    workload::ComputeWorkloadProfile,
    calibration::Union{Nothing,HardwareCalibrationProfile},
)::ComputeDeviceEvaluation
    if workload.requires_fp64 && !dev.supports_fp64
        return ComputeDeviceEvaluation(
            dev.device_id, dev.backend_kind, false, :fp64_unsupported,
            "Device $(dev.device_id) ($(dev.name)) does not support native IEEE-754 Float64; silent precision downgrade is prohibited.",
            nothing,
        )
    end
    if workload.matrix_value_type === :complex_float64 && !dev.supports_complex_fp64
        return ComputeDeviceEvaluation(
            dev.device_id, dev.backend_kind, false, :complex_fp64_unsupported,
            "Device $(dev.device_id) ($(dev.name)) does not support qualified ComplexF64 linear algebra.",
            nothing,
        )
    end
    if request.require_qualified_backend &&
       Int(dev.qualification_status) < Int(BackendIndependentlyVerified)
        return ComputeDeviceEvaluation(
            dev.device_id, dev.backend_kind, false, :backend_not_qualified,
            "Device $(dev.device_id) ($(dev.backend_kind)) has qualification status $(dev.qualification_status); independent verification is required.",
            nothing,
        )
    end
    if dev.backend_kind !== CPUBackend
        if !workload.fixed_topology && !dev.supports_sparse_linalg
            return ComputeDeviceEvaluation(
                dev.device_id, dev.backend_kind, false, :non_fixed_topology_unsupported,
                "Device $(dev.device_id) requires fixed-topology residency or qualified sparse device factorization.",
                nothing,
            )
        end
        if !dev.supports_dense_linalg && !dev.supports_sparse_linalg
            return ComputeDeviceEvaluation(
                dev.device_id, dev.backend_kind, false, :linalg_unsupported,
                "Device $(dev.device_id) does not expose qualified dense or sparse linear algebra kernels.",
                nothing,
            )
        end
        admitted_bytes = min(
            request.memory_limit_bytes,
            floor(Int, workload.memory_headroom_fraction * dev.free_memory_bytes),
        )
        if workload.estimated_device_bytes > admitted_bytes
            return ComputeDeviceEvaluation(
                dev.device_id, dev.backend_kind, false, :insufficient_device_memory,
                "Workload footprint ($(workload.estimated_device_bytes) B) exceeds admitted memory budget ($(admitted_bytes) B) on $(dev.device_id).",
                nothing,
            )
        end
    end
    metrics = _find_device_metrics(calibration, dev.device_id)
    est_ms = _estimate_device_e2e_ms(dev, workload, metrics)
    if dev.backend_kind !== CPUBackend && metrics !== nothing
        if metrics.measured_crossover_nodes !== nothing &&
           workload.node_count < metrics.measured_crossover_nodes
            return ComputeDeviceEvaluation(
                dev.device_id, dev.backend_kind, false, :below_calibrated_crossover,
                "Workload ($(workload.node_count) nodes) is below calibrated crossover ($(metrics.measured_crossover_nodes) nodes) on $(dev.device_id).",
                est_ms,
            )
        end
        if metrics.measured_crossover_batch !== nothing &&
           workload.batch_count < metrics.measured_crossover_batch
            return ComputeDeviceEvaluation(
                dev.device_id, dev.backend_kind, false, :below_calibrated_crossover,
                "Workload ($(workload.batch_count) batch columns) is below calibrated crossover ($(metrics.measured_crossover_batch)) on $(dev.device_id).",
                est_ms,
            )
        end
    end
    return ComputeDeviceEvaluation(
        dev.device_id,
        dev.backend_kind,
        true,
        :ok,
        "Admitted $(dev.device_id) ($(dev.backend_kind), $(dev.qualification_status)).",
        est_ms,
    )
end

function select_compute_execution(
    request::ComputeExecutionRequest,
    workload::ComputeWorkloadProfile,
    discovery::HardwareDiscoverySnapshot;
    calibration::Union{Nothing,HardwareCalibrationProfile}=nothing,
)
    valid_cal = calibration !== nothing && calibration_profile_valid(calibration, discovery) ?
        calibration : nothing
    evaluations = [
        _evaluate_device_for_workload(dev, request, workload, valid_cal)
        for dev in discovery.devices
    ]
    unsupported = String[]
    for dev in discovery.devices
        for lim in dev.limitations
            push!(unsupported, "$(dev.device_id): $(lim)")
        end
    end

    cpu_eval = findfirst(e -> e.backend_kind === CPUBackend && e.admitted, evaluations)
    cpu_id = cpu_eval === nothing ? "cpu:0" : evaluations[cpu_eval].device_id
    cpu_ms = cpu_eval === nothing ? nothing : evaluations[cpu_eval].estimated_end_to_end_ms
    accel_evals = filter(e -> e.backend_kind !== CPUBackend && e.admitted, evaluations)

    function _cpu_fallback_mode()
        if discovery.distributed_workers > 0 && request.worker_count > 1
            return DistributedBatchExecution
        elseif discovery.julia_threads > 1 && request.job_count >= 4
            return ThreadedBatchExecution
        elseif workload.matrix_structure === :sparse
            return SparseCPUExecution
        else
            return SerialCPUExecution
        end
    end

    if request.mode === ExplicitDeviceExecution
        idx = findfirst(e -> e.device_id == request.selected_device_id, evaluations)
        if idx !== nothing && evaluations[idx].admitted
            ev = evaluations[idx]
            sel_mode = ev.backend_kind === CPUBackend ? _cpu_fallback_mode() :
                (ev.backend_kind === CUDABackend ? NativeCUDABatchExecution : GPUResidentExecution)
            return ComputeExecutionDecision(
                request, sel_mode, [ev.device_id], workload, discovery, evaluations,
                unsupported, valid_cal !== nothing, nothing,
                "Selected explicitly requested device $(ev.device_id): $(ev.reason)",
            )
        end
        reason = idx === nothing ?
            "Requested device $(request.selected_device_id) was not discovered on this host." :
            evaluations[idx].reason
        if request.allow_pre_execution_cpu_fallback && cpu_eval !== nothing
            fb_mode = _cpu_fallback_mode()
            return ComputeExecutionDecision(
                request, fb_mode, [cpu_id], workload, discovery, evaluations,
                unsupported, valid_cal !== nothing, reason,
                "Explicit device $(request.selected_device_id) unavailable; fell back to $(fb_mode): $(reason)",
            )
        end
        return PerformanceUnavailableResult(
            :select_compute_execution,
            ExplicitDeviceExecution,
            idx === nothing ? :device_not_found : evaluations[idx].code,
            reason,
            request.allow_pre_execution_cpu_fallback,
        )
    end

    if request.mode === MultiGPUExecution
        if length(accel_evals) >= 2 && request.job_count >= length(accel_evals)
            ids = [e.device_id for e in accel_evals]
            return ComputeExecutionDecision(
                request, MultiGPUExecution, ids, workload, discovery, evaluations,
                unsupported, valid_cal !== nothing, nothing,
                "Selected multi-GPU independent scenario execution across $(length(ids)) qualified devices.",
            )
        end
        reason = "MultiGPUExecution requires at least two qualified, admitted accelerator devices and matching independent jobs (found $(length(accel_evals)) admitted accelerators)."
        if request.allow_pre_execution_cpu_fallback && cpu_eval !== nothing
            fb_mode = _cpu_fallback_mode()
            return ComputeExecutionDecision(
                request, fb_mode, [cpu_id], workload, discovery, evaluations,
                unsupported, valid_cal !== nothing, reason,
                "MultiGPUExecution unavailable; fell back to $(fb_mode): $(reason)",
            )
        end
        return PerformanceUnavailableResult(
            :select_compute_execution,
            MultiGPUExecution,
            :insufficient_qualified_accelerators,
            reason,
            request.allow_pre_execution_cpu_fallback,
        )
    end

    if request.mode in (GPUResidentExecution, NativeCUDABatchExecution, HybridCPUGPUExecution)
        pool = request.mode === NativeCUDABatchExecution ?
            filter(e -> e.backend_kind === CUDABackend, accel_evals) : accel_evals
        if !isempty(pool)
            sort!(pool; by=e -> e.estimated_end_to_end_ms === nothing ? Inf : e.estimated_end_to_end_ms)
            best = first(pool)
            ids = request.mode === HybridCPUGPUExecution ? [cpu_id, best.device_id] : [best.device_id]
            return ComputeExecutionDecision(
                request, request.mode, ids, workload, discovery, evaluations,
                unsupported, valid_cal !== nothing, nothing,
                "Selected $(request.mode) on $(join(ids, ", ")): $(best.reason)",
            )
        end
        reason = isempty(evaluations) ? "No compute devices discovered." :
            join([e.reason for e in evaluations if e.backend_kind !== CPUBackend], " ")
        isempty(reason) && (reason = "No qualified accelerator devices are available on this host.")
        if request.allow_pre_execution_cpu_fallback && cpu_eval !== nothing
            fb_mode = _cpu_fallback_mode()
            return ComputeExecutionDecision(
                request, fb_mode, [cpu_id], workload, discovery, evaluations,
                unsupported, valid_cal !== nothing, reason,
                "$(request.mode) unavailable; fell back to $(fb_mode): $(reason)",
            )
        end
        return PerformanceUnavailableResult(
            :select_compute_execution,
            request.mode,
            :performance_mode_unavailable,
            reason,
            request.allow_pre_execution_cpu_fallback,
        )
    end

    if request.mode === AutomaticExecution
        # Automatic offload strictly requires valid, fresh end-to-end calibration
        # covering the exact workload, structure, precision, backend, and selected
        # device set (including transfers and multi-device coordination).
        if valid_cal !== nothing && cpu_ms !== nothing && !isempty(accel_evals)
            winning_accels = filter(
                e -> e.estimated_end_to_end_ms !== nothing && e.estimated_end_to_end_ms < cpu_ms,
                accel_evals,
            )
            if !isempty(winning_accels)
                sort!(winning_accels; by=e -> e.estimated_end_to_end_ms::Float64)
                best = first(winning_accels)
                best_ms = best.estimated_end_to_end_ms::Float64
                winning_ids = Set(e.device_id for e in winning_accels)
                required_key = _workload_calibration_key(
                    workload.matrix_structure,
                    workload.matrix_value_type,
                )
                best_combo = nothing
                best_combo_ms = best_ms
                if workload.switching_event_density <= 0.1
                    for combo in valid_cal.multi_device_metrics
                        (required_key in combo.calibrated_workloads) || continue
                        length(combo.device_ids) >= 2 || continue
                        allunique(combo.device_ids) || continue
                        request.job_count >= 2 * length(combo.device_ids) || continue
                        all(id -> id in winning_ids, combo.device_ids) || continue
                        combo.measured_end_to_end_speedup_vs_best_single > 1.0 || continue
                        est_combo_ms = best_ms / combo.measured_end_to_end_speedup_vs_best_single +
                            combo.coordination_overhead_ms
                        if est_combo_ms < best_combo_ms && est_combo_ms < cpu_ms
                            best_combo = combo
                            best_combo_ms = est_combo_ms
                        end
                    end
                end
                if best_combo !== nothing
                    ids = copy(best_combo.device_ids)
                    return ComputeExecutionDecision(
                        request, MultiGPUExecution, ids, workload, discovery, evaluations,
                        unsupported, true, nothing,
                        "Calibrated multi-device end-to-end cost favors $(join(ids, ", ")) ($(round(best_combo_ms; digits=3)) ms < single $(round(best_ms; digits=3)) ms < CPU $(round(cpu_ms; digits=3)) ms).",
                    )
                end
                sel_mode = best.backend_kind === CUDABackend ? NativeCUDABatchExecution : GPUResidentExecution
                return ComputeExecutionDecision(
                    request, sel_mode, [best.device_id], workload, discovery, evaluations,
                    unsupported, true, nothing,
                    "Calibrated single-device end-to-end cost favors $(best.device_id) ($(round(best_ms; digits=3)) ms < CPU $(round(cpu_ms; digits=3)) ms).",
                )
            end
        end
        cpu_mode = _cpu_fallback_mode()
        cpu_reason = valid_cal === nothing ?
            "Selected qualified CPU execution ($(cpu_mode)); no valid hardware calibration profile is loaded to prove end-to-end accelerator advantage." :
            cpu_ms === nothing ?
            "Selected qualified CPU execution ($(cpu_mode)); calibration profile does not contain matched baseline measurements for $(_workload_calibration_key(workload.matrix_structure, workload.matrix_value_type))." :
            "Selected qualified CPU execution ($(cpu_mode)); calibrated end-to-end cost did not prove an accelerator advantage for this workload and precision."
        return ComputeExecutionDecision(
            request, cpu_mode, [cpu_id], workload, discovery, evaluations,
            unsupported, valid_cal !== nothing, nothing, cpu_reason,
        )
    end

    # Explicit CPU modes (SerialCPUExecution, SparseCPUExecution, ThreadedBatchExecution, DistributedBatchExecution)
    return ComputeExecutionDecision(
        request, request.mode, [cpu_id], workload, discovery, evaluations,
        unsupported, valid_cal !== nothing, nothing,
        "Selected explicitly requested CPU execution mode $(request.mode) on $(cpu_id).",
    )
end

function hardware_settings_summary(
    discovery::HardwareDiscoverySnapshot=discover_compute_hardware();
    calibration::Union{Nothing,HardwareCalibrationProfile}=nothing,
)
    cal_valid = calibration !== nothing && calibration_profile_valid(calibration, discovery)
    return (
        os_family=discovery.os_family,
        cpu_architecture=discovery.cpu_architecture,
        cpu_physical_cores=discovery.cpu_physical_cores,
        cpu_logical_threads=discovery.cpu_logical_threads,
        julia_threads=discovery.julia_threads,
        system_total_memory_bytes=discovery.system_total_memory_bytes,
        system_free_memory_bytes=discovery.system_free_memory_bytes,
        environment_fingerprint_sha256=discovery.environment_fingerprint_sha256,
        calibration_valid=cal_valid,
        devices=[
            (
                device_id=d.device_id,
                backend_kind=d.backend_kind,
                device_kind=d.device_kind,
                vendor=d.vendor,
                architecture=d.architecture,
                name=d.name,
                unified_memory=d.unified_memory,
                total_memory_bytes=d.total_memory_bytes,
                free_memory_bytes=d.free_memory_bytes,
                supports_fp64=d.supports_fp64,
                supports_complex_fp64=d.supports_complex_fp64,
                supports_dense_linalg=d.supports_dense_linalg,
                supports_sparse_linalg=d.supports_sparse_linalg,
                qualification_status=d.qualification_status,
                limitations=copy(d.limitations),
            )
            for d in discovery.devices
        ],
    )
end
