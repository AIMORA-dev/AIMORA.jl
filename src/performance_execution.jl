module PerformanceExecution

export PerformanceExecutionMode,
       AutomaticExecution,
       SerialCPUExecution,
       SparseCPUExecution,
       ThreadedBatchExecution,
       DistributedBatchExecution,
       NativeCUDABatchExecution,
       GPUResidentExecution,
       HybridCPUGPUExecution,
       MultiGPUExecution,
       ExplicitDeviceExecution,
       ComputeBackendKind,
       CPUBackend,
       CUDABackend,
       ROCmBackend,
       OneAPIBackend,
       MetalBackend,
       VulkanComputeBackend,
       OpenCLBackend,
       CustomComputeBackend,
       ComputeDeviceKind,
       CPUDevice,
       DiscreteGPUDevice,
       IntegratedGPUDevice,
       AcceleratorDevice,
       BackendQualificationStatus,
       BackendUnqualified,
       BackendImplemented,
       BackendExperimentallyTested,
       BackendIndependentlyVerified,
       BackendIntegrated,
       BackendPublished,
       ComputeDeviceDescriptor,
       HardwareDiscoverySnapshot,
       AbstractComputeBackendProvider,
       CPUComputeBackendProvider,
       DeviceCalibrationMetrics,
       MultiDeviceCalibrationMetrics,
       HardwareCalibrationProfile,
       ComputeWorkloadProfile,
       ComputeExecutionRequest,
       ComputeDeviceEvaluation,
       ComputeExecutionDecision,
       PerformanceExecutionRequest,
       PerformanceCapability,
       PerformanceDeviceSnapshot,
       PerformanceWorkloadProfile,
       PerformanceSelectionDecision,
       PerformanceUnavailableResult,
       PerformancePreparation,
       PerformanceExecutionReport,
       performance_capabilities,
       performance_device_snapshot,
       performance_mode_available,
       estimate_admittance_batch_device_bytes,
       prepare_performance_execution,
       select_performance_execution,
       backend_kind,
       backend_qualification_status,
       discover_backend_devices,
       register_compute_backend_provider!,
       unregister_compute_backend_provider!,
       registered_compute_backend_providers,
       discover_compute_hardware,
       calibration_profile_valid,
       save_hardware_calibration_profile,
       load_hardware_calibration_profile,
       calibrate_compute_hardware,
       select_compute_execution,
       hardware_settings_summary

using ..AIMORA: AbstractAIMORASolverBackend, active_solver_backend

@enum PerformanceExecutionMode begin
    AutomaticExecution
    SerialCPUExecution
    SparseCPUExecution
    ThreadedBatchExecution
    DistributedBatchExecution
    NativeCUDABatchExecution
    GPUResidentExecution
    HybridCPUGPUExecution
    MultiGPUExecution
    ExplicitDeviceExecution
end

struct PerformanceExecutionRequest
    mode::PerformanceExecutionMode
    job_count::Int
    worker_count::Int
    memory_limit_bytes::Int
    deterministic::Bool
    allow_pre_execution_cpu_fallback::Bool

    function PerformanceExecutionRequest(
        mode::PerformanceExecutionMode;
        job_count::Integer=1,
        worker_count::Integer=1,
        memory_limit_bytes::Integer=14 * 1024^3,
        deterministic::Bool=true,
        allow_pre_execution_cpu_fallback::Bool=false,
    )
        jobs = Int(job_count)
        workers = Int(worker_count)
        memory = Int(memory_limit_bytes)
        jobs > 0 || throw(ArgumentError("performance job_count must be positive"))
        workers > 0 || throw(ArgumentError("performance worker_count must be positive"))
        workers <= jobs || throw(ArgumentError(
            "performance worker_count cannot exceed job_count",
        ))
        memory > 0 || throw(ArgumentError(
            "performance memory_limit_bytes must be positive",
        ))
        deterministic || throw(ArgumentError(
            "AIMORA performance execution must preserve deterministic collection",
        ))
        mode in (SerialCPUExecution, SparseCPUExecution) && workers != 1 &&
            throw(ArgumentError("serial and sparse CPU requests require one worker"))
        return new(
            mode,
            jobs,
            workers,
            memory,
            deterministic,
            allow_pre_execution_cpu_fallback,
        )
    end
end

struct PerformanceCapability
    mode::PerformanceExecutionMode
    available::Bool
    deterministic::Bool
    maximum_workers::Int
    minimum_jobs::Int
    backend::Symbol
    reason::String

    function PerformanceCapability(
        mode::PerformanceExecutionMode,
        available::Bool,
        deterministic::Bool,
        maximum_workers::Integer,
        backend::Symbol,
        reason::AbstractString,
        minimum_jobs::Integer=1,
    )
        workers = Int(maximum_workers)
        jobs = Int(minimum_jobs)
        workers >= 0 || throw(ArgumentError(
            "performance capability maximum_workers must be nonnegative",
        ))
        available && workers == 0 && throw(ArgumentError(
            "available performance capability requires at least one worker",
        ))
        jobs > 0 || throw(ArgumentError(
            "performance capability minimum_jobs must be positive",
        ))
        backend == Symbol("") && throw(ArgumentError(
            "performance capability backend must not be empty",
        ))
        isempty(strip(reason)) && throw(ArgumentError(
            "performance capability reason must not be empty",
        ))
        return new(
            mode,
            available,
            deterministic,
            workers,
            jobs,
            backend,
            String(reason),
        )
    end
end

struct PerformanceUnavailableResult
    operation::Symbol
    requested_mode::PerformanceExecutionMode
    code::Symbol
    message::String
    cpu_fallback_permitted::Bool
end

struct PerformancePreparation
    request::PerformanceExecutionRequest
    selected_mode::PerformanceExecutionMode
    backend::Symbol
    fallback_reason::Union{Nothing,String}
end

struct PerformanceExecutionReport
    preparation::PerformancePreparation
    complete_results::Int
    result_signature_sha256::String
    exact_discrete_identity::Bool
    maximum_scaled_residual::Float64
    maximum_scaled_error::Float64
    setup_seconds::Float64
    execution_seconds::Float64
    output_seconds::Float64
    retained_bytes::Int
    speedup::Union{Nothing,Float64}
    parallel_efficiency::Union{Nothing,Float64}
    crossover_jobs::Union{Nothing,Int}

    function PerformanceExecutionReport(
        preparation::PerformancePreparation;
        complete_results::Integer,
        result_signature_sha256::AbstractString,
        exact_discrete_identity::Bool,
        maximum_scaled_residual::Real,
        maximum_scaled_error::Real,
        setup_seconds::Real,
        execution_seconds::Real,
        output_seconds::Real,
        retained_bytes::Integer,
        speedup::Union{Nothing,Real}=nothing,
        parallel_efficiency::Union{Nothing,Real}=nothing,
        crossover_jobs::Union{Nothing,Integer}=nothing,
    )
        results = Int(complete_results)
        signature = lowercase(String(result_signature_sha256))
        residual = Float64(maximum_scaled_residual)
        error = Float64(maximum_scaled_error)
        timings = Float64.((setup_seconds, execution_seconds, output_seconds))
        bytes = Int(retained_bytes)
        measured_speedup = speedup === nothing ? nothing : Float64(speedup)
        efficiency = parallel_efficiency === nothing ? nothing :
            Float64(parallel_efficiency)
        crossover = crossover_jobs === nothing ? nothing : Int(crossover_jobs)
        results == preparation.request.job_count || throw(ArgumentError(
            "performance report must contain every requested result",
        ))
        occursin(r"^[0-9a-f]{64}$", signature) || throw(ArgumentError(
            "performance result signature must be 64 lowercase hex characters",
        ))
        exact_discrete_identity || throw(ArgumentError(
            "performance report requires exact discrete identity",
        ))
        isfinite(residual) && residual >= 0.0 || throw(ArgumentError(
            "performance maximum residual must be finite and nonnegative",
        ))
        isfinite(error) && error >= 0.0 || throw(ArgumentError(
            "performance maximum error must be finite and nonnegative",
        ))
        all(value -> isfinite(value) && value >= 0.0, timings) ||
            throw(ArgumentError(
                "performance phase timings must be finite and nonnegative",
            ))
        bytes >= 0 || throw(ArgumentError(
            "performance retained bytes must be nonnegative",
        ))
        measured_speedup === nothing ||
            isfinite(measured_speedup) && measured_speedup > 0.0 ||
            throw(ArgumentError("performance speedup must be finite and positive"))
        efficiency === nothing || isfinite(efficiency) && efficiency > 0.0 ||
            throw(ArgumentError(
                "performance parallel efficiency must be finite and positive",
            ))
        crossover === nothing || crossover > 0 || throw(ArgumentError(
            "performance crossover job count must be positive",
        ))
        return new(
            preparation,
            results,
            signature,
            exact_discrete_identity,
            residual,
            error,
            timings...,
            bytes,
            measured_speedup,
            efficiency,
            crossover,
        )
    end
end

performance_capabilities(::AbstractAIMORASolverBackend) = PerformanceCapability[]

function performance_capabilities()
    backend = active_solver_backend()
    if backend === nothing
        reason = "No AIMORA production solver backend is active."
        return [
            PerformanceCapability(mode, false, true, 0, :open_core, reason)
            for mode in instances(PerformanceExecutionMode)
        ]
    end
    capabilities = performance_capabilities(backend)
    all(capability -> capability isa PerformanceCapability, capabilities) ||
        throw(ArgumentError(
            "performance backend capabilities must use PerformanceCapability",
        ))
    length(unique(getfield.(capabilities, :mode))) == length(capabilities) ||
        throw(ArgumentError("performance backend repeats an execution mode"))
    return capabilities
end

function performance_mode_available(mode::PerformanceExecutionMode)
    capabilities = performance_capabilities()
    index = findfirst(capability -> capability.mode == mode, capabilities)
    return index !== nothing && capabilities[index].available
end

function prepare_performance_execution(
    ::AbstractAIMORASolverBackend,
    request::PerformanceExecutionRequest,
)
    return PerformanceUnavailableResult(
        :prepare_performance_execution,
        request.mode,
        :unsupported_performance_mode,
        "The active solver backend does not implement the requested performance mode.",
        request.allow_pre_execution_cpu_fallback,
    )
end


function _prepare_performance_execution_for_backend(
    backend::AbstractAIMORASolverBackend,
    request::PerformanceExecutionRequest,
)
    capabilities = performance_capabilities(backend)
    if any(capability -> capability.mode == request.mode, capabilities)
        return prepare_performance_execution(backend, request)
    end
    backend_symbol = isempty(capabilities) ? :aimora_production : first(capabilities).backend
    if request.mode === AutomaticExecution
        snapshot = performance_device_snapshot(backend)
        dist_cap = _find_capability(capabilities, DistributedBatchExecution)
        if dist_cap !== nothing && dist_cap.available &&
           snapshot.distributed_workers > 0 && request.worker_count > 1 &&
           request.worker_count <= min(snapshot.distributed_workers, dist_cap.maximum_workers) &&
           request.job_count >= dist_cap.minimum_jobs
            return PerformancePreparation(
                request,
                DistributedBatchExecution,
                backend_symbol,
                nothing,
            )
        end
        thread_cap = _find_capability(capabilities, ThreadedBatchExecution)
        if thread_cap !== nothing && thread_cap.available &&
           snapshot.cpu_threads > 1 && request.job_count >= max(4, thread_cap.minimum_jobs) &&
           request.worker_count <= min(snapshot.cpu_threads, thread_cap.maximum_workers)
            return PerformancePreparation(
                request,
                ThreadedBatchExecution,
                backend_symbol,
                nothing,
            )
        end
        sparse_cap = _find_capability(capabilities, SparseCPUExecution)
        if sparse_cap !== nothing && sparse_cap.available
            return PerformancePreparation(
                request,
                SparseCPUExecution,
                backend_symbol,
                nothing,
            )
        end
        serial_cap = _find_capability(capabilities, SerialCPUExecution)
        if serial_cap !== nothing && serial_cap.available
            return PerformancePreparation(
                request,
                SerialCPUExecution,
                backend_symbol,
                nothing,
            )
        end
    elseif request.allow_pre_execution_cpu_fallback
        sparse_cap = _find_capability(capabilities, SparseCPUExecution)
        if sparse_cap !== nothing && sparse_cap.available
            return PerformancePreparation(
                request,
                SparseCPUExecution,
                backend_symbol,
                "$(request.mode) is not supported by the active solver backend.",
            )
        end
    end
    return PerformanceUnavailableResult(
        :prepare_performance_execution,
        request.mode,
        :performance_mode_unavailable,
        "$(request.mode) is not supported by the active solver backend.",
        request.allow_pre_execution_cpu_fallback,
    )
end

function prepare_performance_execution(request::PerformanceExecutionRequest)
    backend = active_solver_backend()
    backend === nothing && return PerformanceUnavailableResult(
        :prepare_performance_execution,
        request.mode,
        :solver_backend_unavailable,
        "No AIMORA production solver backend is active.",
        request.allow_pre_execution_cpu_fallback,
    )
    return _prepare_performance_execution_for_backend(backend, request)
end

struct PerformanceDeviceSnapshot
    cpu_threads::Int
    distributed_workers::Int
    cuda_available::Bool
    cuda_device_ordinal::Int
    cuda_compute_major::Int
    cuda_compute_minor::Int
    cuda_multiprocessor_count::Int
    cuda_free_memory_bytes::Int
    cuda_total_memory_bytes::Int
    cuda_runtime_version::Int

    function PerformanceDeviceSnapshot(;
        cpu_threads::Integer=Threads.nthreads(),
        distributed_workers::Integer=0,
        cuda_available::Bool=false,
        cuda_device_ordinal::Integer=-1,
        cuda_compute_major::Integer=0,
        cuda_compute_minor::Integer=0,
        cuda_multiprocessor_count::Integer=0,
        cuda_free_memory_bytes::Integer=0,
        cuda_total_memory_bytes::Integer=0,
        cuda_runtime_version::Integer=0,
    )
        threads = Int(cpu_threads)
        workers = Int(distributed_workers)
        ordinal = Int(cuda_device_ordinal)
        major = Int(cuda_compute_major)
        minor = Int(cuda_compute_minor)
        sms = Int(cuda_multiprocessor_count)
        free_bytes = Int(cuda_free_memory_bytes)
        total_bytes = Int(cuda_total_memory_bytes)
        runtime_version = Int(cuda_runtime_version)
        threads > 0 || throw(ArgumentError("cpu_threads must be positive"))
        workers >= 0 || throw(ArgumentError("distributed_workers must be nonnegative"))
        major >= 0 && minor >= 0 || throw(ArgumentError(
            "CUDA compute capability components must be nonnegative",
        ))
        sms >= 0 || throw(ArgumentError(
            "CUDA multiprocessor count must be nonnegative",
        ))
        free_bytes >= 0 && total_bytes >= 0 || throw(ArgumentError(
            "CUDA memory sizes must be nonnegative",
        ))
        free_bytes <= total_bytes || throw(ArgumentError(
            "CUDA free memory cannot exceed total device memory",
        ))
        runtime_version >= 0 || throw(ArgumentError(
            "CUDA runtime version must be nonnegative",
        ))
        return new(
            threads,
            workers,
            cuda_available,
            ordinal,
            major,
            minor,
            sms,
            free_bytes,
            total_bytes,
            runtime_version,
        )
    end
end

function estimate_admittance_batch_device_bytes(
    node_count::Integer,
    batch_count::Integer;
    matrix_value_type::Symbol=:float64,
)
    n = Int(node_count)
    b = Int(batch_count)
    n > 0 || throw(ArgumentError("node_count must be positive"))
    b > 0 || throw(ArgumentError("batch_count must be positive"))
    element_bytes = if matrix_value_type === :float64
        sizeof(Float64)
    elseif matrix_value_type === :complex_float64
        sizeof(ComplexF64)
    else
        throw(ArgumentError(
            "matrix_value_type must be :float64 or :complex_float64",
        ))
    end
    # Account for resident LU factor, RHS batch, voltage batch, pivot + info arrays,
    # and conservative cuSOLVER factorization scratch (~1.5x matrix footprint).
    factor_bytes = element_bytes * n * n
    batch_bytes = 2 * element_bytes * n * b
    metadata_bytes = sizeof(Cint) * (n + 1)
    scratch_bytes = cld(3 * factor_bytes, 2)
    return factor_bytes + batch_bytes + metadata_bytes + scratch_bytes
end

struct PerformanceWorkloadProfile
    node_count::Int
    batch_count::Int
    matrix_value_type::Symbol
    fixed_topology::Bool
    estimated_device_bytes::Int
    minimum_gpu_nodes::Int
    minimum_gpu_jobs::Int
    minimum_threaded_jobs::Int
    minimum_cuda_compute_major::Int
    gpu_memory_headroom_fraction::Float64

    function PerformanceWorkloadProfile(;
        node_count::Integer,
        batch_count::Integer,
        matrix_value_type::Symbol=:float64,
        fixed_topology::Bool=true,
        estimated_device_bytes::Union{Nothing,Integer}=nothing,
        minimum_gpu_nodes::Integer=64,
        minimum_gpu_jobs::Integer=256,
        minimum_threaded_jobs::Integer=4,
        minimum_cuda_compute_major::Integer=6,
        gpu_memory_headroom_fraction::Real=0.80,
    )
        n = Int(node_count)
        b = Int(batch_count)
        n > 0 || throw(ArgumentError("workload node_count must be positive"))
        b > 0 || throw(ArgumentError("workload batch_count must be positive"))
        matrix_value_type in (:float64, :complex_float64) || throw(ArgumentError(
            "workload matrix_value_type must be :float64 or :complex_float64",
        ))
        est = estimated_device_bytes === nothing ?
            estimate_admittance_batch_device_bytes(n, b; matrix_value_type) :
            Int(estimated_device_bytes)
        est > 0 || throw(ArgumentError("estimated_device_bytes must be positive"))
        min_nodes = Int(minimum_gpu_nodes)
        min_jobs = Int(minimum_gpu_jobs)
        min_threads = Int(minimum_threaded_jobs)
        min_major = Int(minimum_cuda_compute_major)
        headroom = Float64(gpu_memory_headroom_fraction)
        min_nodes > 0 && min_jobs > 0 && min_threads > 0 || throw(ArgumentError(
            "workload crossover thresholds must be positive",
        ))
        min_major >= 0 || throw(ArgumentError(
            "minimum_cuda_compute_major must be nonnegative",
        ))
        isfinite(headroom) && 0.0 < headroom <= 1.0 || throw(ArgumentError(
            "gpu_memory_headroom_fraction must be in (0, 1]",
        ))
        return new(
            n,
            b,
            matrix_value_type,
            fixed_topology,
            est,
            min_nodes,
            min_jobs,
            min_threads,
            min_major,
            headroom,
        )
    end
end

struct PerformanceSelectionDecision
    preparation::PerformancePreparation
    workload::PerformanceWorkloadProfile
    device_snapshot::PerformanceDeviceSnapshot
    selection_reason::String
end

function performance_device_snapshot(::AbstractAIMORASolverBackend)
    return PerformanceDeviceSnapshot(; cpu_threads=Threads.nthreads())
end

function performance_device_snapshot()
    backend = active_solver_backend()
    backend === nothing && return PerformanceDeviceSnapshot(; cpu_threads=Threads.nthreads())
    return performance_device_snapshot(backend)
end

function _find_capability(
    capabilities::AbstractVector{PerformanceCapability},
    mode::PerformanceExecutionMode,
)
    index = findfirst(capability -> capability.mode == mode, capabilities)
    return index === nothing ? nothing : capabilities[index]
end

function _cuda_admission_check(
    capabilities::AbstractVector{PerformanceCapability},
    request::PerformanceExecutionRequest,
    workload::PerformanceWorkloadProfile,
    snapshot::PerformanceDeviceSnapshot,
)
    cuda_cap = _find_capability(capabilities, NativeCUDABatchExecution)
    if cuda_cap === nothing || !cuda_cap.available || !snapshot.cuda_available
        reason = cuda_cap === nothing ?
            "Native CUDA batch execution is not exposed by the active backend." :
            cuda_cap.reason
        return (false, :performance_mode_unavailable, reason)
    end
    if !workload.fixed_topology
        return (
            false,
            :non_fixed_topology_unsupported,
            "Native CUDA batch execution requires a fixed-topology admittance factorization.",
        )
    end
    if snapshot.cuda_compute_major < workload.minimum_cuda_compute_major
        return (
            false,
            :unsupported_device_architecture,
            "CUDA device compute capability $(snapshot.cuda_compute_major).$(snapshot.cuda_compute_minor) is below the required FP64 minimum $(workload.minimum_cuda_compute_major).0.",
        )
    end
    effective_min_jobs = max(cuda_cap.minimum_jobs, workload.minimum_gpu_jobs)
    if workload.node_count < workload.minimum_gpu_nodes ||
       workload.batch_count < effective_min_jobs ||
       request.job_count < effective_min_jobs
        return (
            false,
            :below_measured_crossover,
            "Workload ($(workload.node_count) nodes, $(workload.batch_count) batch columns, $(request.job_count) jobs) is below the GPU crossover ($(workload.minimum_gpu_nodes) nodes, $(effective_min_jobs) jobs).",
        )
    end
    admitted_device_bytes = min(
        request.memory_limit_bytes,
        floor(Int, workload.gpu_memory_headroom_fraction * snapshot.cuda_free_memory_bytes),
    )
    if workload.estimated_device_bytes > admitted_device_bytes
        return (
            false,
            :insufficient_device_memory,
            "Estimated device footprint ($(workload.estimated_device_bytes) B) exceeds admitted VRAM budget ($(admitted_device_bytes) B from $(snapshot.cuda_free_memory_bytes) B free).",
        )
    end
    return (
        true,
        :ok,
        "Admitted native CUDA execution on device $(snapshot.cuda_device_ordinal) (cc $(snapshot.cuda_compute_major).$(snapshot.cuda_compute_minor), $(workload.estimated_device_bytes) B <= $(admitted_device_bytes) B budget).",
    )
end

function select_performance_execution(
    capabilities::AbstractVector{PerformanceCapability},
    request::PerformanceExecutionRequest,
    workload::PerformanceWorkloadProfile,
    snapshot::PerformanceDeviceSnapshot;
    backend_symbol::Symbol=:aimora_production,
    discovery=nothing,
    calibration=nothing,
)
    if workload.estimated_device_bytes > request.memory_limit_bytes &&
       request.mode === NativeCUDABatchExecution && !request.allow_pre_execution_cpu_fallback
        return PerformanceUnavailableResult(
            :select_performance_execution,
            request.mode,
            :insufficient_device_memory,
            "Estimated device footprint ($(workload.estimated_device_bytes) B) exceeds request memory_limit_bytes ($(request.memory_limit_bytes) B).",
            false,
        )
    end

    if request.mode === AutomaticExecution
        cuda_ok, _, cuda_reason = _cuda_admission_check(
            capabilities, request, workload, snapshot,
        )
        if cuda_ok
            if calibration === nothing || discovery === nothing
                cuda_reason = "No valid hardware calibration profile and discovery snapshot were provided to prove end-to-end CUDA advantage for this workload and precision."
            elseif !calibration_profile_valid(calibration, discovery)
                cuda_reason = "Provided hardware calibration profile is stale or mismatched for the active host discovery snapshot."
            else
                compute_req = ComputeExecutionRequest(
                    AutomaticExecution;
                    job_count=request.job_count,
                    worker_count=request.worker_count,
                    memory_limit_bytes=request.memory_limit_bytes,
                    deterministic=request.deterministic,
                    allow_pre_execution_cpu_fallback=request.allow_pre_execution_cpu_fallback,
                    require_qualified_backend=true,
                )
                compute_wl = ComputeWorkloadProfile(;
                    domain=:admittance_batch,
                    node_count=workload.node_count,
                    batch_count=workload.batch_count,
                    resident_step_count=1,
                    matrix_value_type=workload.matrix_value_type,
                    matrix_structure=:dense,
                    fixed_topology=workload.fixed_topology,
                    switching_event_density=0.0,
                    requires_fp64=true,
                    estimated_device_bytes=workload.estimated_device_bytes,
                    memory_headroom_fraction=workload.gpu_memory_headroom_fraction,
                )
                compute_dec = select_compute_execution(
                    compute_req,
                    compute_wl,
                    discovery;
                    calibration=calibration,
                )
                expected_cuda_id = "cuda:$(snapshot.cuda_device_ordinal)"
                if compute_dec isa ComputeExecutionDecision &&
                   compute_dec.used_calibration_profile &&
                   compute_dec.selected_mode === NativeCUDABatchExecution &&
                   compute_dec.selected_device_ids == [expected_cuda_id]
                    prep = PerformancePreparation(
                        request,
                        NativeCUDABatchExecution,
                        backend_symbol,
                        nothing,
                    )
                    return PerformanceSelectionDecision(
                        prep, workload, snapshot, compute_dec.selection_reason,
                    )
                end
                cuda_reason = compute_dec isa ComputeExecutionDecision ?
                    compute_dec.selection_reason : compute_dec.reason
            end
        end
        dist_cap = _find_capability(capabilities, DistributedBatchExecution)
        if dist_cap !== nothing && dist_cap.available &&
           snapshot.distributed_workers > 0 && request.worker_count > 1 &&
           request.worker_count <= dist_cap.maximum_workers &&
           request.job_count >= dist_cap.minimum_jobs
            reason = "Selected distributed CPU batch execution ($(request.worker_count) workers); GPU not selected: $(cuda_reason)"
            prep = PerformancePreparation(
                request, DistributedBatchExecution, backend_symbol, nothing,
            )
            return PerformanceSelectionDecision(prep, workload, snapshot, reason)
        end
        thread_cap = _find_capability(capabilities, ThreadedBatchExecution)
        if thread_cap !== nothing && thread_cap.available &&
           snapshot.cpu_threads > 1 &&
           request.job_count >= max(thread_cap.minimum_jobs, workload.minimum_threaded_jobs) &&
           request.worker_count <= thread_cap.maximum_workers
            reason = "Selected threaded CPU batch execution ($(min(request.worker_count, snapshot.cpu_threads)) threads); GPU not selected: $(cuda_reason)"
            prep = PerformancePreparation(
                request, ThreadedBatchExecution, backend_symbol, nothing,
            )
            return PerformanceSelectionDecision(prep, workload, snapshot, reason)
        end
        sparse_cap = _find_capability(capabilities, SparseCPUExecution)
        if sparse_cap !== nothing && sparse_cap.available
            reason = "Selected sparse CPU execution; GPU not selected: $(cuda_reason)"
            prep = PerformancePreparation(
                request, SparseCPUExecution, backend_symbol, nothing,
            )
            return PerformanceSelectionDecision(prep, workload, snapshot, reason)
        end
        serial_cap = _find_capability(capabilities, SerialCPUExecution)
        if serial_cap !== nothing && serial_cap.available
            reason = "Selected serial CPU execution; GPU not selected: $(cuda_reason)"
            prep = PerformancePreparation(
                request, SerialCPUExecution, backend_symbol, nothing,
            )
            return PerformanceSelectionDecision(prep, workload, snapshot, reason)
        end
        return PerformanceUnavailableResult(
            :select_performance_execution,
            AutomaticExecution,
            :performance_mode_unavailable,
            "No execution mode is available for automatic selection.",
            request.allow_pre_execution_cpu_fallback,
        )
    end

    if request.mode === NativeCUDABatchExecution
        cuda_ok, code, reason = _cuda_admission_check(
            capabilities, request, workload, snapshot,
        )
        if cuda_ok
            prep = PerformancePreparation(
                request, NativeCUDABatchExecution, backend_symbol, nothing,
            )
            return PerformanceSelectionDecision(prep, workload, snapshot, reason)
        end
        if request.allow_pre_execution_cpu_fallback
            sparse_cap = _find_capability(capabilities, SparseCPUExecution)
            if sparse_cap !== nothing && sparse_cap.available
                fb_reason = "NativeCUDABatchExecution was unavailable before execution: $(reason)"
                prep = PerformancePreparation(
                    request, SparseCPUExecution, backend_symbol, fb_reason,
                )
                return PerformanceSelectionDecision(prep, workload, snapshot, fb_reason)
            end
        end
        return PerformanceUnavailableResult(
            :select_performance_execution,
            NativeCUDABatchExecution,
            code,
            reason,
            request.allow_pre_execution_cpu_fallback,
        )
    end

    cap = _find_capability(capabilities, request.mode)
    if cap !== nothing && cap.available &&
       request.worker_count <= cap.maximum_workers &&
       request.job_count >= cap.minimum_jobs
        prep = PerformancePreparation(request, request.mode, backend_symbol, nothing)
        return PerformanceSelectionDecision(prep, workload, snapshot, cap.reason)
    end
    reason = cap === nothing ?
        "Requested execution mode $(request.mode) is not supported." :
        !cap.available ? cap.reason :
        request.job_count < cap.minimum_jobs ?
        "Requested $(request.job_count) jobs are below the admitted crossover $(cap.minimum_jobs)." :
        "Requested $(request.worker_count) workers exceed the admitted maximum $(cap.maximum_workers)."
    if request.allow_pre_execution_cpu_fallback
        sparse_cap = _find_capability(capabilities, SparseCPUExecution)
        if sparse_cap !== nothing && sparse_cap.available
            fb_reason = "$(request.mode) was unavailable before execution: $(reason)"
            prep = PerformancePreparation(
                request, SparseCPUExecution, backend_symbol, fb_reason,
            )
            return PerformanceSelectionDecision(prep, workload, snapshot, fb_reason)
        end
    end
    return PerformanceUnavailableResult(
        :select_performance_execution,
        request.mode,
        cap === nothing || !cap.available ? :performance_mode_unavailable :
        request.job_count < cap.minimum_jobs ? :below_measured_crossover :
        :worker_limit_exceeded,
        reason,
        request.allow_pre_execution_cpu_fallback,
    )
end

function prepare_performance_execution(
    request::PerformanceExecutionRequest,
    workload::PerformanceWorkloadProfile;
    device_snapshot::Union{Nothing,PerformanceDeviceSnapshot}=nothing,
    discovery=nothing,
    calibration=nothing,
)
    backend = active_solver_backend()
    backend === nothing && return PerformanceUnavailableResult(
        :prepare_performance_execution,
        request.mode,
        :solver_backend_unavailable,
        "No AIMORA production solver backend is active.",
        request.allow_pre_execution_cpu_fallback,
    )
    capabilities = performance_capabilities(backend)
    snapshot = device_snapshot === nothing ?
        performance_device_snapshot(backend) : device_snapshot
    effective_discovery = discovery === nothing && calibration !== nothing ?
        discover_compute_hardware(; backend) : discovery
    return select_performance_execution(
        capabilities,
        request,
        workload,
        snapshot;
        backend_symbol=isempty(capabilities) ? :aimora_production : first(capabilities).backend,
        discovery=effective_discovery,
        calibration=calibration,
    )
end

include("hardware_abstraction.jl")

end
