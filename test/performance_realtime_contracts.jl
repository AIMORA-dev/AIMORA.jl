@testset "performance execution public contracts" begin
    performance = AIMORA.PerformanceExecution
    request = performance.PerformanceExecutionRequest(
        performance.ThreadedBatchExecution;
        job_count=8,
        worker_count=4,
        memory_limit_bytes=14 * 1024^3,
    )
    @test request.deterministic
    @test request.worker_count == 4
    @test !request.allow_pre_execution_cpu_fallback
    preparation = performance.PerformancePreparation(
        request,
        performance.ThreadedBatchExecution,
        :test_backend,
        nothing,
    )
    report = performance.PerformanceExecutionReport(
        preparation;
        complete_results=8,
        result_signature_sha256=repeat("a", 64),
        exact_discrete_identity=true,
        maximum_scaled_residual=1.0e-14,
        maximum_scaled_error=2.0e-14,
        setup_seconds=0.1,
        execution_seconds=0.2,
        output_seconds=0.01,
        retained_bytes=1024,
        speedup=2.0,
        parallel_efficiency=0.5,
        crossover_jobs=8,
    )
    @test report.complete_results == request.job_count
    @test report.exact_discrete_identity
    @test_throws ArgumentError performance.PerformanceExecutionReport(
        preparation;
        complete_results=7,
        result_signature_sha256=repeat("a", 64),
        exact_discrete_identity=true,
        maximum_scaled_residual=0.0,
        maximum_scaled_error=0.0,
        setup_seconds=0.0,
        execution_seconds=0.0,
        output_seconds=0.0,
        retained_bytes=0,
    )
    @test_throws ArgumentError performance.PerformanceExecutionRequest(
        performance.SerialCPUExecution;
        job_count=2,
        worker_count=2,
    )
    @test_throws ArgumentError performance.PerformanceExecutionRequest(
        performance.ThreadedBatchExecution;
        job_count=2,
        worker_count=2,
        deterministic=false,
    )

    if !AIMORA.solver_available()
        capabilities = performance.performance_capabilities()
        @test length(capabilities) == length(instances(performance.PerformanceExecutionMode))
        @test all(!capability.available for capability in capabilities)
        @test all(capability.backend == :open_core for capability in capabilities)
        unavailable = performance.prepare_performance_execution(request)
        @test unavailable isa performance.PerformanceUnavailableResult
        @test unavailable.code == :solver_backend_unavailable
        @test unavailable.requested_mode == performance.ThreadedBatchExecution
        @test !unavailable.cpu_fallback_permitted
        snap = performance.performance_device_snapshot()
        @test snap isa performance.PerformanceDeviceSnapshot
        @test !snap.cuda_available
        @test snap.cpu_threads == Threads.nthreads()
    end
end

@testset "adaptive hardware-aware execution selection contracts" begin
    performance = AIMORA.PerformanceExecution
    real_bytes = performance.estimate_admittance_batch_device_bytes(128, 512; matrix_value_type=:float64)
    complex_bytes = performance.estimate_admittance_batch_device_bytes(128, 512; matrix_value_type=:complex_float64)
    @test real_bytes > 0
    @test complex_bytes > real_bytes
    @test_throws ArgumentError performance.estimate_admittance_batch_device_bytes(0, 64)
    @test_throws ArgumentError performance.estimate_admittance_batch_device_bytes(64, 0)
    @test_throws ArgumentError performance.estimate_admittance_batch_device_bytes(64, 64; matrix_value_type=:float32)

    @test_throws ArgumentError performance.PerformanceDeviceSnapshot(;
        cuda_available=true,
        cuda_free_memory_bytes=200,
        cuda_total_memory_bytes=100,
    )

    make_caps = function (; cuda::Bool=true, threads::Int=6, dist::Int=0)
        return [
            performance.PerformanceCapability(performance.AutomaticExecution, true, true, max(1, threads, dist), :aimora_production, "Auto available."),
            performance.PerformanceCapability(performance.SerialCPUExecution, true, true, 1, :aimora_production, "Serial available."),
            performance.PerformanceCapability(performance.SparseCPUExecution, true, true, 1, :aimora_production, "Sparse available."),
            performance.PerformanceCapability(performance.ThreadedBatchExecution, threads > 1, true, threads > 1 ? threads : 0, :aimora_production, threads > 1 ? "Threaded available." : "Single thread."),
            performance.PerformanceCapability(performance.DistributedBatchExecution, dist > 0, true, dist, :aimora_production, dist > 0 ? "Distributed available." : "No workers."),
            performance.PerformanceCapability(performance.NativeCUDABatchExecution, cuda, true, cuda ? 1 : 0, :aimora_production, cuda ? "CUDA available." : "No CUDA.", 256),
        ]
    end

    discrete_gpu_snapshot = performance.PerformanceDeviceSnapshot(;
        cpu_threads=6,
        distributed_workers=0,
        cuda_available=true,
        cuda_device_ordinal=0,
        cuda_compute_major=8,
        cuda_compute_minor=6,
        cuda_multiprocessor_count=28,
        cuda_free_memory_bytes=10 * 1024^3,
        cuda_total_memory_bytes=12 * 1024^3,
        cuda_runtime_version=12040,
    )
    large_workload = performance.PerformanceWorkloadProfile(;
        node_count=128,
        batch_count=512,
        matrix_value_type=:complex_float64,
        fixed_topology=true,
    )
    auto_req = performance.PerformanceExecutionRequest(
        performance.AutomaticExecution;
        job_count=512,
        worker_count=1,
        memory_limit_bytes=14 * 1024^3,
    )

    # 1. Unified measured-calibration policy: AutomaticExecution stays on CPU without
    # valid calibration, with stale calibration, or with precision-mismatched calibration.
    uncal_auto = performance.select_performance_execution(
        make_caps(; cuda=true, threads=6), auto_req, large_workload, discrete_gpu_snapshot,
    )
    @test uncal_auto isa performance.PerformanceSelectionDecision
    @test uncal_auto.preparation.selected_mode == performance.ThreadedBatchExecution

    cpu_disc_dev = performance.ComputeDeviceDescriptor(;
        device_id="cpu:0",
        backend_kind=performance.CPUBackend,
        device_kind=performance.CPUDevice,
        vendor=:generic,
        architecture="x86_64",
        name="Host CPU",
        supports_fp64=true,
        supports_complex_fp64=true,
        supports_dense_linalg=true,
        supports_sparse_linalg=true,
        qualification_status=performance.BackendPublished,
    )
    cuda_disc_dev = performance.ComputeDeviceDescriptor(;
        device_id="cuda:0",
        backend_kind=performance.CUDABackend,
        device_kind=performance.DiscreteGPUDevice,
        vendor=:nvidia,
        architecture="sm_86",
        name="Qualified CUDA Device #0",
        ordinal=0,
        total_memory_bytes=12 * 1024^3,
        free_memory_bytes=10 * 1024^3,
        supports_fp64=true,
        supports_complex_fp64=true,
        supports_dense_linalg=true,
        supports_sparse_linalg=false,
        supports_async_execution=true,
        qualification_status=performance.BackendIndependentlyVerified,
    )
    cuda_disc_snap = performance.HardwareDiscoverySnapshot(;
        julia_threads=6,
        devices=[cpu_disc_dev, cuda_disc_dev],
    )
    stale_cal = performance.HardwareCalibrationProfile(;
        environment_fingerprint_sha256="0"^64,
        device_metrics=[
            performance.DeviceCalibrationMetrics(;
                device_id="cpu:0",
                dense_fp64_gflops=30.0,
                calibrated_workloads=Symbol[:admittance_batch_complex_float64],
            ),
            performance.DeviceCalibrationMetrics(;
                device_id="cuda:0",
                host_to_device_gb_per_s=24.0,
                device_to_host_gb_per_s=24.0,
                kernel_launch_overhead_us=12.0,
                dense_fp64_gflops=800.0,
                calibrated_workloads=Symbol[:admittance_batch_complex_float64],
            ),
        ],
    )
    stale_auto = performance.select_performance_execution(
        make_caps(; cuda=true, threads=6),
        auto_req,
        large_workload,
        discrete_gpu_snapshot;
        discovery=cuda_disc_snap,
        calibration=stale_cal,
    )
    @test stale_auto isa performance.PerformanceSelectionDecision
    @test stale_auto.preparation.selected_mode == performance.ThreadedBatchExecution

    wrong_prec_cal = performance.HardwareCalibrationProfile(;
        environment_fingerprint_sha256=cuda_disc_snap.environment_fingerprint_sha256,
        device_metrics=[
            performance.DeviceCalibrationMetrics(;
                device_id="cpu:0",
                dense_fp64_gflops=30.0,
                calibrated_workloads=Symbol[:admittance_batch_float64],
            ),
            performance.DeviceCalibrationMetrics(;
                device_id="cuda:0",
                host_to_device_gb_per_s=24.0,
                device_to_host_gb_per_s=24.0,
                kernel_launch_overhead_us=12.0,
                dense_fp64_gflops=800.0,
                calibrated_workloads=Symbol[:admittance_batch_float64],
            ),
        ],
    )
    wrong_prec_auto = performance.select_performance_execution(
        make_caps(; cuda=true, threads=6),
        auto_req,
        large_workload,
        discrete_gpu_snapshot;
        discovery=cuda_disc_snap,
        calibration=wrong_prec_cal,
    )
    @test wrong_prec_auto isa performance.PerformanceSelectionDecision
    @test wrong_prec_auto.preparation.selected_mode == performance.ThreadedBatchExecution

    valid_cuda_cal = performance.HardwareCalibrationProfile(;
        environment_fingerprint_sha256=cuda_disc_snap.environment_fingerprint_sha256,
        device_metrics=[
            performance.DeviceCalibrationMetrics(;
                device_id="cpu:0",
                dense_fp64_gflops=30.0,
                calibrated_workloads=Symbol[:admittance_batch_complex_float64],
            ),
            performance.DeviceCalibrationMetrics(;
                device_id="cuda:0",
                host_to_device_gb_per_s=24.0,
                device_to_host_gb_per_s=24.0,
                kernel_launch_overhead_us=12.0,
                dense_fp64_gflops=800.0,
                calibrated_workloads=Symbol[:admittance_batch_complex_float64],
            ),
        ],
    )
    gpu_decision = performance.select_performance_execution(
        make_caps(; cuda=true, threads=6),
        auto_req,
        large_workload,
        discrete_gpu_snapshot;
        discovery=cuda_disc_snap,
        calibration=valid_cuda_cal,
    )
    @test gpu_decision isa performance.PerformanceSelectionDecision
    @test gpu_decision.preparation.selected_mode == performance.NativeCUDABatchExecution
    @test gpu_decision.preparation.fallback_reason === nothing

    # 2. CPU-only host -> AutomaticExecution selects ThreadedBatchExecution (multicore) or SparseCPUExecution (1 thread).
    cpu_multi = performance.PerformanceDeviceSnapshot(; cpu_threads=6, cuda_available=false)
    cpu_decision = performance.select_performance_execution(
        make_caps(; cuda=false, threads=6), auto_req, large_workload, cpu_multi,
    )
    @test cpu_decision isa performance.PerformanceSelectionDecision
    @test cpu_decision.preparation.selected_mode == performance.ThreadedBatchExecution

    cpu_single = performance.PerformanceDeviceSnapshot(; cpu_threads=1, cuda_available=false)
    sparse_decision = performance.select_performance_execution(
        make_caps(; cuda=false, threads=1), auto_req, large_workload, cpu_single,
    )
    @test sparse_decision isa performance.PerformanceSelectionDecision
    @test sparse_decision.preparation.selected_mode == performance.SparseCPUExecution

    # 3. Distributed workers requested on CPU-only host -> selects DistributedBatchExecution.
    dist_req = performance.PerformanceExecutionRequest(
        performance.AutomaticExecution;
        job_count=64,
        worker_count=4,
    )
    dist_snapshot = performance.PerformanceDeviceSnapshot(; cpu_threads=1, distributed_workers=4, cuda_available=false)
    dist_decision = performance.select_performance_execution(
        make_caps(; cuda=false, threads=1, dist=4), dist_req, large_workload, dist_snapshot,
    )
    @test dist_decision isa performance.PerformanceSelectionDecision
    @test dist_decision.preparation.selected_mode == performance.DistributedBatchExecution

    # 4. Explicit CUDA refusal codes (zero silent fallback when allow_pre_execution_cpu_fallback=false).
    cuda_req = performance.PerformanceExecutionRequest(
        performance.NativeCUDABatchExecution;
        job_count=512,
        worker_count=1,
        allow_pre_execution_cpu_fallback=false,
    )
    # 4a. Low VRAM refusal
    low_vram_snap = performance.PerformanceDeviceSnapshot(;
        cpu_threads=6,
        cuda_available=true,
        cuda_device_ordinal=0,
        cuda_compute_major=8,
        cuda_compute_minor=6,
        cuda_free_memory_bytes=1024 * 1024,
        cuda_total_memory_bytes=12 * 1024^3,
    )
    oom_refusal = performance.select_performance_execution(
        make_caps(; cuda=true, threads=6), cuda_req, large_workload, low_vram_snap,
    )
    @test oom_refusal isa performance.PerformanceUnavailableResult
    @test oom_refusal.code == :insufficient_device_memory

    # 4b. Unsupported compute capability (< 6.0)
    old_arch_snap = performance.PerformanceDeviceSnapshot(;
        cpu_threads=6,
        cuda_available=true,
        cuda_device_ordinal=0,
        cuda_compute_major=5,
        cuda_compute_minor=2,
        cuda_free_memory_bytes=8 * 1024^3,
        cuda_total_memory_bytes=8 * 1024^3,
    )
    arch_refusal = performance.select_performance_execution(
        make_caps(; cuda=true, threads=6), cuda_req, large_workload, old_arch_snap,
    )
    @test arch_refusal isa performance.PerformanceUnavailableResult
    @test arch_refusal.code == :unsupported_device_architecture

    # 4c. Below measured crossover
    small_workload = performance.PerformanceWorkloadProfile(; node_count=16, batch_count=32)
    small_req = performance.PerformanceExecutionRequest(
        performance.NativeCUDABatchExecution;
        job_count=32,
        worker_count=1,
    )
    crossover_refusal = performance.select_performance_execution(
        make_caps(; cuda=true, threads=6), small_req, small_workload, discrete_gpu_snapshot,
    )
    @test crossover_refusal isa performance.PerformanceUnavailableResult
    @test crossover_refusal.code == :below_measured_crossover

    # 4d. Non-fixed topology refusal
    changing_topo = performance.PerformanceWorkloadProfile(;
        node_count=128,
        batch_count=512,
        fixed_topology=false,
    )
    topo_refusal = performance.select_performance_execution(
        make_caps(; cuda=true, threads=6), cuda_req, changing_topo, discrete_gpu_snapshot,
    )
    @test topo_refusal isa performance.PerformanceUnavailableResult
    @test topo_refusal.code == :non_fixed_topology_unsupported

    # 4e. Explicit pre-execution CPU fallback when permitted
    fb_req = performance.PerformanceExecutionRequest(
        performance.NativeCUDABatchExecution;
        job_count=512,
        worker_count=1,
        allow_pre_execution_cpu_fallback=true,
    )
    fb_decision = performance.select_performance_execution(
        make_caps(; cuda=true, threads=6), fb_req, large_workload, low_vram_snap,
    )
    @test fb_decision isa performance.PerformanceSelectionDecision
    @test fb_decision.preparation.selected_mode == performance.SparseCPUExecution
    @test fb_decision.preparation.fallback_reason !== nothing
end

@testset "vendor-independent hardware abstraction, calibration invalidation, and multi-backend policy" begin
    performance = AIMORA.PerformanceExecution

    # 1. Built-in CPU discovery and Studio-ready summary work with zero GPU dependencies
    host_snap = performance.discover_compute_hardware(; include_portable_probes=false)
    @test !isempty(host_snap.devices)
    @test any(d -> d.backend_kind === performance.CPUBackend && d.supports_fp64, host_snap.devices)
    @test occursin(r"^[0-9a-f]{64}$", host_snap.environment_fingerprint_sha256)
    summary = performance.hardware_settings_summary(host_snap)
    @test summary.environment_fingerprint_sha256 == host_snap.environment_fingerprint_sha256
    @test !summary.calibration_valid

    # 2. Bounded CPU calibration + TOML persistence + automatic invalidation on driver/hardware change
    cal = performance.calibrate_compute_hardware(; budget_seconds=2.0, snapshot=host_snap)
    @test performance.calibration_profile_valid(cal, host_snap)
    @test !isempty(cal.device_metrics)
    mktempdir() do dir
        cal_path = joinpath(dir, "hardware_calibration.toml")
        performance.save_hardware_calibration_profile(cal_path, cal)
        loaded = performance.load_hardware_calibration_profile(cal_path, host_snap)
        @test loaded !== nothing
        @test loaded.environment_fingerprint_sha256 == host_snap.environment_fingerprint_sha256
        @test performance.hardware_settings_summary(host_snap; calibration=loaded).calibration_valid

        # Simulate a driver/hardware change -> fingerprint shifts -> profile automatically invalidates
        changed_dev = performance.ComputeDeviceDescriptor(;
            device_id="cpu:0",
            backend_kind=performance.CPUBackend,
            device_kind=performance.CPUDevice,
            vendor=:amd,
            architecture="x86_64",
            name="Upgraded CPU",
            physical_cores=16,
            logical_threads=32,
            total_memory_bytes=host_snap.system_total_memory_bytes,
            free_memory_bytes=host_snap.system_free_memory_bytes,
            unified_memory=true,
            supports_fp64=true,
            supports_complex_fp64=true,
            supports_dense_linalg=true,
            supports_sparse_linalg=true,
            driver_version="native-os-v2",
            runtime_version="julia-next",
            qualification_status=performance.BackendPublished,
        )
        changed_snap = performance.HardwareDiscoverySnapshot(;
            devices=[changed_dev],
        )
        @test changed_snap.environment_fingerprint_sha256 != host_snap.environment_fingerprint_sha256
        @test !performance.calibration_profile_valid(cal, changed_snap)
        @test performance.load_hardware_calibration_profile(cal_path, changed_snap) === nothing
    end

    # 3. Synthetic heterogeneous host: CPU + Apple Silicon Metal (no FP64) + unqualified AMD ROCm
    cpu_dev = performance.ComputeDeviceDescriptor(;
        device_id="cpu:0",
        backend_kind=performance.CPUBackend,
        device_kind=performance.CPUDevice,
        vendor=:apple,
        architecture="aarch64",
        name="Apple Silicon CPU",
        physical_cores=10,
        logical_threads=10,
        total_memory_bytes=32 * 1024^3,
        free_memory_bytes=24 * 1024^3,
        unified_memory=true,
        supports_fp64=true,
        supports_complex_fp64=true,
        supports_dense_linalg=true,
        supports_sparse_linalg=true,
        qualification_status=performance.BackendPublished,
    )
    metal_dev = performance.ComputeDeviceDescriptor(;
        device_id="metal:0",
        backend_kind=performance.MetalBackend,
        device_kind=performance.IntegratedGPUDevice,
        vendor=:apple,
        architecture="apple_silicon_metal",
        name="Apple Silicon Integrated GPU (Metal)",
        total_memory_bytes=32 * 1024^3,
        free_memory_bytes=24 * 1024^3,
        unified_memory=true,
        supports_fp64=false,
        supports_complex_fp64=false,
        supports_dense_linalg=false,
        supports_sparse_linalg=false,
        qualification_status=performance.BackendIndependentlyVerified,
        limitations=["No native IEEE-754 Float64 hardware support."],
    )
    rocm_unqual = performance.ComputeDeviceDescriptor(;
        device_id="rocm:0",
        backend_kind=performance.ROCmBackend,
        device_kind=performance.DiscreteGPUDevice,
        vendor=:amd,
        architecture="gfx1100",
        name="AMD Radeon Pro",
        total_memory_bytes=16 * 1024^3,
        free_memory_bytes=14 * 1024^3,
        supports_fp64=true,
        supports_complex_fp64=true,
        supports_dense_linalg=true,
        qualification_status=performance.BackendImplemented,
    )
    het_snap = performance.HardwareDiscoverySnapshot(;
        os_family=:macos,
        cpu_architecture=:aarch64,
        cpu_physical_cores=10,
        cpu_logical_threads=10,
        julia_threads=4,
        system_total_memory_bytes=32 * 1024^3,
        system_free_memory_bytes=24 * 1024^3,
        devices=[cpu_dev, metal_dev, rocm_unqual],
    )
    fp64_wl = performance.ComputeWorkloadProfile(;
        domain=:emt_network,
        node_count=128,
        batch_count=512,
        resident_step_count=50,
        matrix_value_type=:float64,
        fixed_topology=true,
        requires_fp64=true,
    )
    # Explicit FP64 request on Apple Metal must refuse without silent precision downgrade
    metal_req = performance.ComputeExecutionRequest(
        performance.ExplicitDeviceExecution;
        selected_device_id="metal:0",
        job_count=512,
        allow_pre_execution_cpu_fallback=false,
    )
    metal_refusal = performance.select_compute_execution(metal_req, fp64_wl, het_snap)
    @test metal_refusal isa performance.PerformanceUnavailableResult
    @test metal_refusal.code === :fp64_unsupported

    # Explicit request on unqualified ROCm backend must refuse when require_qualified_backend=true
    rocm_req = performance.ComputeExecutionRequest(
        performance.ExplicitDeviceExecution;
        selected_device_id="rocm:0",
        job_count=512,
        allow_pre_execution_cpu_fallback=false,
        require_qualified_backend=true,
    )
    rocm_refusal = performance.select_compute_execution(rocm_req, fp64_wl, het_snap)
    @test rocm_refusal isa performance.PerformanceUnavailableResult
    @test rocm_refusal.code === :backend_not_qualified

    # Automatic execution transparently routes FP64 physics to qualified CPU
    auto_req = performance.ComputeExecutionRequest(
        performance.AutomaticExecution;
        job_count=512,
        worker_count=4,
    )
    auto_dec = performance.select_compute_execution(auto_req, fp64_wl, het_snap)
    @test auto_dec isa performance.ComputeExecutionDecision
    @test auto_dec.selected_device_ids == ["cpu:0"]
    @test auto_dec.selected_mode === performance.ThreadedBatchExecution

    # 4. Calibrated end-to-end cost model & multi-GPU selection (vendor-agnostic, no hardcoded device names)
    qual_gpu0 = performance.ComputeDeviceDescriptor(;
        device_id="rocm:0",
        backend_kind=performance.ROCmBackend,
        device_kind=performance.DiscreteGPUDevice,
        vendor=:amd,
        architecture="gfx90a",
        name="Qualified GPU 0",
        ordinal=0,
        total_memory_bytes=32 * 1024^3,
        free_memory_bytes=28 * 1024^3,
        supports_fp64=true,
        supports_complex_fp64=true,
        supports_dense_linalg=true,
        supports_sparse_linalg=true,
        supports_async_execution=true,
        qualification_status=performance.BackendIndependentlyVerified,
    )
    qual_gpu1 = performance.ComputeDeviceDescriptor(;
        device_id="rocm:1",
        backend_kind=performance.ROCmBackend,
        device_kind=performance.DiscreteGPUDevice,
        vendor=:amd,
        architecture="gfx90a",
        name="Qualified GPU 1",
        ordinal=1,
        total_memory_bytes=32 * 1024^3,
        free_memory_bytes=28 * 1024^3,
        supports_fp64=true,
        supports_complex_fp64=true,
        supports_dense_linalg=true,
        supports_sparse_linalg=true,
        supports_async_execution=true,
        qualification_status=performance.BackendIndependentlyVerified,
    )
    multi_snap = performance.HardwareDiscoverySnapshot(;
        julia_threads=8,
        devices=[cpu_dev, qual_gpu0, qual_gpu1],
    )
    multi_cal_single_only = performance.HardwareCalibrationProfile(;
        environment_fingerprint_sha256=multi_snap.environment_fingerprint_sha256,
        device_metrics=[
            performance.DeviceCalibrationMetrics(;
                device_id="cpu:0",
                dense_fp64_gflops=40.0,
                sparse_fp64_gflops=25.0,
                calibrated_workloads=Symbol[:sparse_admittance_batch_float64],
            ),
            performance.DeviceCalibrationMetrics(;
                device_id="rocm:0",
                host_to_device_gb_per_s=24.0,
                device_to_host_gb_per_s=24.0,
                kernel_launch_overhead_us=15.0,
                dense_fp64_gflops=1200.0,
                sparse_fp64_gflops=400.0,
                measured_crossover_nodes=64,
                measured_crossover_batch=128,
                calibrated_workloads=Symbol[:sparse_admittance_batch_float64],
            ),
            performance.DeviceCalibrationMetrics(;
                device_id="rocm:1",
                host_to_device_gb_per_s=24.0,
                device_to_host_gb_per_s=24.0,
                kernel_launch_overhead_us=15.0,
                dense_fp64_gflops=1200.0,
                sparse_fp64_gflops=400.0,
                measured_crossover_nodes=64,
                measured_crossover_batch=128,
                calibrated_workloads=Symbol[:sparse_admittance_batch_float64],
            ),
        ],
    )
    # 4a. Without calibration, automatic stays conservatively on CPU
    uncal_dec = performance.select_compute_execution(auto_req, fp64_wl, multi_snap)
    @test uncal_dec.selected_device_ids == ["cpu:0"]
    @test !uncal_dec.used_calibration_profile

    # 4b. With a stale (mismatched fingerprint) profile, automatic stays on CPU
    stale_multi_cal = performance.HardwareCalibrationProfile(;
        environment_fingerprint_sha256="f"^64,
        device_metrics=multi_cal_single_only.device_metrics,
    )
    stale_dec = performance.select_compute_execution(auto_req, fp64_wl, multi_snap; calibration=stale_multi_cal)
    @test stale_dec.selected_device_ids == ["cpu:0"]
    @test !stale_dec.used_calibration_profile

    # 4c. Precision mismatch (:complex_float64 requested with :float64-only calibration) stays on CPU
    cplx_wl = performance.ComputeWorkloadProfile(;
        domain=:harmonic_sweep,
        node_count=128,
        batch_count=512,
        resident_step_count=50,
        matrix_value_type=:complex_float64,
        matrix_structure=:sparse,
        fixed_topology=true,
        requires_fp64=true,
    )
    prec_dec = performance.select_compute_execution(auto_req, cplx_wl, multi_snap; calibration=multi_cal_single_only)
    @test prec_dec.selected_device_ids == ["cpu:0"]

    # 4d. Fast single GPU paired with an UNMEASURED second GPU restricts selection to the measured GPU only
    one_measured_cal = performance.HardwareCalibrationProfile(;
        environment_fingerprint_sha256=multi_snap.environment_fingerprint_sha256,
        device_metrics=multi_cal_single_only.device_metrics[1:2],
    )
    one_measured_dec = performance.select_compute_execution(auto_req, fp64_wl, multi_snap; calibration=one_measured_cal)
    @test one_measured_dec.selected_mode === performance.GPUResidentExecution
    @test one_measured_dec.selected_device_ids == ["rocm:0"]

    # 4e. Fast single GPU paired with a SLOW second GPU restricts selection to the winning GPU only
    # even if a multi-device entry mentions both devices
    slow_second_cal = performance.HardwareCalibrationProfile(;
        environment_fingerprint_sha256=multi_snap.environment_fingerprint_sha256,
        device_metrics=[
            multi_cal_single_only.device_metrics[1],
            multi_cal_single_only.device_metrics[2],
            performance.DeviceCalibrationMetrics(;
                device_id="rocm:1",
                host_to_device_gb_per_s=4.0,
                device_to_host_gb_per_s=4.0,
                kernel_launch_overhead_us=200.0,
                dense_fp64_gflops=10.0,
                sparse_fp64_gflops=5.0,
                calibrated_workloads=Symbol[:sparse_admittance_batch_float64],
            ),
        ],
        multi_device_metrics=[
            performance.MultiDeviceCalibrationMetrics(;
                device_ids=["rocm:0", "rocm:1"],
                calibrated_workloads=Symbol[:sparse_admittance_batch_float64],
                coordination_overhead_ms=0.2,
                measured_end_to_end_speedup_vs_best_single=1.4,
            ),
        ],
    )
    slow_second_dec = performance.select_compute_execution(auto_req, fp64_wl, multi_snap; calibration=slow_second_cal)
    @test slow_second_dec.selected_mode === performance.GPUResidentExecution
    @test slow_second_dec.selected_device_ids == ["rocm:0"]

    # 4f. Two individually fast GPUs WITHOUT multi-device combination evidence restrict to single best GPU
    no_combo_dec = performance.select_compute_execution(auto_req, fp64_wl, multi_snap; calibration=multi_cal_single_only)
    @test no_combo_dec.selected_mode === performance.GPUResidentExecution
    @test no_combo_dec.selected_device_ids == ["rocm:0"]

    # 4g. With valid single-device AND multi-device end-to-end calibration (including coordination),
    # automatic selects MultiGPUExecution across the exact calibrated device set
    multi_cal = performance.HardwareCalibrationProfile(;
        environment_fingerprint_sha256=multi_snap.environment_fingerprint_sha256,
        device_metrics=multi_cal_single_only.device_metrics,
        multi_device_metrics=[
            performance.MultiDeviceCalibrationMetrics(;
                device_ids=["rocm:0", "rocm:1"],
                calibrated_workloads=Symbol[:sparse_admittance_batch_float64],
                coordination_overhead_ms=0.25,
                measured_end_to_end_speedup_vs_best_single=1.75,
            ),
        ],
    )
    cal_dec = performance.select_compute_execution(auto_req, fp64_wl, multi_snap; calibration=multi_cal)
    @test cal_dec.selected_mode === performance.MultiGPUExecution
    @test cal_dec.selected_device_ids == ["rocm:0", "rocm:1"]
    @test cal_dec.used_calibration_profile

    # Multi-device calibration persists cleanly across TOML round-trip
    mktempdir() do dir
        p = joinpath(dir, "multi_cal.toml")
        performance.save_hardware_calibration_profile(p, multi_cal)
        reloaded = performance.load_hardware_calibration_profile(p, multi_snap)
        @test reloaded !== nothing
        @test length(reloaded.multi_device_metrics) == 1
        @test reloaded.multi_device_metrics[1].device_ids == ["rocm:0", "rocm:1"]
    end

    # 4g-neg. Post-construction mutation introducing duplicate device IDs invalidates the profile
    # at consumption time and falls back deterministically to CPU (allunique preserved).
    mutated_cal = deepcopy(multi_cal)
    mutated_cal.multi_device_metrics[1].device_ids[2] = "rocm:0"
    @test !performance.calibration_profile_valid(mutated_cal, multi_snap)
    bad_dec = performance.select_compute_execution(auto_req, fp64_wl, multi_snap; calibration=mutated_cal)
    @test allunique(bad_dec.selected_device_ids)
    @test !bad_dec.used_calibration_profile
    @test bad_dec.selected_device_ids == ["cpu:0"]
    # Positive control remains intact on unmutated multi_cal
    pos_dec = performance.select_compute_execution(auto_req, fp64_wl, multi_snap; calibration=multi_cal)
    @test pos_dec.selected_mode === performance.MultiGPUExecution
    @test pos_dec.selected_device_ids == ["rocm:0", "rocm:1"]
    @test pos_dec.used_calibration_profile

    # 4h. Explicit device request remains preserved subject to eligibility checks even without calibration
    explicit_gpu_req = performance.ComputeExecutionRequest(
        performance.ExplicitDeviceExecution;
        selected_device_id="rocm:1",
        job_count=512,
        allow_pre_execution_cpu_fallback=false,
    )
    explicit_dec = performance.select_compute_execution(explicit_gpu_req, fp64_wl, multi_snap)
    @test explicit_dec isa performance.ComputeExecutionDecision
    @test explicit_dec.selected_device_ids == ["rocm:1"]

    # Under extreme switching-event sync pressure on a tiny batch, calibrated e2e stays on CPU
    tiny_switching_wl = performance.ComputeWorkloadProfile(;
        domain=:emt_converter,
        node_count=16,
        batch_count=8,
        resident_step_count=100,
        switching_event_density=0.9,
        fixed_topology=true,
    )
    tiny_dec = performance.select_compute_execution(auto_req, tiny_switching_wl, multi_snap; calibration=multi_cal)
    @test tiny_dec.selected_device_ids == ["cpu:0"]
end

struct _LegacyFiveModeBackend <: AIMORA.AbstractAIMORASolverBackend end

function AIMORA.PerformanceExecution.performance_capabilities(::_LegacyFiveModeBackend)
    performance = AIMORA.PerformanceExecution
    return [
        performance.PerformanceCapability(performance.SerialCPUExecution, true, true, 1, :legacy_five_mode, "serial"),
        performance.PerformanceCapability(performance.SparseCPUExecution, true, true, 1, :legacy_five_mode, "sparse"),
        performance.PerformanceCapability(performance.ThreadedBatchExecution, false, true, 0, :legacy_five_mode, "single thread"),
        performance.PerformanceCapability(performance.DistributedBatchExecution, false, true, 0, :legacy_five_mode, "no workers"),
        performance.PerformanceCapability(performance.NativeCUDABatchExecution, false, true, 0, :legacy_five_mode, "no cuda", 256),
    ]
end

function AIMORA.PerformanceExecution.prepare_performance_execution(
    backend::_LegacyFiveModeBackend,
    request::AIMORA.PerformanceExecution.PerformanceExecutionRequest,
)
    performance = AIMORA.PerformanceExecution
    caps = performance.performance_capabilities(backend)
    cap = only(filter(row -> row.mode == request.mode, caps))
    return performance.PerformancePreparation(request, cap.mode, :legacy_five_mode, nothing)
end

@testset "legacy five-mode backend compatibility in prepare_performance_execution" begin
    performance = AIMORA.PerformanceExecution
    legacy_backend = _LegacyFiveModeBackend()
    auto_req = performance.PerformanceExecutionRequest(performance.AutomaticExecution; job_count=4, worker_count=1)
    auto_prep = performance._prepare_performance_execution_for_backend(legacy_backend, auto_req)
    @test auto_prep isa performance.PerformancePreparation
    @test auto_prep.selected_mode === performance.SparseCPUExecution
    @test auto_prep.backend === :legacy_five_mode

    gpu_req = performance.PerformanceExecutionRequest(
        performance.GPUResidentExecution;
        job_count=256,
        worker_count=1,
        allow_pre_execution_cpu_fallback=false,
    )
    gpu_unavail = performance._prepare_performance_execution_for_backend(legacy_backend, gpu_req)
    @test gpu_unavail isa performance.PerformanceUnavailableResult
    @test gpu_unavail.code === :performance_mode_unavailable

    gpu_fb_req = performance.PerformanceExecutionRequest(
        performance.GPUResidentExecution;
        job_count=256,
        worker_count=1,
        allow_pre_execution_cpu_fallback=true,
    )
    gpu_fb_prep = performance._prepare_performance_execution_for_backend(legacy_backend, gpu_fb_req)
    @test gpu_fb_prep isa performance.PerformancePreparation
    @test gpu_fb_prep.selected_mode === performance.SparseCPUExecution
    @test gpu_fb_prep.fallback_reason !== nothing

    sparse_req = performance.PerformanceExecutionRequest(performance.SparseCPUExecution; job_count=4, worker_count=1)
    sparse_prep = performance._prepare_performance_execution_for_backend(legacy_backend, sparse_req)
    @test sparse_prep isa performance.PerformancePreparation
    @test sparse_prep.selected_mode === performance.SparseCPUExecution
end

@testset "real-time target, channel, timing, and refusal contracts" begin
    realtime = AIMORA.RealtimeLoop
    input_channel = realtime.RealtimeChannel(
        :measured_voltage,
        :input,
        "V",
        2.0,
        -1.0,
        -10.0,
        10.0,
        0.0,
    )
    output_channel = realtime.RealtimeChannel(
        :control_command,
        :output,
        "1",
        0.5,
        0.0,
        -2.0,
        2.0,
        0.0,
    )
    @test realtime.physical_channel_value(input_channel, 3.0) == 5.0
    @test realtime.raw_channel_value(input_channel, 5.0) == 3.0
    @test_throws DomainError realtime.physical_channel_value(input_channel, 11.0)
    @test_throws ArgumentError realtime.RealtimeChannel(
        :invalid_scale,
        :input,
        "V",
        0.0,
        0.0,
        -1.0,
        1.0,
        0.0,
    )

    software_target = realtime.RealtimeTarget(
        :linux_software_loop,
        realtime.NativeLinuxSoftwareTarget;
        period_ns=20_000,
        step_count=2_500,
        overrun_policy=realtime.MeasureOnlyOverrun,
    )
    preparation = realtime.prepare_realtime_target(
        software_target,
        [input_channel, output_channel],
    )
    if Sys.islinux()
        @test preparation isa realtime.RealtimePreparation
        @test preparation.profile == :linux_in_process_soft
        @test !preparation.hard_realtime
        @test !preparation.physical_hardware
    else
        @test preparation isa realtime.RealtimeUnavailableResult
        @test preparation.code == :unsupported_operating_system
    end
    @test_throws ArgumentError realtime.prepare_realtime_target(
        software_target,
        [input_channel, input_channel],
    )

    hard_target = realtime.RealtimeTarget(
        :requested_hard_target,
        realtime.NativeLinuxSoftwareTarget;
        period_ns=100_000,
        step_count=10,
        require_hard_realtime=true,
        scheduler_policy=:fifo,
        scheduler_priority=50,
        lock_memory=true,
    )
    hard_unavailable = realtime.prepare_realtime_target(hard_target, [output_channel])
    @test hard_unavailable isa realtime.RealtimeUnavailableResult
    @test hard_unavailable.code == :hard_realtime_unavailable
    facility_target = realtime.RealtimeTarget(
        :requested_unverified_facilities,
        realtime.NativeLinuxSoftwareTarget;
        period_ns=100_000,
        step_count=10,
        scheduler_policy=:fifo,
        scheduler_priority=20,
        cpu_index=1,
        lock_memory=true,
    )
    facility_unavailable = realtime.prepare_realtime_target(
        facility_target,
        [output_channel],
    )
    @test facility_unavailable isa realtime.RealtimeUnavailableResult
    @test facility_unavailable.code == :os_facility_unavailable

    physical_target = realtime.RealtimeTarget(
        :physical_controller_hil,
        realtime.PhysicalHILTarget;
        period_ns=50_000,
        step_count=100,
    )
    physical_unavailable = realtime.prepare_realtime_target(
        physical_target,
        [output_channel],
    )
    @test physical_unavailable isa realtime.RealtimeUnavailableResult
    @test physical_unavailable.code == :physical_hil_unavailable
    @test_throws ArgumentError realtime.RealtimeTarget(
        :unsafe_physical_measurement,
        realtime.PhysicalHILTarget;
        period_ns=50_000,
        step_count=100,
        overrun_policy=realtime.MeasureOnlyOverrun,
    )

    @test realtime.realtime_release_ns(1_000, 1_000, 3) == 4_000
    if Sys.islinux()
        clock_start = realtime.monotonic_time_ns()
        clock_target = clock_start + 1_000_000
        clock_wake = realtime.wait_until_monotonic_ns(clock_target)
        @test clock_wake >= clock_target
    end
    timing_samples = [
        realtime.realtime_timing_sample(0, 1_000, 1_000, 1_500, 1_000),
        realtime.realtime_timing_sample(1, 2_000, 2_100, 2_900, 1_000),
        realtime.realtime_timing_sample(2, 3_000, 3_200, 4_300, 1_000),
    ]
    @test getfield.(timing_samples, :response_ns) == [500, 900, 1_300]
    @test getfield.(timing_samples, :slack_ns) == [500, 100, -300]
    @test getfield.(timing_samples, :overrun) == [false, false, true]
    timing_summary = realtime.summarize_realtime_timing(timing_samples)
    @test timing_summary.samples == 3
    @test timing_summary.maximum_response_ns == 1_300
    @test timing_summary.maximum_jitter_ns == 200
    @test timing_summary.overruns == 1
    @test_throws ArgumentError realtime.realtime_timing_sample(
        0,
        1_000,
        999,
        1_500,
        1_000,
    )

    safety = realtime.RealtimeSafetyState([input_channel, output_channel])
    @test !safety.latched
    @test safety.safe_output_values == [0.0]
    @test realtime.latch_realtime_safe_shutdown!(safety, :deadline_overrun) === safety
    @test safety.latched
    @test safety.failure_code == :deadline_overrun

    if Sys.islinux()
        controller! = function (
            destination_inputs,
            source_outputs,
            _controller_state,
            _logical_step,
            _logical_time_ns,
        )
            destination_inputs[1] = 1.0 - 0.1 * source_outputs[1]
            return nothing
        end
        model_step! = function (
            state,
            inputs,
            outputs,
            _logical_step,
            _logical_time_s,
            step_s,
        )
            state[1] += inputs[1] * step_s
            outputs[1] = state[1]
            return nothing
        end
        capture_state! = (checkpoint, state) -> copyto!(checkpoint, state)
        restore_state! = (state, checkpoint) -> copyto!(state, checkpoint)
        paced_target = realtime.RealtimeTarget(
            :paced_in_process,
            realtime.NativeLinuxSoftwareTarget;
            period_ns=10_000_000,
            step_count=5,
            overrun_policy=realtime.FailSafeOnOverrun,
        )
        paced_preparation = realtime.prepare_realtime_target(
            paced_target,
            [input_channel, output_channel],
        )
        paced_interface = realtime.InProcessControllerInterface(
            controller!,
            nothing,
            paced_preparation.channels,
        )
        paced_state = [0.0]
        paced_result = realtime.run_paced_realtime!(
            model_step!,
            paced_state,
            paced_interface,
            paced_preparation;
            checkpoint=[0.0],
            capture_state!,
            restore_state!,
            input_values=[1.0],
            output_values=[0.0],
        )
        @test paced_result.failure === nothing
        @test paced_result.accepted_steps == 5
        @test length(paced_result.timing_samples) == 5
        @test paced_result.timing_summary.overruns == 0
        @test paced_interface.sequence == 5
        @test paced_result.metadata.interface_kind == :in_process
        @test paced_result.metadata.clock == :CLOCK_MONOTONIC
        @test occursin(r"^[0-9a-f]{64}$", paced_result.metadata.configuration_sha256)
        @test !paced_result.metadata.hard_realtime
        @test !paced_result.metadata.physical_hardware

        udp_target = realtime.RealtimeTarget(
            :paced_local_udp,
            realtime.LocalUDPControllerTarget;
            period_ns=10_000_000,
            step_count=5,
            overrun_policy=realtime.FailSafeOnOverrun,
        )
        udp_unbound = realtime.prepare_realtime_target(
            udp_target,
            [input_channel, output_channel],
        )
        @test udp_unbound isa realtime.RealtimeUnavailableResult
        @test udp_unbound.code == :local_udp_interface_not_bound
        udp_controller! = function (
            destination_inputs,
            source_outputs,
            controller_state,
            _logical_step,
            _logical_time_ns,
        )
            destination_inputs[1] = 1.0 - 0.1 * source_outputs[1]
            return controller_state + 1
        end
        udp_interface = realtime.open_local_udp_controller(
            udp_controller!,
            0,
            [input_channel, output_channel],
        )
        udp_preparation = realtime.prepare_realtime_target(
            udp_target,
            [input_channel, output_channel],
            udp_interface,
        )
        @test udp_preparation isa realtime.RealtimePreparation
        @test udp_preparation.profile == :linux_local_udp_soft
        udp_state = [0.0]
        udp_result = realtime.run_paced_realtime!(
            model_step!,
            udp_state,
            udp_interface,
            udp_preparation;
            checkpoint=[0.0],
            capture_state!,
            restore_state!,
            input_values=[1.0],
            output_values=[0.0],
        )
        @test udp_result.failure === nothing
        @test udp_result.accepted_steps == 5
        @test udp_result.timing_summary.overruns == 0
        @test udp_interface.sequence == 5
        @test udp_interface.controller_state == 5
        @test realtime.close_realtime_interface!(udp_interface) === udp_interface
        @test udp_interface.closed

        slow_model_step! = function (
            state,
            inputs,
            outputs,
            logical_step,
            logical_time_s,
            step_s,
        )
            model_step!(state, inputs, outputs, logical_step, logical_time_s, step_s)
            realtime.wait_until_monotonic_ns(realtime.monotonic_time_ns() + 2_000_000)
            return nothing
        end
        overrun_target = realtime.RealtimeTarget(
            :fail_safe_overrun,
            realtime.NativeLinuxSoftwareTarget;
            period_ns=1_000_000,
            step_count=2,
        )
        overrun_preparation = realtime.prepare_realtime_target(
            overrun_target,
            [input_channel, output_channel],
        )
        overrun_interface = realtime.InProcessControllerInterface(
            controller!,
            nothing,
            overrun_preparation.channels,
        )
        overrun_state = [0.0]
        overrun_output = [0.0]
        overrun_result = realtime.run_paced_realtime!(
            slow_model_step!,
            overrun_state,
            overrun_interface,
            overrun_preparation;
            checkpoint=[0.0],
            capture_state!,
            restore_state!,
            input_values=[1.0],
            output_values=overrun_output,
        )
        @test overrun_result.failure.code == :deadline_overrun
        @test overrun_result.accepted_steps == 0
        @test overrun_interface.sequence == 0
        @test overrun_result.final_input_values == [1.0]
        @test overrun_state == [0.0]
        @test overrun_result.safety.latched
        @test overrun_interface.output_values == [0.0]
        @test overrun_result.final_output_values == overrun_output == overrun_interface.output_values

        multi_channels = [input_channel,
            realtime.RealtimeChannel(:first_output, :output, "1", 1.0, 0.0, -10.0, 10.0, -2.0),
            realtime.RealtimeChannel(:second_output, :output, "1", 1.0, 0.0, -10.0, 10.0, 1.25),
        ]
        failure_target = realtime.RealtimeTarget(
            :multichannel_rejected_step, realtime.NativeLinuxSoftwareTarget;
            period_ns=10_000_000, step_count=3, overrun_policy=realtime.MeasureOnlyOverrun,
        )
        failure_preparation = realtime.prepare_realtime_target(failure_target, multi_channels)
        failure_interface = realtime.InProcessControllerInterface(
            controller!, nothing, failure_preparation.channels,
        )
        function multichannel_step!(state, inputs, outputs, step, time_s, step_s)
            model_step!(state, inputs, outputs, step, time_s, step_s)
            step == 1 && (inputs[1] = -4.0)
            outputs[2] = step == 1 ? NaN : -state[1]
            return nothing
        end
        failure_state = [0.0]
        failure_output = [0.0, 0.0]
        failure_result = realtime.run_paced_realtime!(
            multichannel_step!, failure_state, failure_interface, failure_preparation;
            checkpoint=[0.0], capture_state!, restore_state!,
            input_values=[1.0], output_values=failure_output,
        )
        @test failure_result.failure.code == :execution_failure
        @test failure_result.failure.logical_step == 1
        @test failure_result.accepted_steps == failure_interface.sequence == 1
        @test failure_state == [0.01]
        @test failure_result.final_input_values == failure_interface.input_values == [1.0 - 0.1 * 0.01]
        @test_throws ArgumentError realtime.prepare_realtime_target(
            failure_target, reverse(multi_channels), failure_interface,
        )
        @test failure_result.safety.latched
        @test !failure_interface.prepared
        @test failure_result.safety.safe_output_values == [-2.0, 1.25]
        @test failure_result.final_output_values == failure_output == failure_interface.output_values ==
            [-2.0, 1.25]
    else
        udp_target = realtime.RealtimeTarget(
            :paced_local_udp,
            realtime.LocalUDPControllerTarget;
            period_ns=10_000_000,
            step_count=5,
            overrun_policy=realtime.FailSafeOnOverrun,
        )
        udp_result = realtime.prepare_realtime_target(udp_target, [input_channel, output_channel])
        @test udp_result isa realtime.RealtimeUnavailableResult
        @test udp_result.code == :unsupported_operating_system
    end
end
