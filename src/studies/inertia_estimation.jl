module InertiaEstimationStudy

using SHA
using Statistics
using ..AIMORA: AbstractAIMORASolverBackend,
                SolverUnavailableResult,
                active_solver_backend,
                solver_available

export INERTIA_ESTIMATION_CONTRACT_VERSION,
       PMUStream,
       BESSAttributionModel,
       RegionalBalanceStreams,
       InertiaEstimationSettings,
       InertiaEstimationCase,
       FrequencyEventMetrics,
       ARMAXModelSummary,
       ProbingSpectrumSummary,
       InertiaEstimationResult,
       HeldOutPredictionResult,
       validate_inertia_case,
       case_signature,
       result_digest,
       intact,
       current_result,
       compute_coi_frequency,
       reconstruct_bess_power,
       run_inertia_estimation,
       validate_heldout_event

const INERTIA_ESTIMATION_CONTRACT_VERSION = v"0.1.0"

const SUPPORTED_METHODS = (
    :disturbance_swing,
    :quadratic_fit,
    :armax,
    :active_probing,
)

const SUPPORTED_REGIMES = (
    :disturbance,
    :ambient,
    :probing,
)

const SUPPORTED_BESS_MODES = (
    :measured,
    :reconstructed,
    :omitted,
)

const SUPPORTED_SOURCE_KINDS = (
    :external_pmu,
    :simulated_pmu,
)

struct PMUStream
    id::String
    bus_id::String
    weight::Float64
    source_kind::Symbol
    time_s::Vector{Float64}
    frequency_hz::Vector{Float64}
    p_mw::Vector{Float64}
    quality_mask::Vector{Bool}
end

function PMUStream(;
    id::AbstractString,
    bus_id::AbstractString = String(id),
    weight::Real = 1.0,
    source_kind::Symbol = :external_pmu,
    time_s::AbstractVector{<:Real},
    frequency_hz::AbstractVector{<:Real},
    p_mw::AbstractVector{<:Real} = Float64[],
    quality_mask::AbstractVector{Bool} = fill(true, length(time_s)),
)
    return PMUStream(
        String(id),
        String(bus_id),
        Float64(weight),
        source_kind,
        Float64.(collect(time_s)),
        Float64.(collect(frequency_hz)),
        Float64.(collect(p_mw)),
        Bool.(collect(quality_mask)),
    )
end

struct BESSAttributionModel
    id::String
    rated_mw::Float64
    energy_mwh::Float64
    deadband_hz::Float64
    step_mw::Float64
    step_trigger_hz::Float64
    droop_mw_per_hz::Float64
    virtual_inertia_mws_per_hz::Float64
    time_constant_s::Float64
end

function BESSAttributionModel(;
    id::AbstractString,
    rated_mw::Real,
    energy_mwh::Real = Float64(rated_mw),
    deadband_hz::Real = 0.015,
    step_mw::Real = 0.0,
    step_trigger_hz::Real = 0.05,
    droop_mw_per_hz::Real = 0.0,
    virtual_inertia_mws_per_hz::Real = 0.0,
    time_constant_s::Real = 0.05,
)
    return BESSAttributionModel(
        String(id),
        Float64(rated_mw),
        Float64(energy_mwh),
        Float64(deadband_hz),
        Float64(step_mw),
        Float64(step_trigger_hz),
        Float64(droop_mw_per_hz),
        Float64(virtual_inertia_mws_per_hz),
        Float64(time_constant_s),
    )
end

struct RegionalBalanceStreams
    time_s::Vector{Float64}
    p_disturbance_mw::Vector{Float64}
    p_bess_measured_mw::Vector{Float64}
    p_probe_mw::Vector{Float64}
end

function RegionalBalanceStreams(;
    time_s::AbstractVector{<:Real},
    p_disturbance_mw::AbstractVector{<:Real},
    p_bess_measured_mw::AbstractVector{<:Real} = Float64[],
    p_probe_mw::AbstractVector{<:Real} = Float64[],
)
    return RegionalBalanceStreams(
        Float64.(collect(time_s)),
        Float64.(collect(p_disturbance_mw)),
        Float64.(collect(p_bess_measured_mw)),
        Float64.(collect(p_probe_mw)),
    )
end

struct InertiaEstimationSettings
    method::Symbol
    regime::Symbol
    bess_attribution::Symbol
    event_time_s::Union{Nothing,Float64}
    pre_event_window_s::Float64
    estimation_window_s::Float64
    window_offset_s::Float64
    rocof_window_s::Float64
    armax_na::Int
    armax_nb::Int
    armax_nc::Int
    armax_max_iter::Int
    armax_ridge::Float64
    probing_frequencies_hz::Vector{Float64}
    probing_f_min_hz::Float64
    probing_f_max_hz::Float64
    min_coherence::Float64
    welch_segments::Int
    estimate_damping::Bool
    damping_assumed_pu::Float64
    min_snr_db::Float64
end

function InertiaEstimationSettings(;
    method::Symbol = :disturbance_swing,
    regime::Symbol = (method === :active_probing ? :probing : :disturbance),
    bess_attribution::Symbol = :measured,
    event_time_s::Union{Nothing,Real} = nothing,
    pre_event_window_s::Real = 1.0,
    estimation_window_s::Real = 1.5,
    window_offset_s::Real = 0.04,
    rocof_window_s::Real = 0.2,
    armax_na::Integer = 2,
    armax_nb::Integer = 2,
    armax_nc::Integer = 1,
    armax_max_iter::Integer = 25,
    armax_ridge::Real = 1.0e-10,
    probing_frequencies_hz::AbstractVector{<:Real} = Float64[],
    probing_f_min_hz::Real = 0.05,
    probing_f_max_hz::Real = 1.5,
    min_coherence::Real = 0.7,
    welch_segments::Integer = 4,
    estimate_damping::Bool = true,
    damping_assumed_pu::Real = 0.0,
    min_snr_db::Real = 6.0,
)
    return InertiaEstimationSettings(
        method,
        regime,
        bess_attribution,
        event_time_s === nothing ? nothing : Float64(event_time_s),
        Float64(pre_event_window_s),
        Float64(estimation_window_s),
        Float64(window_offset_s),
        Float64(rocof_window_s),
        Int(armax_na),
        Int(armax_nb),
        Int(armax_nc),
        Int(armax_max_iter),
        Float64(armax_ridge),
        Float64.(collect(probing_frequencies_hz)),
        Float64(probing_f_min_hz),
        Float64(probing_f_max_hz),
        Float64(min_coherence),
        Int(welch_segments),
        Bool(estimate_damping),
        Float64(damping_assumed_pu),
        Float64(min_snr_db),
    )
end

struct InertiaEstimationCase
    revision::String
    region_id::String
    nominal_frequency_hz::Float64
    base_mva::Float64
    pmu_streams::Vector{PMUStream}
    balance::RegionalBalanceStreams
    bess_models::Vector{BESSAttributionModel}
    settings::InertiaEstimationSettings
end

function InertiaEstimationCase(;
    revision::AbstractString,
    region_id::AbstractString = "region-1",
    nominal_frequency_hz::Real = 60.0,
    base_mva::Real = 1000.0,
    pmu_streams::AbstractVector{PMUStream},
    balance::RegionalBalanceStreams,
    bess_models::AbstractVector{BESSAttributionModel} = BESSAttributionModel[],
    settings::InertiaEstimationSettings = InertiaEstimationSettings(),
)
    return InertiaEstimationCase(
        String(revision),
        String(region_id),
        Float64(nominal_frequency_hz),
        Float64(base_mva),
        collect(PMUStream, pmu_streams),
        balance,
        collect(BESSAttributionModel, bess_models),
        settings,
    )
end

struct FrequencyEventMetrics
    f_pre_hz::Float64
    event_time_s::Float64
    nadir_hz::Float64
    nadir_time_s::Float64
    zenith_hz::Float64
    zenith_time_s::Float64
    f_settling_hz::Float64
    max_abs_rocof_hz_s::Float64
    initial_rocof_hz_s::Float64
    rocof_window_s::Float64
    peak_delta_p_mw::Float64
end

struct ARMAXModelSummary
    a_coeffs::Vector{Float64}
    b_coeffs::Vector{Float64}
    c_coeffs::Vector{Float64}
    dt_s::Float64
    innovation_std_hz::Float64
    lag1_autocorr::Float64
    iterations::Int
    converged::Bool
end

struct ProbingSpectrumSummary
    frequencies_hz::Vector{Float64}
    coherence::Vector{Float64}
    admittance_real_pu::Vector{Float64}
    admittance_imag_pu::Vector{Float64}
    accepted_bin_count::Int
    mean_coherence::Float64
end

struct InertiaEstimationResult
    case_revision::String
    input_signature::String
    output_digest::String
    method::Symbol
    regime::Symbol
    bess_attribution::Symbol
    inertia_kind::Symbol
    nominal_frequency_hz::Float64
    base_mva::Float64
    dt_s::Float64
    h_est_s::Float64
    kinetic_energy_mws::Float64
    h_se_s::Float64
    ci95_low_s::Float64
    ci95_high_s::Float64
    damping_est_pu::Float64
    damping_se_pu::Float64
    bess_peak_mw::Float64
    bess_energy_mws::Float64
    r_squared::Float64
    snr_db::Float64
    validity_status::Symbol
    validity_reasons::Vector{String}
    metrics::FrequencyEventMetrics
    armax::Union{Nothing,ARMAXModelSummary}
    probing::Union{Nothing,ProbingSpectrumSummary}
    coi_time_s::Vector{Float64}
    coi_frequency_hz::Vector{Float64}
    coi_rocof_hz_s::Vector{Float64}
    net_balance_mw::Vector{Float64}
    bess_used_mw::Vector{Float64}
end

struct HeldOutPredictionResult
    training_signature::String
    heldout_signature::String
    method::Symbol
    time_s::Vector{Float64}
    measured_frequency_hz::Vector{Float64}
    predicted_frequency_hz::Vector{Float64}
    rmse_mhz::Float64
    max_abs_err_mhz::Float64
    nadir_err_mhz::Float64
    nadir_time_err_ms::Float64
    rocof_err_mhz_s::Float64
    r_squared::Float64
end

function _update_f64!(ctx, x::Float64)
    bits = reinterpret(UInt64, iszero(x) ? 0.0 : x)
    buf = Vector{UInt8}(undef, 8)
    @inbounds for i in 1:8
        buf[i] = UInt8((bits >> (8 * (i - 1))) & 0xff)
    end
    SHA.update!(ctx, buf)
    return nothing
end

function _update_str!(ctx, s::AbstractString)
    bytes = Vector{UInt8}(codeunits(String(s)))
    len_bytes = reinterpret(UInt8, [UInt64(length(bytes))])
    SHA.update!(ctx, collect(len_bytes))
    SHA.update!(ctx, bytes)
    return nothing
end

function _update_vec!(ctx, v::Vector{Float64})
    len_bytes = reinterpret(UInt8, [UInt64(length(v))])
    SHA.update!(ctx, collect(len_bytes))
    for x in v
        _update_f64!(ctx, x)
    end
    return nothing
end

function case_signature(c::InertiaEstimationCase)
    ctx = SHA.SHA2_256_CTX()
    _update_str!(ctx, "aimora-inertia-estimation-case-v1")
    _update_str!(ctx, c.revision)
    _update_str!(ctx, c.region_id)
    _update_f64!(ctx, c.nominal_frequency_hz)
    _update_f64!(ctx, c.base_mva)
    for s in c.pmu_streams
        _update_str!(ctx, s.id)
        _update_str!(ctx, s.bus_id)
        _update_f64!(ctx, s.weight)
        _update_str!(ctx, String(s.source_kind))
        _update_vec!(ctx, s.time_s)
        _update_vec!(ctx, s.frequency_hz)
        _update_vec!(ctx, s.p_mw)
        _update_str!(ctx, join(Int.(s.quality_mask)))
    end
    _update_vec!(ctx, c.balance.time_s)
    _update_vec!(ctx, c.balance.p_disturbance_mw)
    _update_vec!(ctx, c.balance.p_bess_measured_mw)
    _update_vec!(ctx, c.balance.p_probe_mw)
    for m in c.bess_models
        _update_str!(ctx, m.id)
        _update_f64!(ctx, m.rated_mw)
        _update_f64!(ctx, m.energy_mwh)
        _update_f64!(ctx, m.deadband_hz)
        _update_f64!(ctx, m.step_mw)
        _update_f64!(ctx, m.step_trigger_hz)
        _update_f64!(ctx, m.droop_mw_per_hz)
        _update_f64!(ctx, m.virtual_inertia_mws_per_hz)
        _update_f64!(ctx, m.time_constant_s)
    end
    st = c.settings
    _update_str!(ctx, String(st.method))
    _update_str!(ctx, String(st.regime))
    _update_str!(ctx, String(st.bess_attribution))
    _update_f64!(ctx, st.event_time_s === nothing ? -1.0e300 : st.event_time_s)
    _update_f64!(ctx, st.pre_event_window_s)
    _update_f64!(ctx, st.estimation_window_s)
    _update_f64!(ctx, st.window_offset_s)
    _update_f64!(ctx, st.rocof_window_s)
    _update_str!(ctx, "$(st.armax_na),$(st.armax_nb),$(st.armax_nc),$(st.armax_max_iter)")
    _update_f64!(ctx, st.armax_ridge)
    _update_vec!(ctx, st.probing_frequencies_hz)
    _update_f64!(ctx, st.probing_f_min_hz)
    _update_f64!(ctx, st.probing_f_max_hz)
    _update_f64!(ctx, st.min_coherence)
    _update_str!(ctx, "$(st.welch_segments),$(st.estimate_damping)")
    _update_f64!(ctx, st.damping_assumed_pu)
    _update_f64!(ctx, st.min_snr_db)
    return bytes2hex(SHA.digest!(ctx))
end

function result_digest(r::InertiaEstimationResult)
    ctx = SHA.SHA2_256_CTX()
    _update_str!(ctx, "aimora-inertia-estimation-result-v1")
    _update_str!(ctx, r.case_revision)
    _update_str!(ctx, r.input_signature)
    _update_str!(ctx, String(r.method))
    _update_str!(ctx, String(r.regime))
    _update_str!(ctx, String(r.bess_attribution))
    _update_str!(ctx, String(r.inertia_kind))
    _update_f64!(ctx, r.nominal_frequency_hz)
    _update_f64!(ctx, r.base_mva)
    _update_f64!(ctx, r.dt_s)
    _update_f64!(ctx, r.h_est_s)
    _update_f64!(ctx, r.kinetic_energy_mws)
    _update_f64!(ctx, r.h_se_s)
    _update_f64!(ctx, r.ci95_low_s)
    _update_f64!(ctx, r.ci95_high_s)
    _update_f64!(ctx, r.damping_est_pu)
    _update_f64!(ctx, r.damping_se_pu)
    _update_f64!(ctx, r.bess_peak_mw)
    _update_f64!(ctx, r.bess_energy_mws)
    _update_f64!(ctx, r.r_squared)
    _update_f64!(ctx, r.snr_db)
    _update_str!(ctx, String(r.validity_status))
    for reason in r.validity_reasons
        _update_str!(ctx, reason)
    end
    m = r.metrics
    _update_f64!(ctx, m.f_pre_hz)
    _update_f64!(ctx, m.event_time_s)
    _update_f64!(ctx, m.nadir_hz)
    _update_f64!(ctx, m.nadir_time_s)
    _update_f64!(ctx, m.zenith_hz)
    _update_f64!(ctx, m.zenith_time_s)
    _update_f64!(ctx, m.f_settling_hz)
    _update_f64!(ctx, m.max_abs_rocof_hz_s)
    _update_f64!(ctx, m.initial_rocof_hz_s)
    _update_f64!(ctx, m.rocof_window_s)
    _update_f64!(ctx, m.peak_delta_p_mw)
    _update_vec!(ctx, r.coi_time_s)
    _update_vec!(ctx, r.coi_frequency_hz)
    _update_vec!(ctx, r.coi_rocof_hz_s)
    _update_vec!(ctx, r.net_balance_mw)
    _update_vec!(ctx, r.bess_used_mw)
    return bytes2hex(SHA.digest!(ctx))
end

intact(r::InertiaEstimationResult) = r.output_digest == result_digest(r)

function current_result(c::InertiaEstimationCase, r::InertiaEstimationResult)
    return intact(r) && r.input_signature == case_signature(c)
end

function validate_inertia_case(c::InertiaEstimationCase)
    errors = String[]
    isempty(strip(c.revision)) && push!(errors, "case revision must be non-empty")
    isempty(strip(c.region_id)) && push!(errors, "region_id must be non-empty")
    if !isfinite(c.nominal_frequency_hz) || c.nominal_frequency_hz <= 0.0
        push!(errors, "nominal_frequency_hz must be finite and positive")
    end
    if !isfinite(c.base_mva) || c.base_mva <= 0.0
        push!(errors, "base_mva must be finite and positive")
    end
    if isempty(c.pmu_streams)
        push!(errors, "at least one PMUStream is required")
    end

    st = c.settings
    st.method in SUPPORTED_METHODS || push!(errors, "unsupported method: $(st.method)")
    st.regime in SUPPORTED_REGIMES || push!(errors, "unsupported regime: $(st.regime)")
    st.bess_attribution in SUPPORTED_BESS_MODES || push!(errors, "unsupported bess_attribution: $(st.bess_attribution)")

    bal = c.balance
    n_bal = length(bal.time_s)
    if n_bal < 16
        push!(errors, "RegionalBalanceStreams requires at least 16 time samples")
    end
    if length(bal.p_disturbance_mw) != n_bal
        push!(errors, "balance.p_disturbance_mw length must match balance.time_s")
    end
    if !isempty(bal.p_bess_measured_mw) && length(bal.p_bess_measured_mw) != n_bal
        push!(errors, "balance.p_bess_measured_mw length must match balance.time_s")
    end
    if !isempty(bal.p_probe_mw) && length(bal.p_probe_mw) != n_bal
        push!(errors, "balance.p_probe_mw length must match balance.time_s")
    end
    if n_bal >= 2
        dts = diff(bal.time_s)
        if any(dt -> !isfinite(dt) || dt <= 0.0, dts)
            push!(errors, "balance.time_s must be strictly increasing and finite")
        else
            dt_mean = mean(dts)
            if maximum(abs.(dts .- dt_mean)) > 1.0e-3 * dt_mean
                push!(errors, "balance.time_s must be uniformly sampled within 0.1% jitter")
            end
        end
    end
    if any(!isfinite, bal.p_disturbance_mw)
        push!(errors, "balance.p_disturbance_mw contains non-finite values")
    end
    if any(!isfinite, bal.p_bess_measured_mw)
        push!(errors, "balance.p_bess_measured_mw contains non-finite values")
    end
    if any(!isfinite, bal.p_probe_mw)
        push!(errors, "balance.p_probe_mw contains non-finite values")
    end

    seen_pmu = Set{String}()
    total_weight = 0.0
    for s in c.pmu_streams
        if isempty(strip(s.id))
            push!(errors, "PMUStream id must be non-empty")
        elseif s.id in seen_pmu
            push!(errors, "duplicate PMUStream id: $(s.id)")
        else
            push!(seen_pmu, s.id)
        end
        s.source_kind in SUPPORTED_SOURCE_KINDS || push!(errors, "unsupported source_kind for $(s.id): $(s.source_kind)")
        if !isfinite(s.weight) || s.weight <= 0.0
            push!(errors, "PMUStream $(s.id) weight must be finite and positive")
        else
            total_weight += s.weight
        end
        n_s = length(s.time_s)
        if n_s != n_bal
            push!(errors, "PMUStream $(s.id) time_s length ($n_s) must match balance.time_s ($n_bal)")
        end
        if length(s.frequency_hz) != n_s
            push!(errors, "PMUStream $(s.id) frequency_hz length must match time_s")
        end
        if length(s.quality_mask) != n_s
            push!(errors, "PMUStream $(s.id) quality_mask length must match time_s")
        end
        if !isempty(s.p_mw) && length(s.p_mw) != n_s
            push!(errors, "PMUStream $(s.id) p_mw length must match time_s")
        end
        if n_s == n_bal && n_s > 0
            if maximum(abs.(s.time_s .- bal.time_s)) > 1.0e-6
                push!(errors, "PMUStream $(s.id) timestamps are not synchronized with balance.time_s")
            end
            good_count = count(s.quality_mask)
            if good_count < max(16, Int(ceil(0.8 * n_s)))
                push!(errors, "PMUStream $(s.id) has insufficient valid samples ($(good_count)/$(n_s))")
            end
            for k in eachindex(s.frequency_hz)
                if s.quality_mask[k] && (!isfinite(s.frequency_hz[k]) || s.frequency_hz[k] <= 0.0)
                    push!(errors, "PMUStream $(s.id) has non-finite or non-positive frequency at valid index $k")
                    break
                end
            end
        end
    end
    if !isempty(c.pmu_streams) && total_weight <= 0.0
        push!(errors, "sum of PMU stream weights must be positive")
    end

    if st.bess_attribution === :reconstructed && isempty(c.bess_models)
        push!(errors, "bess_attribution=:reconstructed requires at least one BESSAttributionModel")
    end
    if st.method === :active_probing && isempty(bal.p_probe_mw)
        push!(errors, "method=:active_probing requires non-empty balance.p_probe_mw")
    end
    for m in c.bess_models
        if !isfinite(m.rated_mw) || m.rated_mw <= 0.0
            push!(errors, "BESSAttributionModel $(m.id) rated_mw must be positive")
        end
        if !isfinite(m.energy_mwh) || m.energy_mwh <= 0.0
            push!(errors, "BESSAttributionModel $(m.id) energy_mwh must be positive")
        end
        if !isfinite(m.deadband_hz) || m.deadband_hz < 0.0
            push!(errors, "BESSAttributionModel $(m.id) deadband_hz must be non-negative")
        end
        if !isfinite(m.time_constant_s) || m.time_constant_s < 0.0
            push!(errors, "BESSAttributionModel $(m.id) time_constant_s must be non-negative")
        end
    end

    if !isfinite(st.pre_event_window_s) || st.pre_event_window_s < 0.0
        push!(errors, "pre_event_window_s must be non-negative")
    end
    if !isfinite(st.estimation_window_s) || st.estimation_window_s <= 0.0
        push!(errors, "estimation_window_s must be positive")
    end
    if !isfinite(st.window_offset_s) || st.window_offset_s < 0.0
        push!(errors, "window_offset_s must be non-negative")
    end
    if !isfinite(st.rocof_window_s) || st.rocof_window_s <= 0.0
        push!(errors, "rocof_window_s must be positive")
    end
    if st.armax_na < 1 || st.armax_nb < 1 || st.armax_nc < 0 || st.armax_max_iter < 1
        push!(errors, "invalid ARMAX polynomial orders or max_iter")
    end
    if !isfinite(st.min_coherence) || st.min_coherence <= 0.0 || st.min_coherence >= 1.0
        push!(errors, "min_coherence must lie strictly in (0, 1)")
    end
    if st.welch_segments < 1
        push!(errors, "welch_segments must be >= 1")
    end
    return errors
end

function _repair_stream_series(time_s::Vector{Float64}, vals::Vector{Float64}, mask::Vector{Bool})
    n = length(vals)
    out = copy(vals)
    all(mask) && return out
    good = findall(mask)
    isempty(good) && throw(ArgumentError("PMU stream has zero valid samples"))
    first_good = good[1]
    last_good = good[end]
    for k in 1:(first_good - 1)
        out[k] = vals[first_good]
    end
    for k in (last_good + 1):n
        out[k] = vals[last_good]
    end
    for idx in 1:(length(good) - 1)
        i1 = good[idx]
        i2 = good[idx + 1]
        if i2 > i1 + 1
            t1, t2 = time_s[i1], time_s[i2]
            v1, v2 = vals[i1], vals[i2]
            for k in (i1 + 1):(i2 - 1)
                alpha = (time_s[k] - t1) / (t2 - t1)
                out[k] = (1.0 - alpha) * v1 + alpha * v2
            end
        end
    end
    return out
end

function compute_coi_frequency(streams::AbstractVector{PMUStream})
    isempty(streams) && throw(ArgumentError("compute_coi_frequency requires at least one PMUStream"))
    time_s = copy(streams[1].time_s)
    n = length(time_s)
    f_coi = zeros(Float64, n)
    w_sum = 0.0
    for s in streams
        length(s.time_s) == n || throw(ArgumentError("all PMUStreams must share the same sample count"))
        repaired = _repair_stream_series(s.time_s, s.frequency_hz, s.quality_mask)
        f_coi .+= s.weight .* repaired
        w_sum += s.weight
    end
    w_sum > 0.0 || throw(ArgumentError("total PMU weight must be positive"))
    f_coi ./= w_sum
    return (time_s, f_coi)
end

function reconstruct_bess_power(
    time_s::AbstractVector{<:Real},
    frequency_hz::AbstractVector{<:Real},
    f_ref_hz::Real,
    models::AbstractVector{BESSAttributionModel};
    causal_derivative::Bool = false,
    latch_step::Bool = true,
)
    n = length(time_s)
    length(frequency_hz) == n || throw(ArgumentError("time_s and frequency_hz must match in length"))
    isempty(models) && return zeros(Float64, n)
    t = Float64.(time_s)
    f = Float64.(frequency_hz)
    f0 = Float64(f_ref_hz)

    # Compute df/dt: centered (1-sample lookahead latency = +dt) or causal backward (0 lookahead)
    dfdt = zeros(Float64, n)
    if n >= 2
        if causal_derivative
            dfdt[1] = 0.0
            for k in 2:n
                dfdt[k] = (f[k] - f[k - 1]) / (t[k] - t[k - 1])
            end
        else
            dfdt[1] = (f[2] - f[1]) / (t[2] - t[1])
            for k in 2:(n - 1)
                dfdt[k] = (f[k + 1] - f[k - 1]) / (t[k + 1] - t[k - 1])
            end
            dfdt[n] = (f[n] - f[n - 1]) / (t[n] - t[n - 1])
        end
    end

    p_total = zeros(Float64, n)
    for m in models
        p_out = zeros(Float64, n)
        p_state = 0.0
        step_latched = 0.0
        for k in 1:n
            df = f[k] - f0
            abs_df = abs(df)
            # Deadband droop
            p_droop = if abs_df > m.deadband_hz
                -m.droop_mw_per_hz * sign(df) * (abs_df - m.deadband_hz)
            else
                0.0
            end
            # Step FFR (latched once |df| exceeds step_trigger_hz, or unlatched instantaneous)
            p_step = 0.0
            if m.step_mw != 0.0
                if latch_step
                    if abs_df >= m.step_trigger_hz && step_latched == 0.0
                        step_latched = -sign(df) * m.step_mw
                    end
                    p_step = step_latched
                else
                    p_step = abs_df >= m.step_trigger_hz ? (-sign(df) * m.step_mw) : 0.0
                end
            end
            # Derivative virtual inertia: P_vi = -K_d * df/dt
            p_vi = -m.virtual_inertia_mws_per_hz * dfdt[k]
            p_cmd = clamp(p_droop + p_step + p_vi, -m.rated_mw, m.rated_mw)
            if k == 1 || m.time_constant_s <= 0.0
                p_state = p_cmd
            else
                dt = t[k] - t[k - 1]
                # Exact trapezoidal / exponential lag update
                alpha = exp(-dt / m.time_constant_s)
                p_state = alpha * p_state + (1.0 - alpha) * p_cmd
            end
            p_out[k] = clamp(p_state, -m.rated_mw, m.rated_mw)
        end
        p_total .+= p_out
    end
    return p_total
end

function _execute_inertia_estimation(
    ::AbstractAIMORASolverBackend,
    ::InertiaEstimationCase,
)
    return SolverUnavailableResult(
        :run_inertia_estimation,
        :regional_inertia_estimation,
        :open_core,
        "Activate a solver backend supporting :regional_inertia_estimation to execute inertia estimation.",
    )
end

function _execute_heldout_validation(
    ::AbstractAIMORASolverBackend,
    ::InertiaEstimationResult,
    ::InertiaEstimationCase,
)
    return SolverUnavailableResult(
        :validate_heldout_event,
        :regional_inertia_estimation,
        :open_core,
        "Activate a solver backend supporting :regional_inertia_estimation to validate held-out events.",
    )
end

function run_inertia_estimation(c::InertiaEstimationCase)
    errors = validate_inertia_case(c)
    isempty(errors) || throw(ArgumentError(
        "invalid InertiaEstimationCase: " * join(errors, "; "),
    ))
    if !solver_available()
        return SolverUnavailableResult(
            :run_inertia_estimation,
            :regional_inertia_estimation,
            :open_core,
            "No active solver backend is loaded; call AIMORA.activate_solver! before running inertia estimation.",
        )
    end
    return _execute_inertia_estimation(active_solver_backend(), c)
end

function validate_heldout_event(
    training_result::InertiaEstimationResult,
    heldout_case::InertiaEstimationCase,
)
    intact(training_result) || throw(ArgumentError("training InertiaEstimationResult failed integrity digest check"))
    errors = validate_inertia_case(heldout_case)
    isempty(errors) || throw(ArgumentError(
        "invalid held-out InertiaEstimationCase: " * join(errors, "; "),
    ))
    if !solver_available()
        return SolverUnavailableResult(
            :validate_heldout_event,
            :regional_inertia_estimation,
            :open_core,
            "No active solver backend is loaded; call AIMORA.activate_solver! before validating held-out events.",
        )
    end
    return _execute_heldout_validation(active_solver_backend(), training_result, heldout_case)
end

end
