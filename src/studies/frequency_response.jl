module FrequencyResponseStudy

using LinearAlgebra
using SHA
using Statistics
using ..AIMORA: SolverUnavailableResult, solver_available
using ..RMSDynamics: RMSDynamicResult,
                     RMSFFRControlSpec,
                     RMSIBRSpec
using ..InertiaEstimationStudy: BESSAttributionModel,
                                InertiaEstimationCase,
                                InertiaEstimationResult,
                                InertiaEstimationSettings,
                                PMUStream,
                                RegionalBalanceStreams,
                                reconstruct_bess_power,
                                run_inertia_estimation

export FREQUENCY_RESPONSE_CONTRACT_VERSION,
       BESSSiteSpec,
       SimulatedPMU20msRecord,
       FrequencyResponseMetrics,
       CausalFrequencyPredictor,
       FrequencyPredictionResult,
       BESSAttributionComparison,
       ieee39_bess_303mw_sites,
       build_bess_ibr_specs,
       build_bess_attribution_models,
       extract_pmu_streams_20ms,
       analyze_frequency_response,
       fit_causal_frequency_predictor,
       predict_frequency_metrics,
       run_bess_attribution_on_pmu_record

const FREQUENCY_RESPONSE_CONTRACT_VERSION = v"0.1.0"

"""
Explicit BESS site allocation specification (location, MW capacity, MWh energy
rating, initial SoC, and usable SoC window).
"""
struct BESSSiteSpec
    id::String
    bus::String
    rated_mw::Float64
    energy_mwh::Float64
    soc_init::Float64
    soc_min::Float64
    soc_max::Float64
end

"""
Canonical open 7-site 303.0 MW / 606.0 MWh BESS allocation across the 60 Hz
IEEE 39-bus New England transmission system (`sum(rated_mw) == 303.0 MW`).
"""
function ieee39_bess_303mw_sites()::Vector{BESSSiteSpec}
    return BESSSiteSpec[
        BESSSiteSpec("BESS_1", "B4",  52.0, 104.0, 0.50, 0.10, 0.90),
        BESSSiteSpec("BESS_2", "B8",  48.0,  96.0, 0.50, 0.10, 0.90),
        BESSSiteSpec("BESS_3", "B15", 38.0,  76.0, 0.50, 0.10, 0.90),
        BESSSiteSpec("BESS_4", "B16", 45.0,  90.0, 0.50, 0.10, 0.90),
        BESSSiteSpec("BESS_5", "B20", 50.0, 100.0, 0.50, 0.10, 0.90),
        BESSSiteSpec("BESS_6", "B24", 35.0,  70.0, 0.50, 0.10, 0.90),
        BESSSiteSpec("BESS_7", "B27", 35.0,  70.0, 0.50, 0.10, 0.90),
    ]
end

"""
Construct matched-capacity `RMSIBRSpec` vectors for `:no_ffr`, `:aggregate_fleet`
(single fleet `:shared_coi` command allocated proportionally across sites), or
`:individual_sites` (distributed `:local_pll` sensing at each site). Preserves
identical total MW capacity, initial dispatch (0 MW), headroom, and MWh energy
across all treatments.
"""
function build_bess_ibr_specs(
    sites::AbstractVector{BESSSiteSpec};
    treatment::Symbol,             # :no_ffr, :aggregate_fleet, :individual_sites
    ffr_mode::Symbol = :combined,  # :step, :droop, :derivative, :combined
    control_mode::Symbol = :gfl,   # :gfl or :gfm
    deadband_hz::Real = 0.015,
    step_trigger_hz::Real = 0.15,
    fleet_step_mw::Real = 120.0,
    fleet_droop_mw_per_hz::Real = 600.0,
    fleet_derivative_mws_per_hz::Real = 180.0,
    df_filter_tau_s::Real = 0.05,
    response_tau_s::Real = 0.04,
    max_ramp_mw_per_s::Real = 1500.0,
)::Vector{RMSIBRSpec}
    treatment in (:no_ffr, :aggregate_fleet, :individual_sites) ||
        throw(ArgumentError("unsupported BESS treatment: $treatment"))
    tot_mw = sum(s.rated_mw for s in sites)
    tot_mw > 0.0 || throw(ArgumentError("total BESS capacity must be positive"))
    sensing = treatment === :aggregate_fleet ? :shared_coi : :local_pll
    eff_mode = treatment === :no_ffr ? :none : ffr_mode

    specs = RMSIBRSpec[]
    for s in sites
        frac = s.rated_mw / tot_mw
        ffr = RMSFFRControlSpec(
            mode = eff_mode,
            sensing = sensing,
            deadband_hz = Float64(deadband_hz),
            step_trigger_hz = Float64(step_trigger_hz),
            step_mw = Float64(fleet_step_mw) * frac,
            droop_mw_per_hz = Float64(fleet_droop_mw_per_hz) * frac,
            derivative_mws_per_hz = Float64(fleet_derivative_mws_per_hz) * frac,
            df_filter_tau_s = Float64(df_filter_tau_s),
            response_tau_s = Float64(response_tau_s),
            max_ramp_mw_per_s = Float64(max_ramp_mw_per_s) * frac,
            p_charge_max_mw = s.rated_mw,
            p_discharge_max_mw = s.rated_mw,
        )
        push!(specs, RMSIBRSpec(
            id = s.id,
            generator_id = nothing,
            bus = s.bus,
            control_mode = control_mode,
            mva_base = max(s.rated_mw * 1.1, 1.0),
            p_rated_mw = s.rated_mw,
            energy_mwh = s.energy_mwh,
            soc_init = s.soc_init,
            soc_min = s.soc_min,
            soc_max = s.soc_max,
            ffr = ffr,
        ))
    end
    return specs
end

function build_bess_attribution_models(ibrs::AbstractVector{RMSIBRSpec})::Vector{BESSAttributionModel}
    out = BESSAttributionModel[]
    for sp in ibrs
        ffr = sp.ffr
        step  = (ffr.mode === :step || ffr.mode === :combined) ? ffr.step_mw : 0.0
        droop = (ffr.mode === :droop || ffr.mode === :combined) ? ffr.droop_mw_per_hz : 0.0
        vi    = (ffr.mode === :derivative || ffr.mode === :combined) ? ffr.derivative_mws_per_hz : 0.0
        push!(out, BESSAttributionModel(
            id = sp.id,
            rated_mw = sp.p_rated_mw,
            energy_mwh = sp.energy_mwh,
            deadband_hz = ffr.deadband_hz,
            step_mw = step,
            step_trigger_hz = ffr.step_trigger_hz,
            droop_mw_per_hz = droop,
            virtual_inertia_mws_per_hz = vi,
            time_constant_s = ffr.response_tau_s,
        ))
    end
    return out
end

# ---------------------------------------------------------------------------
# Independent 20 ms Simulated PMU Extraction (decoupled from DAE steps)
# ---------------------------------------------------------------------------

struct SimulatedPMU20msRecord
    revision::String
    nominal_frequency_hz::Float64
    base_mva::Float64
    dt_pmu_s::Float64
    filter_tau_s::Float64
    event_time_s::Float64
    time_s::Vector{Float64}
    coi_frequency_hz::Vector{Float64}
    pmu_streams::Vector{PMUStream}
    balance::RegionalBalanceStreams
    p_bess_metered_mw::Vector{Float64}
    p_mech_delta_mw::Vector{Float64}
    ke_pre_mws::Float64
    ke_post_mws::Float64
    provenance::String
end

function _sample_pwl(t_src::Vector{Float64}, y_src::AbstractVector{Float64}, t_grid::Vector{Float64})::Vector{Float64}
    n_src = length(t_src)
    out = Vector{Float64}(undef, length(t_grid))
    j = 1
    @inbounds for (i, tq) in enumerate(t_grid)
        while j < n_src && t_src[j + 1] <= tq + 1.0e-12
            j += 1
        end
        # Handle duplicate event timestamps t^- / t^+: use right-limit value at exact tq
        while j < n_src && abs(t_src[j] - t_src[j + 1]) <= 1.0e-12 && t_src[j] <= tq + 1.0e-12
            j += 1
        end
        if j >= n_src || abs(t_src[j] - tq) <= 1.0e-12
            out[i] = y_src[j]
        else
            dt = t_src[j + 1] - t_src[j]
            w = dt > 0.0 ? clamp((tq - t_src[j]) / dt, 0.0, 1.0) : 0.0
            out[i] = (1.0 - w) * y_src[j] + w * y_src[j + 1]
        end
    end
    return out
end

function _causal_pmu_filter(y::Vector{Float64}, dt::Float64, tau::Float64)::Vector{Float64}
    tau <= 0.0 && return copy(y)
    out = similar(y)
    out[1] = y[1]
    alpha = 1.0 - exp(-dt / tau)
    @inbounds for k in 2:length(y)
        out[k] = out[k - 1] + alpha * (y[k] - out[k - 1])
    end
    return out
end

"""
Generate independent uniform 20 ms (`dt_pmu_s = 0.02 s`) simulated PMU streams
and regional active-power balance records from an `RMSDynamicResult`, decoupled
from adaptive DAE solver step sizes and declaring reporting filter latency and
provenance.
"""
function extract_pmu_streams_20ms(
    res::RMSDynamicResult;
    nominal_frequency_hz::Real = 60.0,
    base_mva::Real = 100.0,
    event_time_s::Real = 0.2,
    disturbance_delta_p_mw::Real = 0.0, # fallback static step when use_metered_regional_balance=false
    dt_pmu_s::Real = 0.02,
    filter_tau_s::Real = 0.02,
    use_metered_regional_balance::Bool = true,
)::SimulatedPMU20msRecord
    dt = Float64(dt_pmu_s)
    tau = Float64(filter_tau_s)
    f0 = Float64(nominal_frequency_hz)
    t0 = res.time_s[1]
    t1 = res.time_s[end]
    n_pts = floor(Int, (t1 - t0) / dt + 1.0e-9) + 1
    t_grid = Float64[t0 + (k - 1) * dt for k in 1:n_pts]

    coi_raw = _sample_pwl(res.time_s, res.coi_frequency_hz, t_grid)
    coi_filt = _causal_pmu_filter(coi_raw, dt, tau)

    # Per-generator PMU streams weighted by online generation
    n_mach = length(res.machine_ids)
    pmus = PMUStream[]
    for mi in 1:n_mach
        w_series = vec(res.machine_omega_pu[mi, :]) .* f0
        f_samp = _causal_pmu_filter(_sample_pwl(res.time_s, w_series, t_grid), dt, tau)
        w_i = max(1.0, abs(res.machine_pe_mw[mi, 1]))
        push!(pmus, PMUStream(
            id = "PMU_$(res.machine_ids[mi])",
            bus_id = res.initialization.machine_points[mi].bus,
            weight = w_i,
            source_kind = :simulated_pmu,
            time_s = t_grid,
            frequency_hz = f_samp,
        ))
    end

    # Metered net BESS power (positive = injection into grid, scheduled dispatch removed)
    p_bess_raw = _sample_pwl(res.time_s, res.total_bess_delivered_mw, t_grid)
    p_bess_filt = _causal_pmu_filter(p_bess_raw, dt, tau)

    # Exact regional active-power balance:
    # Online synchronous accelerating power P_acc_sync = sum(Pm - Pe) = P_non_bess + P_bess,
    # so P_non_bess = sum(Pm - Pe) - P_bess accounts for tripped generation, ZIP load relief,
    # network losses, and governor mechanical response while keeping BESS attribution explicit.
    p_acc_sync_src = vec(sum(res.machine_pm_mw .- res.machine_pe_mw; dims = 1))
    p_acc_sync_filt = _causal_pmu_filter(_sample_pwl(res.time_s, p_acc_sync_src, t_grid), dt, tau)
    p_dist = if use_metered_regional_balance
        p_acc_sync_filt .- p_bess_filt
    else
        Float64[t >= Float64(event_time_s) - 1.0e-9 ? Float64(disturbance_delta_p_mw) : 0.0 for t in t_grid]
    end

    # Total mechanical governor response delta relative to pre-event
    pm_tot_src = vec(sum(res.machine_pm_mw; dims = 1))
    pm_tot_samp = _sample_pwl(res.time_s, pm_tot_src, t_grid)
    p_mech_delta = pm_tot_samp .- pm_tot_samp[1]

    balance = RegionalBalanceStreams(
        time_s = t_grid,
        p_disturbance_mw = p_dist,
        p_bess_measured_mw = p_bess_filt,
    )

    ke_pre = res.online_kinetic_energy_mws[1]
    ke_post = res.online_kinetic_energy_mws[end]
    prov = "AIMORA.FrequencyResponseStudy.extract_pmu_streams_20ms(dt=$(dt)s,filter_tau=$(tau)s,src_rev=$(res.revision))"

    return SimulatedPMU20msRecord(
        res.revision,
        f0,
        Float64(base_mva),
        dt,
        tau,
        Float64(event_time_s),
        t_grid,
        coi_filt,
        pmus,
        balance,
        p_bess_filt,
        p_mech_delta,
        ke_pre,
        ke_post,
        prov,
    )
end

# ---------------------------------------------------------------------------
# Frequency Response Metrics (Nadir, Zenith, Windowed RoCoF, Site Contributions)
# ---------------------------------------------------------------------------

struct FrequencyResponseMetrics
    revision::String
    event_time_s::Float64
    rocof_window_s::Float64
    f_pre_hz::Float64
    f_nadir_hz::Float64
    t_nadir_s::Float64
    f_zenith_hz::Float64
    t_zenith_s::Float64
    peak_rocof_hz_per_s::Float64
    t_peak_rocof_s::Float64
    ke_pre_mws::Float64
    ke_post_mws::Float64
    peak_bess_requested_mw::Float64
    peak_bess_delivered_mw::Float64
    bess_energy_mwh::Float64
    site_peak_delivered_mw::Vector{Pair{String,Float64}}
end

function analyze_frequency_response(
    res::RMSDynamicResult;
    event_time_s::Real = 0.2,
    rocof_window_s::Real = 0.5,
    dt_sample_s::Real = 0.02,
)::FrequencyResponseMetrics
    dt = Float64(dt_sample_s)
    w_s = Float64(rocof_window_s)
    t_ev = Float64(event_time_s)
    t0, t1 = res.time_s[1], res.time_s[end]
    n_pts = floor(Int, (t1 - t0) / dt + 1.0e-9) + 1
    t_grid = Float64[t0 + (k - 1) * dt for k in 1:n_pts]
    f_grid = _sample_pwl(res.time_s, res.coi_frequency_hz, t_grid)

    f_pre = f_grid[1]
    post_idxs = findall(t -> t >= t_ev - 1.0e-9, t_grid)
    isempty(post_idxs) && (post_idxs = collect(1:n_pts))

    f_nadir = Inf; t_nadir = t_ev
    f_zenith = -Inf; t_zenith = t_ev
    for idx in post_idxs
        fv = f_grid[idx]
        if fv < f_nadir
            f_nadir = fv; t_nadir = t_grid[idx]
        end
        if fv > f_zenith
            f_zenith = fv; t_zenith = t_grid[idx]
        end
    end

    # Sliding-window signed RoCoF over declared window w_s
    w_steps = max(1, round(Int, w_s / dt))
    peak_rocof = 0.0
    t_peak_rocof = t_ev
    for idx in post_idxs
        idx2 = idx + w_steps
        idx2 <= n_pts || continue
        rc = (f_grid[idx2] - f_grid[idx]) / (t_grid[idx2] - t_grid[idx])
        if abs(rc) > abs(peak_rocof)
            peak_rocof = rc
            t_peak_rocof = t_grid[idx]
        end
    end

    # Requested & delivered BESS peak MW (signed by largest magnitude)
    req_tot = isempty(res.ibr_ids) ? zeros(Float64, length(res.time_s)) : vec(sum(res.ibr_p_requested_mw; dims = 1))
    del_tot = res.total_bess_delivered_mw
    peak_req = req_tot[argmax(abs.(req_tot))]
    peak_del = del_tot[argmax(abs.(del_tot))]
    site_peaks = Pair{String,Float64}[]
    for (ii, sid) in enumerate(res.ibr_ids)
        row = @view(res.ibr_p_delivered_mw[ii, :])
        push!(site_peaks, sid => row[argmax(abs.(row))])
    end

    return FrequencyResponseMetrics(
        res.revision,
        t_ev,
        w_s,
        f_pre,
        f_nadir,
        t_nadir,
        f_zenith,
        t_zenith,
        peak_rocof,
        t_peak_rocof,
        res.online_kinetic_energy_mws[1],
        res.online_kinetic_energy_mws[end],
        peak_req,
        peak_del,
        res.total_bess_energy_mwh,
        site_peaks,
    )
end

# ---------------------------------------------------------------------------
# Strictly Causal Frequency Nadir / Zenith / RoCoF Predictor (Held-Out Events)
# ---------------------------------------------------------------------------

struct CausalFrequencyPredictor
    nominal_frequency_hz::Float64
    rocof_window_s::Float64
    rocof_scale::Float64          # empirical windowed-RoCoF attenuation factor vs ideal dP*f0/(2*E)
    stiffness_mw_per_hz::Float64  # effective system stiffness |dP| / |df_ext|
    mean_dt_ext_s::Float64        # characteristic time from event onset to frequency extremum
    training_event_count::Int
end

struct FrequencyPredictionResult
    predicted_f_nadir_hz::Float64
    predicted_t_nadir_s::Float64
    predicted_f_zenith_hz::Float64
    predicted_t_zenith_s::Float64
    predicted_peak_rocof_hz_per_s::Float64
end

"""
Fit a strictly causal reduced-order frequency-response predictor from training
disturbance records `(delta_p_mw, metrics)`. Freezes all predictor parameters at
forecast time without ever accessing held-out test battery measurements or outcomes.
"""
function fit_causal_frequency_predictor(
    training_records::AbstractVector{<:NamedTuple};
    nominal_frequency_hz::Real = 60.0,
)::CausalFrequencyPredictor
    isempty(training_records) && throw(ArgumentError("at least one training disturbance is required"))
    f0 = Float64(nominal_frequency_hz)
    rocof_ratios = Float64[]
    stiffnesses = Float64[]
    dt_exts = Float64[]
    w_s = training_records[1].metrics.rocof_window_s

    for rec in training_records
        dp = Float64(rec.delta_p_mw)
        m = rec.metrics
        abs(dp) > 1.0 || continue
        ideal_rocof = (dp * f0) / (2.0 * m.ke_post_mws)
        push!(rocof_ratios, m.peak_rocof_hz_per_s / ideal_rocof)
        if dp < 0.0
            df_ext = m.f_nadir_hz - m.f_pre_hz
            push!(stiffnesses, dp / df_ext)
            push!(dt_exts, max(0.05, m.t_nadir_s - m.event_time_s))
        else
            df_ext = m.f_zenith_hz - m.f_pre_hz
            push!(stiffnesses, dp / df_ext)
            push!(dt_exts, max(0.05, m.t_zenith_s - m.event_time_s))
        end
    end
    return CausalFrequencyPredictor(
        f0,
        w_s,
        median(rocof_ratios),
        median(stiffnesses),
        median(dt_exts),
        length(training_records),
    )
end

function predict_frequency_metrics(
    pred::CausalFrequencyPredictor,
    delta_p_mw::Real,
    ke_post_mws::Real;
    event_time_s::Real = 0.2,
    f_pre_hz::Real = pred.nominal_frequency_hz,
)::FrequencyPredictionResult
    dp = Float64(delta_p_mw)
    f_pre = Float64(f_pre_hz)
    t_ev = Float64(event_time_s)
    ideal_rocof = (dp * pred.nominal_frequency_hz) / (2.0 * Float64(ke_post_mws))
    pred_rocof = pred.rocof_scale * ideal_rocof
    df_ext = dp / pred.stiffness_mw_per_hz
    t_ext = t_ev + pred.mean_dt_ext_s
    if dp < 0.0
        return FrequencyPredictionResult(f_pre + df_ext, t_ext, f_pre, t_ev, pred_rocof)
    else
        return FrequencyPredictionResult(f_pre, t_ev, f_pre + df_ext, t_ext, pred_rocof)
    end
end

# ---------------------------------------------------------------------------
# End-to-End BESS Attribution Omission Study on Fixed 20 ms PMU Record
# ---------------------------------------------------------------------------

struct BESSAttributionComparison
    measured::InertiaEstimationResult
    reconstructed::InertiaEstimationResult
    omitted::InertiaEstimationResult
    true_h_post_s::Float64
    true_ke_post_mws::Float64
    reconstruction_rmse_mw::Float64          # Primary RMSE on actual estimator input series (centered + latched)
    reconstruction_max_abs_mw::Float64       # Primary max |err| on actual estimator input series
    estimator_lookahead_latency_s::Float64   # Disclosed 1-sample centered-derivative lookahead (+dt_pmu_s)
    p_bess_reconstructed_actual_mw::Vector{Float64}
    actual_reconstruction_error_mw::Vector{Float64}
    p_bess_reconstructed_causal_mw::Vector{Float64}
    causal_reconstruction_error_mw::Vector{Float64}
    causal_reconstruction_rmse_mw::Float64   # Causal backward-difference, unlatched-step comparison (0 lookahead)
    causal_reconstruction_max_abs_mw::Float64
end

"""
Run `AIMORA.InertiaEstimationStudy` on the exact same fixed 20 ms simulated PMU
record under `:measured`, `:reconstructed`, and `:omitted` BESS attribution modes,
retaining both the actual estimator input reconstruction (centered derivative with
disclosed 1-sample lookahead latency `+dt_pmu_s` and latched step) and a strictly
causal backward-difference unlatched comparison on the exact same saved record.
Primary `reconstruction_rmse_mw` and `reconstruction_max_abs_mw` are computed
strictly on the actual estimator input series (`r_rec.bess_used_mw`).
"""
function run_bess_attribution_on_pmu_record(
    rec::SimulatedPMU20msRecord,
    bess_models::AbstractVector{BESSAttributionModel};
    estimation_window_s::Real = 1.2,
    method::Symbol = :disturbance_swing,
)
    if !solver_available()
        return SolverUnavailableResult(
            :run_bess_attribution_on_pmu_record,
            :regional_inertia_estimation,
            :open_core,
            "Activate a solver backend supporting :regional_inertia_estimation.",
        )
    end

    # Use COI frequency stream directly (exact regional inertia-weighted frequency)
    coi_stream = PMUStream(
        id = "PMU_COI",
        bus_id = "REGION_COI",
        weight = 1.0,
        source_kind = :simulated_pmu,
        time_s = rec.time_s,
        frequency_hz = rec.coi_frequency_hz,
    )

    function _run_mode(mode::Symbol)
        c = InertiaEstimationCase(
            revision = "$(rec.revision).bess_$(mode)",
            region_id = "ieee39_new_england",
            nominal_frequency_hz = rec.nominal_frequency_hz,
            base_mva = rec.base_mva,
            pmu_streams = [coi_stream],
            balance = rec.balance,
            bess_models = collect(BESSAttributionModel, bess_models),
            settings = InertiaEstimationSettings(
                method = method,
                regime = :disturbance,
                bess_attribution = mode,
                event_time_s = rec.event_time_s,
                estimation_window_s = Float64(estimation_window_s),
            ),
        )
        return run_inertia_estimation(c)
    end

    r_meas = _run_mode(:measured)
    r_rec  = _run_mode(:reconstructed)
    r_omit = _run_mode(:omitted)

    # Actual estimator input series (identical to r_rec.bess_used_mw: centered df/dt with +dt_pmu_s lookahead, latched step)
    p_actual = reconstruct_bess_power(
        rec.time_s, rec.coi_frequency_hz, rec.nominal_frequency_hz, bess_models;
        causal_derivative = false, latch_step = true,
    )
    err_actual = p_actual .- rec.p_bess_metered_mw
    rmse_actual = sqrt(mean(abs2, err_actual))
    max_actual = maximum(abs, err_actual)

    # Strictly causal comparison series (backward df/dt with 0 lookahead, unlatched step)
    p_causal = reconstruct_bess_power(
        rec.time_s, rec.coi_frequency_hz, rec.nominal_frequency_hz, bess_models;
        causal_derivative = true, latch_step = false,
    )
    err_causal = p_causal .- rec.p_bess_metered_mw
    rmse_causal = sqrt(mean(abs2, err_causal))
    max_causal = maximum(abs, err_causal)

    has_deriv = any(bm -> bm.virtual_inertia_mws_per_hz != 0.0, bess_models)
    lookahead_s = has_deriv ? rec.dt_pmu_s : 0.0

    return BESSAttributionComparison(
        r_meas,
        r_rec,
        r_omit,
        rec.ke_post_mws / rec.base_mva,
        rec.ke_post_mws,
        rmse_actual,
        max_actual,
        lookahead_s,
        p_actual,
        err_actual,
        p_causal,
        err_causal,
        rmse_causal,
        max_causal,
    )
end

end
