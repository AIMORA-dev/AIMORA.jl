module HarmonicStudy

using SHA
using ..AIMORA: SolverUnavailableResult, active_solver_backend, _solver_unavailable_result
using ..FaultDuty

export HARMONIC_CONTRACT_VERSION,
       HARMONIC_STANDARD_ID,
       HarmonicBusSpec,
       HarmonicSourceSpec,
       HarmonicLineSpec,
       HarmonicTransformerSpec,
       HarmonicLoadSpec,
       HarmonicShuntCapacitorSpec,
       PassiveFilterSpec,
       HarmonicCurrentInjectorSpec,
       HarmonicStudyCase,
       HarmonicStudySettings,
       HarmonicBusMetrics,
       HarmonicBranchMetrics,
       HarmonicFilterDuty,
       FrequencyScanPoint,
       ResonancePoint,
       FrequencyScanResult,
       PassiveFilterDesign,
       HarmonicResult,
       harmonic_study_signature,
       validate_harmonic_result,
       run_harmonic_analysis,
       run_frequency_scan,
       design_passive_filter

const HARMONIC_CONTRACT_VERSION = v"0.1.0"
const HARMONIC_STANDARD_ID = "IEEE 519-2022 / IEEE C57.110-2018 / IEEE 18-2012 / CIGRE TB 766"

struct HarmonicBusSpec
    id::String
    nominal_kv::Float64
    v1_pu::ComplexF64
    isc_ka::Float64
    i_demand_ka::Float64

    function HarmonicBusSpec(
        id::AbstractString,
        nominal_kv::Real;
        v1_pu::Number = 1.0 + 0.0im,
        isc_ka::Real = NaN,
        i_demand_ka::Real = NaN,
    )
        isempty(strip(id)) && throw(ArgumentError("bus id must be non-empty"))
        nominal_kv > 0 && isfinite(nominal_kv) || throw(ArgumentError("nominal_kv must be positive"))
        return new(String(id), Float64(nominal_kv), ComplexF64(v1_pu), Float64(isc_ka), Float64(i_demand_ka))
    end
end

"""
    HarmonicSourceSpec

External grid / voltage source modeled as a fundamental voltage source behind
frequency-dependent impedance `R_s*(1 + alpha_skin*(h^0.5 - 1)) + j*h*X_s`
(grounded at harmonic orders `h > 1`, plus optional background harmonic voltage
`background_vh_pu`).
"""
struct HarmonicSourceSpec
    id::String
    bus_id::String
    r1_pu::Float64
    x1_pu::Float64
    alpha_skin::Float64
    v1_pu::ComplexF64
    background_vh_pu::Dict{Float64, ComplexF64}

    function HarmonicSourceSpec(
        id::AbstractString,
        bus_id::AbstractString;
        r1_pu::Real,
        x1_pu::Real,
        alpha_skin::Real = 0.0,
        v1_pu::Number = 1.0 + 0.0im,
        background_vh_pu::Dict{<:Real, <:Number} = Dict{Float64, ComplexF64}(),
    )
        isempty(strip(id)) && throw(ArgumentError("source id must be non-empty"))
        r1_pu >= 0 && x1_pu >= 0 && (r1_pu + x1_pu > 0) || throw(ArgumentError("source impedance must be non-zero"))
        bg = Dict{Float64, ComplexF64}(Float64(k) => ComplexF64(v) for (k, v) in background_vh_pu)
        return new(String(id), String(bus_id), Float64(r1_pu), Float64(x1_pu), Float64(alpha_skin), ComplexF64(v1_pu), bg)
    end
end

"""
    HarmonicLineSpec

Overhead line or underground cable in per-unit on `base_mva`, supporting lumped
nominal-pi or exact distributed hyperbolic long-line representation (`distributed=true`)
and skin-effect resistance scaling `R(h) = r1_pu * (1 + alpha_skin * (h^skin_exponent - 1))`.
"""
struct HarmonicLineSpec
    id::String
    from_bus::String
    to_bus::String
    r1_pu::Float64
    x1_pu::Float64
    b1_pu::Float64
    alpha_skin::Float64
    skin_exponent::Float64
    distributed::Bool
    in_service::Bool

    function HarmonicLineSpec(
        id::AbstractString,
        from_bus::AbstractString,
        to_bus::AbstractString;
        r1_pu::Real,
        x1_pu::Real,
        b1_pu::Real = 0.0,
        alpha_skin::Real = 0.0,
        skin_exponent::Real = 0.5,
        distributed::Bool = false,
        in_service::Bool = true,
    )
        isempty(strip(id)) && throw(ArgumentError("line id must be non-empty"))
        r1_pu >= 0 && x1_pu >= 0 && (r1_pu + x1_pu > 0) || throw(ArgumentError("line impedance must be positive"))
        b1_pu >= 0 || throw(ArgumentError("line charging b1_pu must be >= 0"))
        return new(
            String(id), String(from_bus), String(to_bus),
            Float64(r1_pu), Float64(x1_pu), Float64(b1_pu),
            Float64(alpha_skin), Float64(skin_exponent), distributed, in_service,
        )
    end
end

"""
    HarmonicTransformerSpec

Two-winding transformer with frequency-dependent winding impedance, off-nominal
tap `tap_pu`, vector-group phase shift `phase_shift_deg` (applied as
`h * phase_shift_deg` for positive-sequence / negative-sequence harmonics to
capture exact 12-pulse harmonic cancellation!), optional triplen blocking
(`block_triplens = true` for delta windings), and IEEE C57.110 rated eddy-current
loss factor `pec_r_pu` for harmonic K-factor thermal derating.
"""
struct HarmonicTransformerSpec
    id::String
    from_bus::String
    to_bus::String
    r1_pu::Float64
    x1_pu::Float64
    tap_pu::Float64
    phase_shift_deg::Float64
    block_triplens::Bool
    alpha_skin::Float64
    pec_r_pu::Float64
    in_service::Bool

    function HarmonicTransformerSpec(
        id::AbstractString,
        from_bus::AbstractString,
        to_bus::AbstractString;
        r1_pu::Real,
        x1_pu::Real,
        tap_pu::Real = 1.0,
        phase_shift_deg::Real = 0.0,
        block_triplens::Bool = false,
        alpha_skin::Real = 0.0,
        pec_r_pu::Real = 0.15,
        in_service::Bool = true,
    )
        isempty(strip(id)) && throw(ArgumentError("transformer id must be non-empty"))
        r1_pu >= 0 && x1_pu > 0 && tap_pu > 0 || throw(ArgumentError("transformer requires r1>=0, x1>0, tap>0"))
        pec_r_pu >= 0 || throw(ArgumentError("pec_r_pu must be >= 0"))
        return new(
            String(id), String(from_bus), String(to_bus),
            Float64(r1_pu), Float64(x1_pu), Float64(tap_pu), Float64(phase_shift_deg),
            block_triplens, Float64(alpha_skin), Float64(pec_r_pu), in_service,
        )
    end
end

"""
    HarmonicLoadSpec

Linear harmonic damping load (`p_pu`, `q_pu` on `base_mva`) modeled per CIGRE
TB 766 as `:parallel_rl`, `:series_rl`, or `:cigre_c`.
"""
struct HarmonicLoadSpec
    id::String
    bus_id::String
    p_pu::Float64
    q_pu::Float64
    model::Symbol

    function HarmonicLoadSpec(
        id::AbstractString,
        bus_id::AbstractString;
        p_pu::Real,
        q_pu::Real = 0.0,
        model::Symbol = :parallel_rl,
    )
        model in (:parallel_rl, :series_rl, :cigre_c) || throw(ArgumentError("unsupported load harmonic model: $model"))
        return new(String(id), String(bus_id), Float64(p_pu), Float64(q_pu), model)
    end
end

struct HarmonicShuntCapacitorSpec
    id::String
    bus_id::String
    q_pu::Float64
    tolerance_frac::Float64
    in_service::Bool

    function HarmonicShuntCapacitorSpec(
        id::AbstractString,
        bus_id::AbstractString;
        q_pu::Real,
        tolerance_frac::Real = 0.0,
        in_service::Bool = true,
    )
        q_pu > 0 && isfinite(q_pu) || throw(ArgumentError("capacitor q_pu must be positive"))
        -0.5 < tolerance_frac < 0.5 || throw(ArgumentError("tolerance_frac must be in (-0.5, 0.5)"))
        return new(String(id), String(bus_id), Float64(q_pu), Float64(tolerance_frac), in_service)
    end
end

"""
    PassiveFilterSpec

Passive harmonic filter branch (`:single_tuned`, `:high_pass`, or `:c_type`)
defined in per-unit reactance/resistance at fundamental frequency, with optional
capacitance detuning tolerance `c_tolerance_frac` (e.g. `±0.05` for aging/temperature).
"""
struct PassiveFilterSpec
    id::String
    bus_id::String
    filter_type::Symbol
    x_c1_pu::Float64
    x_l_pu::Float64
    r_pu::Float64
    x_c2_pu::Float64
    c_tolerance_frac::Float64
    in_service::Bool

    function PassiveFilterSpec(
        id::AbstractString,
        bus_id::AbstractString;
        filter_type::Symbol = :single_tuned,
        x_c1_pu::Real,
        x_l_pu::Real,
        r_pu::Real,
        x_c2_pu::Real = x_l_pu,
        c_tolerance_frac::Real = 0.0,
        in_service::Bool = true,
    )
        filter_type in (:single_tuned, :high_pass, :c_type) ||
            throw(ArgumentError("filter_type must be :single_tuned, :high_pass, or :c_type"))
        x_c1_pu > 0 && x_l_pu > 0 && r_pu >= 0 ||
            throw(ArgumentError("filter requires x_c1_pu > 0, x_l_pu > 0, r_pu >= 0"))
        if filter_type == :c_type
            x_c2_pu > 0 || throw(ArgumentError("c_type filter requires x_c2_pu > 0"))
        end
        -0.5 < c_tolerance_frac < 0.5 || throw(ArgumentError("c_tolerance_frac must be in (-0.5, 0.5)"))
        return new(
            String(id), String(bus_id), filter_type,
            Float64(x_c1_pu), Float64(x_l_pu), Float64(r_pu), Float64(x_c2_pu),
            Float64(c_tolerance_frac), in_service,
        )
    end
end

"""
    HarmonicCurrentInjectorSpec

Nonlinear converter/rectifier harmonic current source injected into `bus_id` in
per-unit on `base_mva`. Supports explicit `spectrum_pu` (`Dict(h => I_h_pu)`) or
built-in canonical converter presets (`:explicit`, `:six_pulse_vfd`,
`:twelve_pulse_rectifier`, `:pwm_ibr`) scaled by `i1_mag_pu` and phase-shifted
by fundamental bus voltage angle `theta1_rad`.
"""
struct HarmonicCurrentInjectorSpec
    id::String
    bus_id::String
    preset::Symbol
    i1_mag_pu::Float64
    theta1_rad::Float64
    spectrum_pu::Dict{Float64, ComplexF64}

    function HarmonicCurrentInjectorSpec(
        id::AbstractString,
        bus_id::AbstractString;
        preset::Symbol = :explicit,
        i1_mag_pu::Real = 1.0,
        theta1_rad::Real = 0.0,
        spectrum_pu::Dict{<:Real, <:Number} = Dict{Float64, ComplexF64}(),
    )
        preset in (:explicit, :six_pulse_vfd, :twelve_pulse_rectifier, :pwm_ibr) ||
            throw(ArgumentError("unsupported injector preset: $preset"))
        i1_mag_pu >= 0 || throw(ArgumentError("i1_mag_pu must be >= 0"))
        sp = Dict{Float64, ComplexF64}(Float64(k) => ComplexF64(v) for (k, v) in spectrum_pu)
        return new(String(id), String(bus_id), preset, Float64(i1_mag_pu), Float64(theta1_rad), sp)
    end
end

struct HarmonicStudyCase
    name::String
    fundamental_hz::Float64
    base_mva::Float64
    buses::Vector{HarmonicBusSpec}
    sources::Vector{HarmonicSourceSpec}
    lines::Vector{HarmonicLineSpec}
    transformers::Vector{HarmonicTransformerSpec}
    loads::Vector{HarmonicLoadSpec}
    capacitors::Vector{HarmonicShuntCapacitorSpec}
    filters::Vector{PassiveFilterSpec}
    injectors::Vector{HarmonicCurrentInjectorSpec}

    function HarmonicStudyCase(;
        name::AbstractString = "harmonic_study",
        fundamental_hz::Real = 50.0,
        base_mva::Real = 100.0,
        buses::AbstractVector{HarmonicBusSpec},
        sources::AbstractVector{HarmonicSourceSpec} = HarmonicSourceSpec[],
        lines::AbstractVector{HarmonicLineSpec} = HarmonicLineSpec[],
        transformers::AbstractVector{HarmonicTransformerSpec} = HarmonicTransformerSpec[],
        loads::AbstractVector{HarmonicLoadSpec} = HarmonicLoadSpec[],
        capacitors::AbstractVector{HarmonicShuntCapacitorSpec} = HarmonicShuntCapacitorSpec[],
        filters::AbstractVector{PassiveFilterSpec} = PassiveFilterSpec[],
        injectors::AbstractVector{HarmonicCurrentInjectorSpec} = HarmonicCurrentInjectorSpec[],
    )
        isempty(buses) && throw(ArgumentError("at least one bus is required"))
        fundamental_hz > 0 && base_mva > 0 || throw(ArgumentError("fundamental_hz and base_mva must be positive"))
        return new(
            String(name), Float64(fundamental_hz), Float64(base_mva),
            HarmonicBusSpec[b for b in buses],
            HarmonicSourceSpec[s for s in sources],
            HarmonicLineSpec[l for l in lines],
            HarmonicTransformerSpec[t for t in transformers],
            HarmonicLoadSpec[ld for ld in loads],
            HarmonicShuntCapacitorSpec[c for c in capacitors],
            PassiveFilterSpec[f for f in filters],
            HarmonicCurrentInjectorSpec[inj for inj in injectors],
        )
    end
end

struct HarmonicStudySettings
    harmonic_orders::Vector{Float64}
    solve_fundamental::Bool
    check_ieee_519::Bool

    function HarmonicStudySettings(;
        harmonic_orders::AbstractVector{<:Real} = Float64[3, 5, 7, 11, 13, 17, 19, 23, 25],
        solve_fundamental::Bool = true,
        check_ieee_519::Bool = true,
    )
        isempty(harmonic_orders) && throw(ArgumentError("harmonic_orders must be non-empty"))
        orders = sort!(unique(Float64.(harmonic_orders)))
        all(h -> isfinite(h) && h > 0.0, orders) || throw(ArgumentError("all harmonic_orders must be finite and positive"))
        return new(orders, solve_fundamental, check_ieee_519)
    end
end

struct HarmonicBusMetrics
    bus_id::String
    nominal_kv::Float64
    v1_pu::ComplexF64
    vh_pu::Dict{Float64, ComplexF64}
    thd_v_pct::Float64
    max_ihd_v_pct::Float64
    worst_harmonic_order::Float64
    v_rms_pu::Float64
    ieee519_thd_limit_pct::Float64
    ieee519_ihd_limit_pct::Float64
    ieee519_compliant::Bool
end

struct HarmonicBranchMetrics
    branch_id::String
    branch_kind::Symbol
    from_bus::String
    to_bus::String
    i1_pu::ComplexF64
    ih_pu::Dict{Float64, ComplexF64}
    i_rms_pu::Float64
    thd_i_pct::Float64
    tdd_i_pct::Float64
    k_factor::Float64
    f_hl::Float64
    derating_factor_pu::Float64
    harmonic_loss_pu::Float64
end

struct HarmonicFilterDuty
    filter_id::String
    bus_id::String
    filter_type::Symbol
    tuned_order::Float64
    effective_tuned_order::Float64
    q_fundamental_pu::Float64
    p_loss_fundamental_pu::Float64
    p_loss_harmonic_pu::Float64
    i_rms_pu::Float64
    v_cap_rms_pu::Float64
    v_cap_peak_sum_pu::Float64
    ieee18_v_rms_ok::Bool
    ieee18_v_peak_ok::Bool
end

struct FrequencyScanPoint
    order_h::Float64
    frequency_hz::Float64
    z_self_pu::ComplexF64
    z_mag_pu::Float64
    z_angle_deg::Float64
end

struct ResonancePoint
    kind::Symbol
    order_h::Float64
    frequency_hz::Float64
    z_mag_pu::Float64
end

struct FrequencyScanResult
    bus_id::String
    points::Vector{FrequencyScanPoint}
    parallel_resonances::Vector{ResonancePoint}
    series_resonances::Vector{ResonancePoint}
    max_z_mag_pu::Float64
    max_z_order_h::Float64
end

struct PassiveFilterDesign
    filter_spec::PassiveFilterSpec
    nominal_tuned_order::Float64
    design_tuned_order::Float64
    q_mvar::Float64
    c1_uf::Float64
    l_mh::Float64
    r_ohm::Float64
    c2_uf::Float64
    fundamental_loss_mw::Float64
end

"""
    HarmonicResult

Canonical reusable network harmonic load flow, distortion, transformer derating,
and filter-duty result (`REQ-HARMONIC-001` & `REQ-FILTER-001`).
"""
struct HarmonicResult
    status::Symbol
    converged::Bool
    standard::StandardReference
    fundamental_hz::Float64
    base_mva::Float64
    harmonic_orders::Vector{Float64}
    bus_metrics::Vector{HarmonicBusMetrics}
    branch_metrics::Vector{HarmonicBranchMetrics}
    filter_duties::Vector{HarmonicFilterDuty}
    max_thd_v_pct::Float64
    worst_bus_id::String
    all_ieee519_compliant::Bool
    input_signature::String
    warnings::Vector{String}
    diagnostics::Dict{String, Any}
end

function validate_harmonic_result(res::HarmonicResult)
    isempty(res.input_signature) && throw(ArgumentError("input_signature must be non-empty"))
    for b in res.bus_metrics
        isfinite(b.thd_v_pct) && b.thd_v_pct >= 0.0 || throw(ArgumentError("invalid THD on $(b.bus_id)"))
        isfinite(b.v_rms_pu) && b.v_rms_pu >= 0.0 || throw(ArgumentError("invalid V_rms on $(b.bus_id)"))
    end
    for br in res.branch_metrics
        isfinite(br.k_factor) && br.k_factor >= 0.0 || throw(ArgumentError("invalid K-factor on $(br.branch_id)"))
        0.0 < br.derating_factor_pu <= 1.0 + 1e-12 || throw(ArgumentError("invalid derating on $(br.branch_id)"))
    end
    return true
end

function harmonic_study_signature(
    case::HarmonicStudyCase,
    settings::HarmonicStudySettings = HarmonicStudySettings(),
)
    parts = String[
        "aimora-harmonic-v1",
        case.name,
        "$(case.fundamental_hz):$(case.base_mva)",
        join(string.(settings.harmonic_orders), ","),
        "$(settings.solve_fundamental):$(settings.check_ieee_519)",
    ]
    for b in case.buses; push!(parts, repr(b)); end
    for s in case.sources; push!(parts, repr(s)); end
    for l in case.lines; push!(parts, repr(l)); end
    for t in case.transformers; push!(parts, repr(t)); end
    for ld in case.loads; push!(parts, repr(ld)); end
    for c in case.capacitors; push!(parts, repr(c)); end
    for f in case.filters; push!(parts, repr(f)); end
    for inj in case.injectors; push!(parts, repr(inj)); end
    return bytes2hex(sha256(join(parts, "\n")))
end

function _execute_harmonic_analysis end
function _execute_frequency_scan end
function _execute_design_passive_filter end

function run_harmonic_analysis(
    case::HarmonicStudyCase;
    settings::HarmonicStudySettings = HarmonicStudySettings(),
    backend = active_solver_backend(),
)
    backend === nothing && return _solver_unavailable_result(
        :run_harmonic_analysis, :harmonic_analysis;
        message = "Harmonic load flow requires an activated AIMORA solver backend.",
    )
    return _execute_harmonic_analysis(backend, case, settings)
end

function run_frequency_scan(
    case::HarmonicStudyCase,
    bus_id::AbstractString;
    orders::AbstractVector{<:Real} = collect(1.0:0.1:25.0),
    backend = active_solver_backend(),
)
    backend === nothing && return _solver_unavailable_result(
        :run_frequency_scan, :harmonic_analysis;
        message = "Harmonic frequency scan requires an activated AIMORA solver backend.",
    )
    return _execute_frequency_scan(backend, case, String(bus_id), Float64.(orders))
end

function design_passive_filter(;
    id::AbstractString = "FILT_1",
    bus_id::AbstractString,
    filter_type::Symbol = :single_tuned,
    nominal_kv::Real,
    base_mva::Real = 100.0,
    fundamental_hz::Real = 50.0,
    q_mvar::Real,
    target_order::Real,
    detune_margin_frac::Real = 0.04,
    quality_factor::Real = 40.0,
    c_tolerance_frac::Real = 0.0,
    backend = active_solver_backend(),
)
    backend === nothing && return _solver_unavailable_result(
        :design_passive_filter, :harmonic_analysis;
        message = "Passive harmonic filter sizing requires an activated AIMORA solver backend.",
    )
    return _execute_design_passive_filter(
        backend, String(id), String(bus_id), filter_type,
        Float64(nominal_kv), Float64(base_mva), Float64(fundamental_hz),
        Float64(q_mvar), Float64(target_order), Float64(detune_margin_frac),
        Float64(quality_factor), Float64(c_tolerance_frac),
    )
end

end
