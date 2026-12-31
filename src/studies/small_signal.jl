module SmallSignalStudy

using LinearAlgebra
using SHA
using ..AIMORA: SolverUnavailableResult,
                active_solver_backend,
                solver_available
using ..BalancedPowerFlow: BalancedOperatingPointResult
using ..PhasorDAEModelAPI: PhasorDAELinearization,
                           PhasorDAEProblem,
                           SparseTripletMatrix,
                           linearize_phasor_dae,
                           residual!
using ..RMSDynamics: RMSDynamicsCase,
                     RMSEventSpec,
                     build_rms_dae_problem,
                     initialize_rms_dynamics,
                     linearize_rms_dynamics,
                     run_rms_dynamics

export SMALL_SIGNAL_CONTRACT_VERSION,
       ModalEigenmode,
       SmallSignalResult,
       ModalModeShape,
       ModalResidueResult,
       EigenvalueSensitivityResult,
       LinearNonlinearComparisonResult,
       classify_state_subsystem,
       run_small_signal_analysis,
       extract_electromechanical_mode_shape,
       compute_modal_residues,
       compute_eigenvalue_sensitivity,
       compare_linear_vs_nonlinear_small_perturbation

const SMALL_SIGNAL_CONTRACT_VERSION = v"0.1.0"

# Backend extension hooks implemented by the active solver backend
function _execute_small_signal_modal end
function _execute_modal_residues end
function _execute_eigenvalue_sensitivity end
function _execute_linear_response end

"""
Classify a state descriptor name into its physical subsystem for controller and
equipment participation reporting.
"""
function classify_state_subsystem(name::AbstractString)::Symbol
    if endswith(name, ".delta") || endswith(name, ".omega")
        return :rotor_swing
    elseif endswith(name, ".eqp") || endswith(name, ".edp") || endswith(name, ".psi1d") || endswith(name, ".psi2q")
        return :machine_flux
    elseif occursin(".avr_", name)
        return :exciter_avr
    elseif occursin(".gov_", name)
        return :governor
    elseif occursin(".pss_", name)
        return :pss
    elseif endswith(name, ".slip")
        return :motor
    elseif occursin(".theta_pll", name) || occursin(".omega_pll", name) || occursin(".p_ffr_mw", name) ||
           occursin(".soc", name) || occursin(".theta_v", name) || occursin(".omega_v", name) ||
           occursin(".x_df", name) || endswith(name, ".id") || endswith(name, ".iq") || endswith(name, ".ev")
        return :ibr_bess
    elseif occursin(".b_svc", name) || occursin(".x_vi", name) || occursin(".i_q", name) ||
           occursin(".x_tcsc", name) || occursin(".v_q", name) || occursin(".v_sd", name) ||
           occursin(".v_sq", name) || occursin(".v_dc", name) || occursin(".i_dc", name) ||
           occursin(".cos_alpha", name) || occursin(".cos_gamma", name) || occursin(".w_arm", name) ||
           occursin(".p1_pu", name) || occursin(".q1_pu", name) || occursin(".q2_pu", name) || occursin(".x_vdc", name)
        return :facts_hvdc
    else
        return :other
    end
end

struct ModalEigenmode
    index::Int
    eigenvalue::ComplexF64
    sigma_per_s::Float64
    omega_rad_s::Float64
    frequency_hz::Float64
    damping_ratio::Float64
    mode_class::Symbol
    dominant_state::String
    dominant_participation::Float64
    subsystem_participations::Vector{Pair{Symbol,Float64}}
    top_participations::Vector{Pair{String,Float64}}
end

struct SmallSignalResult
    revision::String
    operating_point_signature_sha256::String
    problem_signature::String
    output_digest::String
    status::Symbol
    failure_message::String
    time_s::Float64
    x_names::Vector{String}
    y_names::Vector{String}
    modes::Vector{ModalEigenmode}
    a_matrix::Matrix{Float64}
    k_yx_matrix::Matrix{Float64}
    right_eigenvectors::Matrix{ComplexF64}
    left_eigenvectors::Matrix{ComplexF64}
    participation_matrix::Matrix{ComplexF64}
    algebraic_mode_shapes::Matrix{ComplexF64}
    biorthogonality_residual::Float64
    max_participation_sum_error::Float64
    min_damping_ratio::Float64
    small_signal_stable::Bool
end

struct ModalModeShape
    mode_index::Int
    eigenvalue::ComplexF64
    frequency_hz::Float64
    damping_ratio::Float64
    machine_speed_shapes::Vector{NamedTuple{(:machine_id, :magnitude, :phase_deg, :phasor),Tuple{String,Float64,Float64,ComplexF64}}}
    machine_angle_shapes::Vector{NamedTuple{(:machine_id, :magnitude, :phase_deg, :phasor),Tuple{String,Float64,Float64,ComplexF64}}}
    bus_voltage_shapes::Vector{NamedTuple{(:bus_id, :magnitude, :phase_deg),Tuple{String,Float64,Float64}}}
end

struct ModalResidueResult
    input_names::Vector{String}
    output_names::Vector{String}
    controllability::Matrix{ComplexF64}
    observability::Matrix{ComplexF64}
    residues::Array{ComplexF64,3} # (n_out, n_in, n_modes)
end

struct EigenvalueSensitivityResult
    parameter_name::String
    parameter_value::Float64
    d_lambda::Vector{ComplexF64}
    d_sigma::Vector{Float64}
    d_frequency_hz::Vector{Float64}
    d_damping_ratio::Vector{Float64}
end

struct LinearNonlinearComparisonResult
    time_s::Vector{Float64}
    x_names::Vector{String}
    dx_linear::Matrix{Float64}
    dx_nonlinear::Matrix{Float64}
    dy_linear::Matrix{Float64}
    dy_nonlinear::Matrix{Float64}
    max_abs_state_error::Float64
    rms_state_error::Float64
    max_rel_state_error::Float64
    max_abs_voltage_error::Float64
end

function _classify_mode(lam::ComplexF64, sub_parts::Vector{Pair{Symbol,Float64}})::Symbol
    mag = abs(lam)
    mag < 1.0e-6 && return :reference_zero
    om = abs(imag(lam))
    om < 1.0e-7 && return :non_oscillatory
    f_hz = om / (2.0 * pi)
    swing_p = 0.0
    for (k, v) in sub_parts
        k === :rotor_swing && (swing_p = v)
    end
    if swing_p >= 0.25 && 0.05 <= f_hz <= 1.0
        return :electromechanical_interarea
    elseif swing_p >= 0.25 && 1.0 < f_hz <= 3.0
        return :electromechanical_local
    else
        return :control_oscillatory
    end
end

function _small_signal_digest(rev::String, op_sig::String, prob_sig::String, status::Symbol, modes::Vector{ModalEigenmode})::String
    ctx = SHA.SHA256_CTX()
    SHA.update!(ctx, Vector{UInt8}(codeunits(rev)))
    SHA.update!(ctx, Vector{UInt8}(codeunits(op_sig)))
    SHA.update!(ctx, Vector{UInt8}(codeunits(prob_sig)))
    SHA.update!(ctx, Vector{UInt8}(codeunits(String(status))))
    buf = Vector{UInt8}(undef, 16)
    for m in modes
        reinterpret(Float64, buf)[1] = round(m.sigma_per_s; sigdigits = 10)
        reinterpret(Float64, buf)[2] = round(m.omega_rad_s; sigdigits = 10)
        SHA.update!(ctx, buf)
    end
    return bytes2hex(SHA.digest!(ctx))
end

function _assemble_small_signal_result(
    rev::String,
    op_sig::String,
    lin::PhasorDAELinearization,
    kr;
    damping_threshold::Float64 = 0.05,
)::SmallSignalResult
    if kr.status !== :converged
        dig = _small_signal_digest(rev, op_sig, lin.problem_signature, kr.status, ModalEigenmode[])
        return SmallSignalResult(
            rev, op_sig, lin.problem_signature, dig, kr.status, kr.failure_message, lin.time_s,
            copy(lin.x_names), copy(lin.y_names), ModalEigenmode[],
            kr.a_matrix, kr.k_yx_matrix, kr.right_eigenvectors, kr.left_eigenvectors,
            kr.participation_matrix, kr.algebraic_mode_shapes,
            kr.biorthogonality_residual, kr.max_participation_sum_error, NaN, false,
        )
    end

    nx = length(kr.eigenvalues)
    modes = Vector{ModalEigenmode}(undef, nx)
    min_damp = Inf
    all_stable = true

    for i in 1:nx
        lam = kr.eigenvalues[i]
        sig = real(lam)
        om  = imag(lam)
        mag = abs(lam)
        f_hz = abs(om) / (2.0 * pi)
        zeta = mag < 1.0e-7 ? 0.0 : (-sig / mag)

        # Participation magnitudes normalized to sum to 1.0
        p_col = @view(kr.participation_matrix[:, i])
        p_abs = abs.(p_col)
        p_sum = sum(p_abs)
        p_norm = p_sum > 0.0 ? (p_abs ./ p_sum) : p_abs

        # Subsystem participation breakdown
        sub_dict = Dict{Symbol,Float64}()
        for (k, nm) in enumerate(lin.x_names)
            sub = classify_state_subsystem(nm)
            sub_dict[sub] = get(sub_dict, sub, 0.0) + p_norm[k]
        end
        sub_pairs = sort!(collect(sub_dict); by = kv -> kv.second, rev = true)

        ord = sortperm(p_norm; rev = true)
        top_n = min(5, nx)
        top_pairs = Pair{String,Float64}[lin.x_names[ord[j]] => p_norm[ord[j]] for j in 1:top_n]

        mclass = _classify_mode(lam, sub_pairs)
        if mclass !== :reference_zero
            if sig > 1.0e-6
                all_stable = false
            end
            if abs(om) > 1.0e-6
                min_damp = min(min_damp, zeta)
            end
        end

        modes[i] = ModalEigenmode(
            i,
            lam,
            sig,
            om,
            f_hz,
            zeta,
            mclass,
            lin.x_names[ord[1]],
            p_norm[ord[1]],
            sub_pairs,
            top_pairs,
        )
    end
    isfinite(min_damp) || (min_damp = 1.0)
    dig = _small_signal_digest(rev, op_sig, lin.problem_signature, :converged, modes)
    return SmallSignalResult(
        rev,
        op_sig,
        lin.problem_signature,
        dig,
        :converged,
        "",
        lin.time_s,
        copy(lin.x_names),
        copy(lin.y_names),
        modes,
        kr.a_matrix,
        kr.k_yx_matrix,
        kr.right_eigenvectors,
        kr.left_eigenvectors,
        kr.participation_matrix,
        kr.algebraic_mode_shapes,
        kr.biorthogonality_residual,
        kr.max_participation_sum_error,
        min_damp,
        all_stable,
    )
end

"""
Run descriptor-system small-signal and modal analysis on a general
`PhasorDAEProblem` at `time_s`.
"""
function run_small_signal_analysis(
    prob::PhasorDAEProblem;
    time_s::Real = prob.t_start_s,
    damping_threshold::Real = 0.05,
)
    if !solver_available()
        return SolverUnavailableResult(
            :run_small_signal_analysis,
            :small_signal_modal,
            :open_core,
            "Activate a solver backend supporting :small_signal_modal before running small-signal analysis.",
        )
    end
    lin = linearize_phasor_dae(prob; time_s = Float64(time_s))
    lin isa SolverUnavailableResult && return lin
    kr = _execute_small_signal_modal(active_solver_backend(), lin)
    return _assemble_small_signal_result(
        prob.revision,
        prob.dependency_signature,
        lin,
        kr;
        damping_threshold = Float64(damping_threshold),
    )
end

"""
Run descriptor-system small-signal and modal analysis on the exact accepted
`RMSDynamicsCase` and `BalancedOperatingPointResult` equilibrium (reusing the
exact same operating-point signature verification and DAE linearization).
"""
function run_small_signal_analysis(
    c::RMSDynamicsCase,
    op::BalancedOperatingPointResult;
    time_s::Real = c.t_start_s,
    damping_threshold::Real = 0.05,
)
    if !solver_available()
        return SolverUnavailableResult(
            :run_small_signal_analysis,
            :small_signal_modal,
            :open_core,
            "Activate a solver backend supporting :small_signal_modal before running small-signal analysis.",
        )
    end
    built = build_rms_dae_problem(c, op)
    lin = linearize_phasor_dae(built.problem; time_s = Float64(time_s))
    lin isa SolverUnavailableResult && return lin
    kr = _execute_small_signal_modal(active_solver_backend(), lin)
    return _assemble_small_signal_result(
        c.revision,
        op.input_signature_sha256,
        lin,
        kr;
        damping_threshold = Float64(damping_threshold),
    )
end

"""
Extract normalized electromechanical mode shapes (synchronous machine speed and
rotor-angle complex phasors + algebraic bus voltage magnitude mode shapes) for
eigenmode `mode_index`.
"""
function extract_electromechanical_mode_shape(res::SmallSignalResult, mode_index::Int)::ModalModeShape
    1 <= mode_index <= length(res.modes) || throw(ArgumentError("mode_index out of range"))
    m = res.modes[mode_index]
    v = @view(res.right_eigenvectors[:, mode_index])
    vy = size(res.algebraic_mode_shapes, 1) > 0 ? @view(res.algebraic_mode_shapes[:, mode_index]) : ComplexF64[]

    function _extract_group(suffix::String)
        raw = Tuple{String,ComplexF64}[]
        for (k, nm) in enumerate(res.x_names)
            if endswith(nm, suffix)
                mid = nm[1:(end - length(suffix))]
                push!(raw, (mid, v[k]))
            end
        end
        isempty(raw) && return NamedTuple{(:machine_id, :magnitude, :phase_deg, :phasor),Tuple{String,Float64,Float64,ComplexF64}}[]
        kref = argmax([abs(p[2]) for p in raw])
        ref_val = raw[kref][2]
        ref_mag = abs(ref_val)
        out = NamedTuple{(:machine_id, :magnitude, :phase_deg, :phasor),Tuple{String,Float64,Float64,ComplexF64}}[]
        for (mid, ph) in raw
            norm_ph = ref_mag > 0.0 ? (ph / ref_val) : ph
            push!(out, (machine_id = mid, magnitude = abs(norm_ph), phase_deg = rad2deg(angle(norm_ph)), phasor = norm_ph))
        end
        return out
    end

    speed_sh = _extract_group(".omega")
    angle_sh = _extract_group(".delta")

    bus_sh = NamedTuple{(:bus_id, :magnitude, :phase_deg),Tuple{String,Float64,Float64}}[]
    n_bus = div(length(res.y_names), 2)
    if length(vy) == 2 * n_bus && n_bus > 0
        for b in 1:n_bus
            nm = res.y_names[2 * b - 1]
            bid = endswith(nm, ".vr") ? nm[1:(end - 3)] : nm
            dvr = vy[2 * b - 1]; dvi = vy[2 * b]
            # Complex magnitude sensitivity proxy (hypot of Re/Im modal components)
            ph = dvr + im * dvi
            push!(bus_sh, (bus_id = bid, magnitude = hypot(abs(dvr), abs(dvi)), phase_deg = rad2deg(angle(ph))))
        end
        bmax = maximum(x -> x.magnitude, bus_sh)
        if bmax > 0.0
            bus_sh = [(bus_id = x.bus_id, magnitude = x.magnitude / bmax, phase_deg = x.phase_deg) for x in bus_sh]
        end
    end

    return ModalModeShape(mode_index, m.eigenvalue, m.frequency_hz, m.damping_ratio, speed_sh, angle_sh, bus_sh)
end

"""
Compute modal controllability, observability, and transfer residues for input
matrix `B` (`nx x nu`) and output matrix `C` (`no x nx`).
"""
function compute_modal_residues(
    res::SmallSignalResult,
    B::AbstractMatrix{<:Real},
    C::AbstractMatrix{<:Real};
    input_names::AbstractVector{<:AbstractString} = ["u$j" for j in 1:size(B, 2)],
    output_names::AbstractVector{<:AbstractString} = ["y$i" for i in 1:size(C, 1)],
)
    if !solver_available()
        return SolverUnavailableResult(
            :compute_modal_residues,
            :small_signal_modal,
            :open_core,
            "Activate a solver backend supporting :small_signal_modal before computing modal residues.",
        )
    end
    r = _execute_modal_residues(
        active_solver_backend(),
        res.right_eigenvectors,
        res.left_eigenvectors,
        Float64.(Matrix(B)),
        Float64.(Matrix(C)),
    )
    return ModalResidueResult(String.(collect(input_names)), String.(collect(output_names)), r.controllability, r.observability, r.residues)
end

"""
Compute exact first-order analytical eigenvalue sensitivities `d(lambda_i)/dp = w_i^T (dA/dp) v_i`
via central difference of the reduced state matrix `A_sys(p0 +/- eps)` from
`case_builder(p)::RMSDynamicsCase`.
"""
function compute_eigenvalue_sensitivity(
    base_res::SmallSignalResult,
    case_builder::Function,
    op::BalancedOperatingPointResult,
    p0::Real;
    parameter_name::AbstractString = "p",
    eps_rel::Real = 1.0e-5,
)
    if !solver_available()
        return SolverUnavailableResult(
            :compute_eigenvalue_sensitivity,
            :small_signal_modal,
            :open_core,
            "Activate a solver backend supporting :small_signal_modal before computing eigenvalue sensitivities.",
        )
    end
    dp = Float64(eps_rel) * max(1.0, abs(Float64(p0)))
    res_p = run_small_signal_analysis(case_builder(Float64(p0) + dp), op)
    res_m = run_small_signal_analysis(case_builder(Float64(p0) - dp), op)
    dA_dp = (res_p.a_matrix .- res_m.a_matrix) ./ (2.0 * dp)
    vals = ComplexF64[m.eigenvalue for m in base_res.modes]
    s = _execute_eigenvalue_sensitivity(
        active_solver_backend(),
        vals,
        base_res.right_eigenvectors,
        base_res.left_eigenvectors,
        dA_dp,
    )
    return EigenvalueSensitivityResult(
        String(parameter_name),
        Float64(p0),
        s.d_lambda,
        s.d_sigma,
        s.d_frequency_hz,
        s.d_damping_ratio,
    )
end

"""
Compare the exact matrix-exponential linearized small-perturbation trajectory
against the full nonlinear `AIMORA.RMSDynamics` DAE trajectory for a small
step load disturbance `delta_p_mw` at `load_step_bus` applied at `t = t_start_s`.
"""
function compare_linear_vs_nonlinear_small_perturbation(
    c::RMSDynamicsCase,
    op::BalancedOperatingPointResult;
    load_step_bus::AbstractString,
    delta_p_mw::Real,
    t_stop_s::Real = 1.5,
)
    if !solver_available()
        return SolverUnavailableResult(
            :compare_linear_vs_nonlinear_small_perturbation,
            :small_signal_modal,
            :open_core,
            "Activate a solver backend supporting :small_signal_modal before comparing linear and nonlinear responses.",
        )
    end

    # 1. Base linearization (A_sys, K_yx) and equilibrium (x0, y0)
    ss = run_small_signal_analysis(c, op)
    ss.status === :converged || throw(ArgumentError("small-signal linearization failed: $(ss.failure_message)"))
    built = build_rms_dae_problem(c, op)
    x0 = built.initialization.x0
    y0 = built.initialization.y0
    z0 = built.initialization.z0

    # 2. Compute exact constant forcing vector b_const = -M^{-1} * J_y * G_y^{-1} * (dg / dP_load) * dP_pu
    #    by evaluating residual! with z_load_dp perturbed by delta_p_pu at (x0, y0)
    lin = linearize_phasor_dae(built.problem; time_s = c.t_start_s)
    m = built.model
    b_idx = findfirst(==(String(load_step_bus)), m.bus_ids)
    b_idx === nothing && throw(ArgumentError("unknown load_step_bus: $(load_step_bus)"))
    dp_pu = Float64(delta_p_mw) / m.base_mva
    z_pert = copy(z0)
    z_pert[3 * length(m.bus_ids) + length(m.branches) + length(m.machines) + b_idx] += dp_pu
    fx_p = zeros(Float64, length(x0))
    fy_p = zeros(Float64, length(y0))
    residual!(fx_p, fy_p, m, x0, y0, z_pert, x0, y0, c.t_start_s)
    # Linearized system: M*dx_dot = Jx*dx + Jy*dy + fx_p; 0 = Gx*dx + Gy*dy + fy_p
    # => dy = -Gy^{-1}(Gx*dx + fy_p) = K_yx*dx + dy_const, where dy_const = -Gy^{-1}*fy_p
    # => dx_dot = A_sys*dx + M^{-1}*(fx_p + Jy*dy_const)

    # 3. Run full nonlinear DAE with exact same load step at t = t_start_s + 1e-9 (immediate onset)
    ev = RMSEventSpec[RMSEventSpec(id = "small_pert_step", time_s = c.t_start_s, kind = :load_step, target_id = String(load_step_bus), delta_p_mw = Float64(delta_p_mw))]
    c_nl = RMSDynamicsCase(
        revision = "$(c.revision).nl_small_pert",
        power_flow_case = c.power_flow_case,
        machines = c.machines,
        motors = c.motors,
        ibrs = c.ibrs,
        facts_devices = c.facts_devices,
        events = ev,
        ufls = c.ufls,
        t_start_s = c.t_start_s,
        t_stop_s = Float64(t_stop_s),
        v_low_zip_pu = c.v_low_zip_pu,
        load_freq_sensitivity = c.load_freq_sensitivity,
        dae_settings = c.dae_settings,
    )
    res_nl = run_rms_dynamics(c_nl, op)
    t_grid = res_nl.time_s
    dx_nl = res_nl.dae_result.x_history .- x0
    dy_nl = res_nl.dae_result.y_history .- y0

    lr = _execute_linear_response(
        active_solver_backend(),
        lin,
        ss.a_matrix,
        ss.k_yx_matrix,
        zeros(Float64, length(x0)),
        t_grid,
        fx_p,
        fy_p,
    )

    err_x = lr.dx_history .- dx_nl
    err_y = lr.dy_history .- dy_nl
    max_ex = maximum(abs, err_x)
    rms_ex = sqrt(sum(abs2, err_x) / length(err_x))
    ref_x = maximum(abs, dx_nl)
    max_rel = ref_x > 1.0e-14 ? (max_ex / ref_x) : max_ex
    max_ey = isempty(err_y) ? 0.0 : maximum(abs, err_y)

    return LinearNonlinearComparisonResult(
        t_grid,
        copy(ss.x_names),
        lr.dx_history,
        dx_nl,
        lr.dy_history,
        dy_nl,
        max_ex,
        rms_ex,
        max_rel,
        max_ey,
    )
end

end
