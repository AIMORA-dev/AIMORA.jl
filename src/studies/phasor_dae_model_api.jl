module PhasorDAEModelAPI

using LinearAlgebra
using SHA
using ..AIMORA: AbstractAIMORASolverBackend,
                SolverUnavailableResult,
                active_solver_backend,
                solver_available

export PHASOR_DAE_CONTRACT_VERSION,
       AbstractPhasorDAEModel,
       SparseTripletMatrix,
       DAEStateDescriptor,
       DAEEventSurfaceSpec,
       ScheduledDAEEvent,
       DAEBlockTriplets,
       PhasorDAESettings,
       PhasorDAEProblem,
       PhasorDAEEventRecord,
       PhasorDAECheckpoint,
       PhasorDAEDiagnostics,
       PhasorDAEResult,
       PhasorDAELinearization,
       PhasorDAEBatchResult,
       LinearAlgebraicConstraintModel,
       LimitedLagModel,
       ClassicalSwingBusModel,
       model_id,
       state_inventory,
       discrete_state_init,
       mass_triplets!,
       residual!,
       jacobian_triplets!,
       event_surfaces,
       evaluate_event_surface,
       apply_event_transition!,
       model_outputs,
       assemble_dae_layout,
       validate_dae_problem,
       dae_problem_signature,
       dae_result_digest,
       intact,
       current_result,
       verify_dae_checkpoint,
       run_phasor_dae,
       linearize_phasor_dae,
       run_phasor_dae_batch

const PHASOR_DAE_CONTRACT_VERSION = v"0.1.0"

const SUPPORTED_DAE_METHODS = (
    :implicit_trapezoidal,
    :backward_euler,
)

const SUPPORTED_EVENT_DIRECTIONS = (
    :rising,
    :falling,
    :both,
)

"""
Abstract supertype for compositional dynamic-phasor DAE models.
Models contribute sparse mass, residual, Jacobian, event-surface, reset,
and output blocks and never own the global DAE solve.
"""
abstract type AbstractPhasorDAEModel end

struct DAEStateDescriptor
    name::String
    kind::Symbol         # :differential or :algebraic
    unit::String
    nominal_scale::Float64
    lower_limit::Float64
    upper_limit::Float64
end

function DAEStateDescriptor(;
    name::AbstractString,
    kind::Symbol,
    unit::AbstractString = "pu",
    nominal_scale::Real = 1.0,
    lower_limit::Real = -Inf,
    upper_limit::Real = Inf,
)
    return DAEStateDescriptor(
        String(name),
        kind,
        String(unit),
        Float64(nominal_scale),
        Float64(lower_limit),
        Float64(upper_limit),
    )
end

struct DAEEventSurfaceSpec
    id::String
    direction::Symbol    # :rising, :falling, :both
    priority::Int
end

function DAEEventSurfaceSpec(;
    id::AbstractString,
    direction::Symbol = :both,
    priority::Integer = 0,
)
    return DAEEventSurfaceSpec(String(id), direction, Int(priority))
end

struct ScheduledDAEEvent
    id::String
    time_s::Float64
    priority::Int
    apply!::Function     # (x::Vector{Float64}, y::Vector{Float64}, z::Vector{Float64}, t::Float64) -> Nothing
    payload_digest::String
end

ScheduledDAEEvent(id::String, time_s::Float64, priority::Int, apply!::Function) =
    ScheduledDAEEvent(id, time_s, priority, apply!, "")

function ScheduledDAEEvent(;
    id::AbstractString,
    time_s::Real,
    priority::Integer = 0,
    apply!::Function,
    payload_digest::AbstractString = "",
)
    return ScheduledDAEEvent(String(id), Float64(time_s), Int(priority), apply!, String(payload_digest))
end

struct DAEBlockTriplets
    fx_I::Vector{Int}
    fx_J::Vector{Int}
    fx_V::Vector{Float64}
    fy_I::Vector{Int}
    fy_J::Vector{Int}
    fy_V::Vector{Float64}
    gx_I::Vector{Int}
    gx_J::Vector{Int}
    gx_V::Vector{Float64}
    gy_I::Vector{Int}
    gy_J::Vector{Int}
    gy_V::Vector{Float64}
end

DAEBlockTriplets() = DAEBlockTriplets(
    Int[], Int[], Float64[],
    Int[], Int[], Float64[],
    Int[], Int[], Float64[],
    Int[], Int[], Float64[],
)

function Base.empty!(t::DAEBlockTriplets)
    empty!(t.fx_I); empty!(t.fx_J); empty!(t.fx_V)
    empty!(t.fy_I); empty!(t.fy_J); empty!(t.fy_V)
    empty!(t.gx_I); empty!(t.gx_J); empty!(t.gx_V)
    empty!(t.gy_I); empty!(t.gy_J); empty!(t.gy_V)
    return t
end

# ---------------------------------------------------------------------------
# Generic Model Interface (Default Fallbacks)
# ---------------------------------------------------------------------------

model_id(m::AbstractPhasorDAEModel)::String = error("model_id not implemented for $(typeof(m))")
state_inventory(m::AbstractPhasorDAEModel)::Vector{DAEStateDescriptor} = error("state_inventory not implemented for $(typeof(m))")
discrete_state_init(::AbstractPhasorDAEModel)::Vector{Float64} = Float64[]
event_surfaces(::AbstractPhasorDAEModel)::Vector{DAEEventSurfaceSpec} = DAEEventSurfaceSpec[]

function mass_triplets!(
    I,
    J,
    V,
    m::AbstractPhasorDAEModel,
    x_off::Int,
)
    nx = count(d -> d.kind === :differential, state_inventory(m))
    for k in 1:nx
        push!(I, x_off + k)
        push!(J, x_off + k)
        push!(V, 1.0)
    end
    return nothing
end

function residual!(
    fx,
    fy,
    m::AbstractPhasorDAEModel,
    x_local,
    y_local,
    z_local,
    x_global,
    y_global,
    t::Float64,
)
    error("residual! not implemented for $(typeof(m))")
end

function jacobian_triplets!(
    triplets::DAEBlockTriplets,
    m::AbstractPhasorDAEModel,
    x_off::Int,
    y_off::Int,
    x_local,
    y_local,
    z_local,
    x_global,
    y_global,
    t::Float64,
)
    error("jacobian_triplets! not implemented for $(typeof(m))")
end

function evaluate_event_surface(
    ::AbstractPhasorDAEModel,
    ::Int,
    x_local,
    y_local,
    z_local,
    x_global,
    y_global,
    t::Float64,
)::Float64
    return 1.0
end

function apply_event_transition!(
    ::AbstractPhasorDAEModel,
    ::Int,
    x_local,
    y_local,
    z_local,
    x_global,
    y_global,
    t::Float64,
)
    return nothing
end

function model_outputs(
    m::AbstractPhasorDAEModel,
    x_local::AbstractVector{Float64},
    y_local::AbstractVector{Float64},
    z_local::AbstractVector{Float64},
    x_global::AbstractVector{Float64},
    y_global::AbstractVector{Float64},
    t::Float64,
)
    return (id = model_id(m), time_s = t, x = copy(x_local), y = copy(y_local), z = copy(z_local))
end

# ---------------------------------------------------------------------------
# Built-In Reusable Compositional Primitives
# ---------------------------------------------------------------------------

"""
Lightweight dependency-free sparse coordinate (COO) matrix representation for
public DAE models and exported descriptor linearizations.
"""
struct SparseTripletMatrix
    nrows::Int
    ncols::Int
    I::Vector{Int}
    J::Vector{Int}
    V::Vector{Float64}
end

function sparse_triplet_matrix(A::AbstractMatrix{<:Real})::SparseTripletMatrix
    m, n = size(A)
    I = Int[]; J = Int[]; V = Float64[]
    @inbounds for j in 1:n
        for i in 1:m
            v = Float64(A[i, j])
            if v != 0.0
                push!(I, i); push!(J, j); push!(V, v)
            end
        end
    end
    return SparseTripletMatrix(m, n, I, J, V)
end

function _mul_add!(y::AbstractVector{Float64}, A::SparseTripletMatrix, x::AbstractVector{Float64})
    @inbounds for k in eachindex(A.V)
        y[A.I[k]] += A.V[k] * x[A.J[k]]
    end
    return y
end

"""
Coupled linear algebraic network constraint `A_y * y_local + A_x * x_global - b(t) = 0`.
Models pure algebraic network coupling (e.g. linearized KCL or shunt/load balance) cleanly.
"""
struct LinearAlgebraicConstraintModel <: AbstractPhasorDAEModel
    id::String
    state_names::Vector{String}
    A_y::SparseTripletMatrix
    A_x::SparseTripletMatrix
    b_const::Vector{Float64}
    b_step::Vector{Float64}
    step_time_s::Float64
end

function LinearAlgebraicConstraintModel(;
    id::AbstractString,
    state_names::AbstractVector{<:AbstractString},
    A_y::Union{SparseTripletMatrix,AbstractMatrix{<:Real}},
    A_x::Union{SparseTripletMatrix,AbstractMatrix{<:Real}} = SparseTripletMatrix(length(state_names), 0, Int[], Int[], Float64[]),
    b_const::AbstractVector{<:Real} = zeros(Float64, length(state_names)),
    b_step::AbstractVector{<:Real} = zeros(Float64, length(state_names)),
    step_time_s::Real = Inf,
)
    Ay_sp = A_y isa SparseTripletMatrix ? A_y : sparse_triplet_matrix(A_y)
    Ax_sp = A_x isa SparseTripletMatrix ? A_x : sparse_triplet_matrix(A_x)
    return LinearAlgebraicConstraintModel(
        String(id),
        String.(collect(state_names)),
        Ay_sp,
        Ax_sp,
        Float64.(collect(b_const)),
        Float64.(collect(b_step)),
        Float64(step_time_s),
    )
end

model_id(m::LinearAlgebraicConstraintModel) = m.id
state_inventory(m::LinearAlgebraicConstraintModel) = [
    DAEStateDescriptor(name = nm, kind = :algebraic, unit = "pu") for nm in m.state_names
]

function residual!(
    _fx,
    fy,
    m::LinearAlgebraicConstraintModel,
    _x_loc,
    y_loc,
    _z_loc,
    x_glob,
    _y_glob,
    t::Float64,
)
    ny = length(m.state_names)
    fill!(fy, 0.0)
    _mul_add!(fy, m.A_y, y_loc)
    if m.A_x.ncols > 0
        _mul_add!(fy, m.A_x, @view(x_glob[1:m.A_x.ncols]))
    end
    step_on = t >= m.step_time_s
    @inbounds for i in 1:ny
        fy[i] -= m.b_const[i] + (step_on ? m.b_step[i] : 0.0)
    end
    return nothing
end

function jacobian_triplets!(
    triplets::DAEBlockTriplets,
    m::LinearAlgebraicConstraintModel,
    _x_off::Int,
    y_off::Int,
    _x_loc,
    _y_loc,
    _z_loc,
    _x_glob,
    _y_glob,
    _t::Float64,
)
    for k in eachindex(m.A_y.V)
        push!(triplets.gy_I, y_off + m.A_y.I[k])
        push!(triplets.gy_J, y_off + m.A_y.J[k])
        push!(triplets.gy_V, m.A_y.V[k])
    end
    if m.A_x.ncols > 0
        for k in eachindex(m.A_x.V)
            push!(triplets.gx_I, y_off + m.A_x.I[k])
            push!(triplets.gx_J, m.A_x.J[k])
            push!(triplets.gx_V, m.A_x.V[k])
        end
    end
    return nothing
end

"""
First-order differential lag `T * dx/dt = K * u(t) - x` coupled to an algebraic
clamped output `y_out` with directed upper/lower anti-windup limit surfaces and
discrete mode state `z = [mode]` (`0.0 = free`, `+1.0 = upper_clamped`, `-1.0 = lower_clamped`).
"""
struct LimitedLagModel <: AbstractPhasorDAEModel
    id::String
    time_constant_s::Float64
    gain::Float64
    u_base::Float64
    u_step::Float64
    step_time_s::Float64
    lower_limit::Float64
    upper_limit::Float64
end

function LimitedLagModel(;
    id::AbstractString,
    time_constant_s::Real = 0.5,
    gain::Real = 1.0,
    u_base::Real = 0.0,
    u_step::Real = 1.0,
    step_time_s::Real = 0.1,
    lower_limit::Real = -1.0,
    upper_limit::Real = 1.0,
)
    return LimitedLagModel(
        String(id),
        Float64(time_constant_s),
        Float64(gain),
        Float64(u_base),
        Float64(u_step),
        Float64(step_time_s),
        Float64(lower_limit),
        Float64(upper_limit),
    )
end

model_id(m::LimitedLagModel) = m.id
state_inventory(m::LimitedLagModel) = [
    DAEStateDescriptor(name = "$(m.id).x", kind = :differential, unit = "pu", lower_limit = m.lower_limit, upper_limit = m.upper_limit),
    DAEStateDescriptor(name = "$(m.id).y", kind = :algebraic, unit = "pu", lower_limit = m.lower_limit, upper_limit = m.upper_limit),
]
discrete_state_init(::LimitedLagModel) = Float64[0.0]

function mass_triplets!(I, J, V, m::LimitedLagModel, x_off::Int)
    push!(I, x_off + 1); push!(J, x_off + 1); push!(V, m.time_constant_s)
    return nothing
end

_limited_lag_input(m::LimitedLagModel, t::Float64) = m.u_base + (t >= m.step_time_s ? m.u_step : 0.0)

function residual!(fx, fy, m::LimitedLagModel, x_loc, y_loc, z_loc, _xg, _yg, t::Float64)
    u = _limited_lag_input(m, t)
    mode = z_loc[1]
    if mode > 0.5
        # Upper clamped anti-windup
        fx[1] = 0.0
        fy[1] = y_loc[1] - m.upper_limit
    elseif mode < -0.5
        # Lower clamped anti-windup
        fx[1] = 0.0
        fy[1] = y_loc[1] - m.lower_limit
    else
        fx[1] = m.gain * u - x_loc[1]
        fy[1] = y_loc[1] - x_loc[1]
    end
    return nothing
end

function jacobian_triplets!(triplets::DAEBlockTriplets, m::LimitedLagModel, x_off::Int, y_off::Int, _xl, _yl, z_loc, _xg, _yg, _t::Float64)
    mode = z_loc[1]
    if mode > 0.5 || mode < -0.5
        # fx = 0, fy = y - limit
        push!(triplets.gy_I, y_off + 1); push!(triplets.gy_J, y_off + 1); push!(triplets.gy_V, 1.0)
    else
        push!(triplets.fx_I, x_off + 1); push!(triplets.fx_J, x_off + 1); push!(triplets.fx_V, -1.0)
        push!(triplets.gx_I, y_off + 1); push!(triplets.gx_J, x_off + 1); push!(triplets.gx_V, -1.0)
        push!(triplets.gy_I, y_off + 1); push!(triplets.gy_J, y_off + 1); push!(triplets.gy_V, 1.0)
    end
    return nothing
end

event_surfaces(m::LimitedLagModel) = [
    DAEEventSurfaceSpec(id = "$(m.id).hit_upper", direction = :rising, priority = 10),
    DAEEventSurfaceSpec(id = "$(m.id).hit_lower", direction = :falling, priority = 10),
    DAEEventSurfaceSpec(id = "$(m.id).release_upper", direction = :falling, priority = 11),
    DAEEventSurfaceSpec(id = "$(m.id).release_lower", direction = :rising, priority = 11),
]

function evaluate_event_surface(m::LimitedLagModel, sidx::Int, x_loc, _yl, z_loc, _xg, _yg, t::Float64)::Float64
    mode = z_loc[1]
    u = _limited_lag_input(m, t)
    if sidx == 1
        return mode == 0.0 ? (x_loc[1] - m.upper_limit) : -1.0
    elseif sidx == 2
        return mode == 0.0 ? (x_loc[1] - m.lower_limit) : 1.0
    elseif sidx == 3
        return mode > 0.5 ? (m.gain * u - m.upper_limit) : 1.0
    elseif sidx == 4
        return mode < -0.5 ? (m.gain * u - m.lower_limit) : -1.0
    end
    return 1.0
end

function apply_event_transition!(m::LimitedLagModel, sidx::Int, x_loc, y_loc, z_loc, _xg, _yg, _t::Float64)
    if sidx == 1 && z_loc[1] == 0.0
        z_loc[1] = 1.0
        x_loc[1] = m.upper_limit
        y_loc[1] = m.upper_limit
    elseif sidx == 2 && z_loc[1] == 0.0
        z_loc[1] = -1.0
        x_loc[1] = m.lower_limit
        y_loc[1] = m.lower_limit
    elseif sidx == 3 && z_loc[1] > 0.5
        z_loc[1] = 0.0
    elseif sidx == 4 && z_loc[1] < -0.5
        z_loc[1] = 0.0
    end
    return nothing
end

"""
Classical single-machine-infinite-bus (SMIB) nonlinear index-1 DAE model:
  d(delta)/dt = omega_s * (omega - 1)
  2 H * d(omega)/dt = P_m - P_e - D * (omega - 1)
  0 = P_e - (E_p * V_inf / X_eff(z)) * sin(delta)
where `z[1]` tracks fault/post-fault reactance multiplier (`1.0` normal, `>1.0` weakened/faulted).
"""
struct ClassicalSwingBusModel <: AbstractPhasorDAEModel
    id::String
    omega_s_rad_s::Float64
    h_s::Float64
    damping_pu::Float64
    p_mech_pu::Float64
    e_internal_pu::Float64
    v_inf_pu::Float64
    x_eq_pu::Float64
end

function ClassicalSwingBusModel(;
    id::AbstractString = "SMIB-1",
    frequency_hz::Real = 60.0,
    h_s::Real = 3.5,
    damping_pu::Real = 2.0,
    p_mech_pu::Real = 0.8,
    e_internal_pu::Real = 1.05,
    v_inf_pu::Real = 1.0,
    x_eq_pu::Real = 0.4,
)
    return ClassicalSwingBusModel(
        String(id),
        2.0 * pi * Float64(frequency_hz),
        Float64(h_s),
        Float64(damping_pu),
        Float64(p_mech_pu),
        Float64(e_internal_pu),
        Float64(v_inf_pu),
        Float64(x_eq_pu),
    )
end

model_id(m::ClassicalSwingBusModel) = m.id
state_inventory(m::ClassicalSwingBusModel) = [
    DAEStateDescriptor(name = "$(m.id).delta", kind = :differential, unit = "rad"),
    DAEStateDescriptor(name = "$(m.id).omega", kind = :differential, unit = "pu"),
    DAEStateDescriptor(name = "$(m.id).p_elec", kind = :algebraic, unit = "pu"),
]
discrete_state_init(::ClassicalSwingBusModel) = Float64[1.0] # reactance multiplier (1.0 normal; 1e6 bolted fault)

function mass_triplets!(I, J, V, m::ClassicalSwingBusModel, x_off::Int)
    push!(I, x_off + 1); push!(J, x_off + 1); push!(V, 1.0)
    push!(I, x_off + 2); push!(J, x_off + 2); push!(V, 2.0 * m.h_s)
    return nothing
end

function residual!(fx, fy, m::ClassicalSwingBusModel, x_loc, y_loc, z_loc, _xg, _yg, _t::Float64)
    delta = x_loc[1]
    omega = x_loc[2]
    pe = y_loc[1]
    x_eff = m.x_eq_pu * max(z_loc[1], 1.0e-9)
    p_max = (m.e_internal_pu * m.v_inf_pu) / x_eff
    fx[1] = m.omega_s_rad_s * (omega - 1.0)
    fx[2] = m.p_mech_pu - pe - m.damping_pu * (omega - 1.0)
    fy[1] = pe - p_max * sin(delta)
    return nothing
end

function jacobian_triplets!(triplets::DAEBlockTriplets, m::ClassicalSwingBusModel, x_off::Int, y_off::Int, x_loc, _yl, z_loc, _xg, _yg, _t::Float64)
    delta = x_loc[1]
    x_eff = m.x_eq_pu * max(z_loc[1], 1.0e-9)
    p_max = (m.e_internal_pu * m.v_inf_pu) / x_eff
    # df/dx
    push!(triplets.fx_I, x_off + 1); push!(triplets.fx_J, x_off + 2); push!(triplets.fx_V, m.omega_s_rad_s)
    push!(triplets.fx_I, x_off + 2); push!(triplets.fx_J, x_off + 2); push!(triplets.fx_V, -m.damping_pu)
    # df/dy
    push!(triplets.fy_I, x_off + 2); push!(triplets.fy_J, y_off + 1); push!(triplets.fy_V, -1.0)
    # dg/dx
    push!(triplets.gx_I, y_off + 1); push!(triplets.gx_J, x_off + 1); push!(triplets.gx_V, -p_max * cos(delta))
    # dg/dy
    push!(triplets.gy_I, y_off + 1); push!(triplets.gy_J, y_off + 1); push!(triplets.gy_V, 1.0)
    return nothing
end

# ---------------------------------------------------------------------------
# Problem, Settings, Checkpoint, Linearization & Result Contracts
# ---------------------------------------------------------------------------

struct PhasorDAESettings
    method::Symbol
    initial_step_s::Float64
    minimum_step_s::Float64
    maximum_step_s::Float64
    adaptive::Bool
    relative_tolerance::Float64
    absolute_tolerance::Float64
    newton_tolerance::Float64
    max_newton_iterations::Int
    max_rejected_steps::Int
    root_time_tolerance_s::Float64
    post_event_be_steps::Int
    jacobian_reuse_limit::Int
    max_steps::Int
end

function PhasorDAESettings(;
    method::Symbol = :implicit_trapezoidal,
    initial_step_s::Real = 0.005,
    minimum_step_s::Real = 1.0e-7,
    maximum_step_s::Real = 0.05,
    adaptive::Bool = true,
    relative_tolerance::Real = 1.0e-6,
    absolute_tolerance::Real = 1.0e-8,
    newton_tolerance::Real = 1.0e-10,
    max_newton_iterations::Integer = 20,
    max_rejected_steps::Integer = 64,
    root_time_tolerance_s::Real = 1.0e-9,
    post_event_be_steps::Integer = 2,
    jacobian_reuse_limit::Integer = 4,
    max_steps::Integer = 200_000,
)
    return PhasorDAESettings(
        method,
        Float64(initial_step_s),
        Float64(minimum_step_s),
        Float64(maximum_step_s),
        Bool(adaptive),
        Float64(relative_tolerance),
        Float64(absolute_tolerance),
        Float64(newton_tolerance),
        Int(max_newton_iterations),
        Int(max_rejected_steps),
        Float64(root_time_tolerance_s),
        Int(post_event_be_steps),
        Int(jacobian_reuse_limit),
        Int(max_steps),
    )
end

struct PhasorDAEProblem
    revision::String
    models::Vector{AbstractPhasorDAEModel}
    t_start_s::Float64
    t_stop_s::Float64
    x0::Vector{Float64}
    y0::Vector{Float64}
    z0::Vector{Float64}
    scheduled_events::Vector{ScheduledDAEEvent}
    settings::PhasorDAESettings
    dependency_signature::String
end

function assemble_dae_layout(models::AbstractVector{<:AbstractPhasorDAEModel})
    x_names = String[]
    y_names = String[]
    x_scales = Float64[]
    y_scales = Float64[]
    x_ranges = UnitRange{Int}[]
    y_ranges = UnitRange{Int}[]
    z_ranges = UnitRange{Int}[]
    x_cur = 0
    y_cur = 0
    z_cur = 0
    for m in models
        inv = state_inventory(m)
        nx = 0
        ny = 0
        for d in inv
            if d.kind === :differential
                nx += 1
                push!(x_names, d.name)
                push!(x_scales, d.nominal_scale)
            elseif d.kind === :algebraic
                ny += 1
                push!(y_names, d.name)
                push!(y_scales, d.nominal_scale)
            else
                throw(ArgumentError("unsupported state descriptor kind $(d.kind) in model $(model_id(m))"))
            end
        end
        nz = length(discrete_state_init(m))
        push!(x_ranges, (x_cur + 1):(x_cur + nx))
        push!(y_ranges, (y_cur + 1):(y_cur + ny))
        push!(z_ranges, (z_cur + 1):(z_cur + nz))
        x_cur += nx
        y_cur += ny
        z_cur += nz
    end
    return (
        nx = x_cur,
        ny = y_cur,
        nz = z_cur,
        x_names = x_names,
        y_names = y_names,
        x_scales = x_scales,
        y_scales = y_scales,
        x_ranges = x_ranges,
        y_ranges = y_ranges,
        z_ranges = z_ranges,
    )
end

function PhasorDAEProblem(;
    revision::AbstractString,
    models::AbstractVector{<:AbstractPhasorDAEModel},
    t_start_s::Real = 0.0,
    t_stop_s::Real = 1.0,
    x0::AbstractVector{<:Real},
    y0::AbstractVector{<:Real},
    z0::Union{Nothing,AbstractVector{<:Real}} = nothing,
    scheduled_events::AbstractVector{ScheduledDAEEvent} = ScheduledDAEEvent[],
    settings::PhasorDAESettings = PhasorDAESettings(),
    dependency_signature::AbstractString = "",
)
    mvec = AbstractPhasorDAEModel[m for m in models]
    z_init = if z0 === nothing
        vcat((discrete_state_init(m) for m in mvec)...)
    else
        Float64.(collect(z0))
    end
    return PhasorDAEProblem(
        String(revision),
        mvec,
        Float64(t_start_s),
        Float64(t_stop_s),
        Float64.(collect(x0)),
        Float64.(collect(y0)),
        Float64.(z_init),
        collect(ScheduledDAEEvent, scheduled_events),
        settings,
        String(dependency_signature),
    )
end

struct PhasorDAEEventRecord
    time_s::Float64
    kind::Symbol         # :scheduled or :root
    id::String
    priority::Int
end

struct PhasorDAECheckpoint
    schema::String
    problem_signature::String
    time_s::Float64
    step_s::Float64
    x::Vector{Float64}
    y::Vector{Float64}
    z::Vector{Float64}
    f_prev::Vector{Float64}
    xdot_prev::Vector{Float64}
    h_prev::Float64
    has_prev_deriv::Bool
    post_event_be_remaining::Int
    next_scheduled_idx::Int
    accepted_steps::Int
    rejected_steps::Int
    digest_sha256::String
end

struct PhasorDAEDiagnostics
    accepted_steps::Int
    rejected_steps::Int
    newton_iterations::Int
    residual_evaluations::Int
    jacobian_evaluations::Int
    factorization_count::Int
    factorization_reuse_count::Int
    root_evaluations::Int
    localized_roots::Int
    scheduled_events_applied::Int
    consistency_solves::Int
    min_step_s::Float64
    max_step_s::Float64
    max_residual_norm::Float64
end

struct PhasorDAEResult
    revision::String
    problem_signature::String
    dependency_signature::String
    output_digest::String
    status::Symbol       # :converged, :failed, :algebraic_jacobian_singular, :step_underflow, :max_steps
    failure_message::String
    method::Symbol
    x_names::Vector{String}
    y_names::Vector{String}
    time_s::Vector{Float64}
    x_history::Matrix{Float64}
    y_history::Matrix{Float64}
    z_history::Matrix{Float64}
    events::Vector{PhasorDAEEventRecord}
    diagnostics::PhasorDAEDiagnostics
    checkpoint::Union{Nothing,PhasorDAECheckpoint}
end

struct PhasorDAELinearization
    problem_signature::String
    time_s::Float64
    x_names::Vector{String}
    y_names::Vector{String}
    M::SparseTripletMatrix
    A_fx::SparseTripletMatrix
    B_fy::SparseTripletMatrix
    C_gx::SparseTripletMatrix
    D_gy::SparseTripletMatrix
    index_one_nonsingular::Bool
    gy_condition_estimate::Float64
    A_reduced::Matrix{Float64}
end

struct PhasorDAEBatchResult
    scenario_revisions::Vector{String}
    results::Vector{PhasorDAEResult}
    all_converged::Bool
    batch_digest_sha256::String
end

# ---------------------------------------------------------------------------
# Streaming Binary SHA-256 Signatures, Validation & Integrity
# ---------------------------------------------------------------------------

function _h_u64!(ctx, buf::Vector{UInt8}, x::UInt64)
    @inbounds for i in 1:8
        buf[i] = UInt8((x >> (8 * (i - 1))) & 0xff)
    end
    SHA.update!(ctx, buf)
    return nothing
end

@inline _h_f64!(ctx, buf::Vector{UInt8}, x::Float64) = _h_u64!(ctx, buf, reinterpret(UInt64, iszero(x) ? 0.0 : x))

function _h_str!(ctx, buf::Vector{UInt8}, s::AbstractString)
    cu = codeunits(String(s))
    _h_u64!(ctx, buf, UInt64(length(cu)))
    SHA.update!(ctx, cu)
    return nothing
end

function _h_vec!(ctx, buf::Vector{UInt8}, v::AbstractVector{Float64})
    _h_u64!(ctx, buf, UInt64(length(v)))
    @inbounds for x in v
        _h_f64!(ctx, buf, x)
    end
    return nothing
end

function _h_model_value!(ctx, buf::Vector{UInt8}, v)
    if v isa Float64
        _h_f64!(ctx, buf, v)
    elseif v isa Real
        _h_f64!(ctx, buf, Float64(v))
    elseif v isa AbstractString
        _h_str!(ctx, buf, v)
    elseif v isa Symbol
        _h_str!(ctx, buf, String(v))
    elseif v isa SparseTripletMatrix
        _h_u64!(ctx, buf, UInt64(v.nrows))
        _h_u64!(ctx, buf, UInt64(v.ncols))
        _h_u64!(ctx, buf, UInt64(length(v.V)))
        for ci in v.I
            _h_u64!(ctx, buf, UInt64(ci))
        end
        for ri in v.J
            _h_u64!(ctx, buf, UInt64(ri))
        end
        for val in v.V
            _h_f64!(ctx, buf, val)
        end
    elseif v isa AbstractArray
        _h_u64!(ctx, buf, UInt64(length(v)))
        for elem in v
            _h_model_value!(ctx, buf, elem)
        end
    elseif v isa Tuple
        _h_u64!(ctx, buf, UInt64(length(v)))
        for elem in v
            _h_model_value!(ctx, buf, elem)
        end
    elseif v === nothing
        _h_u64!(ctx, buf, UInt64(0))
    elseif v isa Type || v isa Module
        _h_str!(ctx, buf, string(v))
    else
        T = typeof(v)
        _h_str!(ctx, buf, string(T))
        for fn in fieldnames(T)
            if isdefined(v, fn)
                _h_str!(ctx, buf, String(fn))
                _h_model_value!(ctx, buf, getfield(v, fn))
            end
        end
    end
    return nothing
end

function dae_problem_signature(p::PhasorDAEProblem)::String
    ctx = SHA.SHA2_256_CTX()
    buf = Vector{UInt8}(undef, 8)
    _h_str!(ctx, buf, "aimora.phasor_dae_problem.v1")
    _h_str!(ctx, buf, string(PHASOR_DAE_CONTRACT_VERSION))
    _h_str!(ctx, buf, p.revision)
    _h_str!(ctx, buf, p.dependency_signature)
    _h_f64!(ctx, buf, p.t_start_s)
    _h_f64!(ctx, buf, p.t_stop_s)
    _h_vec!(ctx, buf, p.x0)
    _h_vec!(ctx, buf, p.y0)
    _h_vec!(ctx, buf, p.z0)
    _h_u64!(ctx, buf, UInt64(length(p.models)))
    for m in p.models
        _h_str!(ctx, buf, model_id(m))
        _h_str!(ctx, buf, string(typeof(m)))
        for fn in fieldnames(typeof(m))
            _h_str!(ctx, buf, String(fn))
            _h_model_value!(ctx, buf, getfield(m, fn))
        end
        for d in state_inventory(m)
            _h_str!(ctx, buf, d.name)
            _h_str!(ctx, buf, String(d.kind))
            _h_str!(ctx, buf, d.unit)
            _h_f64!(ctx, buf, d.nominal_scale)
            _h_f64!(ctx, buf, d.lower_limit)
            _h_f64!(ctx, buf, d.upper_limit)
        end
    end
    _h_u64!(ctx, buf, UInt64(length(p.scheduled_events)))
    for ev in p.scheduled_events
        _h_str!(ctx, buf, ev.id)
        _h_f64!(ctx, buf, ev.time_s)
        _h_u64!(ctx, buf, reinterpret(UInt64, Int64(ev.priority)))
        _h_str!(ctx, buf, ev.payload_digest)
        # Hash apply! closure type and captured parameters so mutating target/MW
        # with unchanged ID/time/priority/revision strictly invalidates checkpoints.
        _h_model_value!(ctx, buf, ev.apply!)
    end
    st = p.settings
    _h_str!(ctx, buf, String(st.method))
    _h_f64!(ctx, buf, st.initial_step_s)
    _h_f64!(ctx, buf, st.minimum_step_s)
    _h_f64!(ctx, buf, st.maximum_step_s)
    _h_u64!(ctx, buf, st.adaptive ? UInt64(1) : UInt64(0))
    _h_f64!(ctx, buf, st.relative_tolerance)
    _h_f64!(ctx, buf, st.absolute_tolerance)
    _h_f64!(ctx, buf, st.newton_tolerance)
    _h_u64!(ctx, buf, UInt64(st.max_newton_iterations))
    _h_u64!(ctx, buf, UInt64(st.max_rejected_steps))
    _h_f64!(ctx, buf, st.root_time_tolerance_s)
    _h_u64!(ctx, buf, UInt64(st.post_event_be_steps))
    _h_u64!(ctx, buf, UInt64(st.jacobian_reuse_limit))
    _h_u64!(ctx, buf, UInt64(st.max_steps))
    return bytes2hex(SHA.digest!(ctx))
end

function compute_checkpoint_digest(cp::PhasorDAECheckpoint)::String
    ctx = SHA.SHA2_256_CTX()
    buf = Vector{UInt8}(undef, 8)
    _h_str!(ctx, buf, cp.schema)
    _h_str!(ctx, buf, cp.problem_signature)
    _h_f64!(ctx, buf, cp.time_s)
    _h_f64!(ctx, buf, cp.step_s)
    _h_vec!(ctx, buf, cp.x)
    _h_vec!(ctx, buf, cp.y)
    _h_vec!(ctx, buf, cp.z)
    _h_vec!(ctx, buf, cp.f_prev)
    _h_vec!(ctx, buf, cp.xdot_prev)
    _h_f64!(ctx, buf, isfinite(cp.h_prev) ? cp.h_prev : -1.0)
    _h_u64!(ctx, buf, cp.has_prev_deriv ? UInt64(1) : UInt64(0))
    _h_u64!(ctx, buf, UInt64(cp.post_event_be_remaining))
    _h_u64!(ctx, buf, UInt64(cp.next_scheduled_idx))
    _h_u64!(ctx, buf, UInt64(cp.accepted_steps))
    _h_u64!(ctx, buf, UInt64(cp.rejected_steps))
    return bytes2hex(SHA.digest!(ctx))
end

verify_dae_checkpoint(cp::PhasorDAECheckpoint)::Bool = cp.digest_sha256 == compute_checkpoint_digest(cp)

function dae_result_digest(r::PhasorDAEResult)::String
    ctx = SHA.SHA2_256_CTX()
    buf = Vector{UInt8}(undef, 8)
    _h_str!(ctx, buf, "aimora.phasor_dae_result.v1")
    _h_str!(ctx, buf, r.revision)
    _h_str!(ctx, buf, r.problem_signature)
    _h_str!(ctx, buf, r.dependency_signature)
    _h_str!(ctx, buf, String(r.status))
    _h_str!(ctx, buf, String(r.method))
    _h_vec!(ctx, buf, r.time_s)
    _h_vec!(ctx, buf, vec(r.x_history))
    _h_vec!(ctx, buf, vec(r.y_history))
    _h_vec!(ctx, buf, vec(r.z_history))
    _h_u64!(ctx, buf, UInt64(length(r.events)))
    for ev in r.events
        _h_f64!(ctx, buf, ev.time_s)
        _h_str!(ctx, buf, String(ev.kind))
        _h_str!(ctx, buf, ev.id)
    end
    return bytes2hex(SHA.digest!(ctx))
end

intact(r::PhasorDAEResult)::Bool = r.output_digest == dae_result_digest(r)
current_result(p::PhasorDAEProblem, r::PhasorDAEResult)::Bool = intact(r) && r.problem_signature == dae_problem_signature(p)

function validate_dae_problem(p::PhasorDAEProblem)::Vector{String}
    errors = String[]
    isempty(strip(p.revision)) && push!(errors, "problem revision must be non-empty")
    isempty(p.models) && push!(errors, "at least one AbstractPhasorDAEModel is required")
    if !isfinite(p.t_start_s) || !isfinite(p.t_stop_s) || p.t_stop_s < p.t_start_s
        push!(errors, "time interval must be finite with t_stop_s >= t_start_s")
    end
    seen_ids = Set{String}()
    for m in p.models
        mid = model_id(m)
        if isempty(strip(mid))
            push!(errors, "model_id must be non-empty")
        elseif mid in seen_ids
            push!(errors, "duplicate model_id: $mid")
        else
            push!(seen_ids, mid)
        end
        for es in event_surfaces(m)
            es.direction in SUPPORTED_EVENT_DIRECTIONS ||
                push!(errors, "unsupported event surface direction $(es.direction) in $(mid)")
        end
    end
    layout = assemble_dae_layout(p.models)
    length(p.x0) == layout.nx || push!(errors, "x0 length ($(length(p.x0))) != differential state count ($(layout.nx))")
    length(p.y0) == layout.ny || push!(errors, "y0 length ($(length(p.y0))) != algebraic state count ($(layout.ny))")
    length(p.z0) == layout.nz || push!(errors, "z0 length ($(length(p.z0))) != discrete state count ($(layout.nz))")
    all(isfinite, p.x0) || push!(errors, "x0 contains non-finite values")
    all(isfinite, p.y0) || push!(errors, "y0 contains non-finite values")
    all(isfinite, p.z0) || push!(errors, "z0 contains non-finite values")
    for s in layout.x_scales
        (isfinite(s) && s > 0.0) || push!(errors, "differential nominal_scale must be finite and positive")
    end
    for s in layout.y_scales
        (isfinite(s) && s > 0.0) || push!(errors, "algebraic nominal_scale must be finite and positive")
    end

    st = p.settings
    st.method in SUPPORTED_DAE_METHODS || push!(errors, "unsupported DAE method: $(st.method)")
    if !(isfinite(st.minimum_step_s) && isfinite(st.initial_step_s) && isfinite(st.maximum_step_s) &&
         0.0 < st.minimum_step_s <= st.initial_step_s <= st.maximum_step_s)
        push!(errors, "step bounds must satisfy 0 < minimum_step_s <= initial_step_s <= maximum_step_s")
    end
    (isfinite(st.relative_tolerance) && st.relative_tolerance > 0.0) || push!(errors, "relative_tolerance must be positive")
    (isfinite(st.absolute_tolerance) && st.absolute_tolerance > 0.0) || push!(errors, "absolute_tolerance must be positive")
    (isfinite(st.newton_tolerance) && st.newton_tolerance > 0.0) || push!(errors, "newton_tolerance must be positive")
    st.max_newton_iterations >= 1 || push!(errors, "max_newton_iterations must be >= 1")
    st.max_rejected_steps >= 1 || push!(errors, "max_rejected_steps must be >= 1")
    (isfinite(st.root_time_tolerance_s) && st.root_time_tolerance_s > 0.0) || push!(errors, "root_time_tolerance_s must be positive")
    st.post_event_be_steps >= 0 || push!(errors, "post_event_be_steps must be >= 0")
    st.max_steps >= 1 || push!(errors, "max_steps must be >= 1")
    return errors
end

# ---------------------------------------------------------------------------
# Public Solver Dispatch Hooks
# ---------------------------------------------------------------------------

function _execute_phasor_dae(
    ::AbstractAIMORASolverBackend,
    ::PhasorDAEProblem;
    checkpoint::Union{Nothing,PhasorDAECheckpoint} = nothing,
    stop_after_time_s::Union{Nothing,Float64} = nothing,
)
    return SolverUnavailableResult(
        :run_phasor_dae,
        :phasor_dae_kernel,
        :open_core,
        "Activate a solver backend supporting :phasor_dae_kernel to execute phasor DAE simulations.",
    )
end

function _execute_linearize_phasor_dae(
    ::AbstractAIMORASolverBackend,
    ::PhasorDAEProblem,
    ::Float64,
    ::Vector{Float64},
    ::Vector{Float64},
    ::Vector{Float64},
)
    return SolverUnavailableResult(
        :linearize_phasor_dae,
        :phasor_dae_kernel,
        :open_core,
        "Activate a solver backend supporting :phasor_dae_kernel to linearize phasor DAE models.",
    )
end

function run_phasor_dae(
    p::PhasorDAEProblem;
    checkpoint::Union{Nothing,PhasorDAECheckpoint} = nothing,
    stop_after_time_s::Union{Nothing,Real} = nothing,
)
    errors = validate_dae_problem(p)
    isempty(errors) || throw(ArgumentError("invalid PhasorDAEProblem: " * join(errors, "; ")))
    if checkpoint !== nothing
        verify_dae_checkpoint(checkpoint) || throw(ArgumentError("checkpoint failed SHA-256 integrity verification"))
        checkpoint.problem_signature == dae_problem_signature(p) ||
            throw(ArgumentError("checkpoint problem_signature does not match target PhasorDAEProblem"))
    end
    if !solver_available()
        return SolverUnavailableResult(
            :run_phasor_dae,
            :phasor_dae_kernel,
            :open_core,
            "No active solver backend is loaded; call AIMORA.activate_solver! before running phasor DAE simulations.",
        )
    end
    stop_t = stop_after_time_s === nothing ? nothing : Float64(stop_after_time_s)
    return _execute_phasor_dae(active_solver_backend(), p; checkpoint = checkpoint, stop_after_time_s = stop_t)
end

function linearize_phasor_dae(
    p::PhasorDAEProblem;
    time_s::Real = p.t_start_s,
    x::AbstractVector{<:Real} = p.x0,
    y::AbstractVector{<:Real} = p.y0,
    z::AbstractVector{<:Real} = p.z0,
)
    errors = validate_dae_problem(p)
    isempty(errors) || throw(ArgumentError("invalid PhasorDAEProblem: " * join(errors, "; ")))
    if !solver_available()
        return SolverUnavailableResult(
            :linearize_phasor_dae,
            :phasor_dae_kernel,
            :open_core,
            "No active solver backend is loaded; call AIMORA.activate_solver! before linearizing phasor DAE models.",
        )
    end
    return _execute_linearize_phasor_dae(
        active_solver_backend(),
        p,
        Float64(time_s),
        Float64.(collect(x)),
        Float64.(collect(y)),
        Float64.(collect(z)),
    )
end

function run_phasor_dae_batch(problems::AbstractVector{PhasorDAEProblem})
    isempty(problems) && throw(ArgumentError("run_phasor_dae_batch requires at least one PhasorDAEProblem"))
    if !solver_available()
        return SolverUnavailableResult(
            :run_phasor_dae_batch,
            :phasor_dae_kernel,
            :open_core,
            "No active solver backend is loaded; call AIMORA.activate_solver! before running phasor DAE batches.",
        )
    end
    # Execute deterministically with isolated per-scenario runtime state
    revs = [p.revision for p in problems]
    results = Vector{PhasorDAEResult}(undef, length(problems))
    for i in eachindex(problems)
        results[i] = run_phasor_dae(problems[i])
    end
    ctx = SHA.SHA2_256_CTX()
    buf = Vector{UInt8}(undef, 8)
    _h_str!(ctx, buf, "aimora.phasor_dae_batch.v1")
    for r in results
        _h_str!(ctx, buf, r.output_digest)
    end
    return PhasorDAEBatchResult(
        revs,
        results,
        all(r -> r.status === :converged, results),
        bytes2hex(SHA.digest!(ctx)),
    )
end

end
