module CompanionBoundary

import ..AIMORA: _COMPANION_BOUNDARY_ACTIVE, require_solver, solver_available

export series_rl_companion,
       series_rlc_companion,
       capacitor_companion,
       series_rl_backward_euler_companion,
       series_rlc_backward_euler_companion,
       capacitor_backward_euler_companion,
       packed_symmetric_index,
       qyqtr!,
       qyqtr,
       banmul!,
       banmul,
       bandel!,
       bandel,
       breqiv_modal_transform!,
       breqiv_modal_transform,
       breqiv_branch_constants,
       breqiv_initial_injection,
       breqiv_branch_set!,
       BreqivBranchRecord,
       BreqivBranchSetState,
       breqiv_branch_state_from_arrays,
       breqiv_branch_state!,
       write_breqiv_branch_state!,
       fdcinj_branch_state!,
       modal_current_to_phase!,
       PASTMachineHistoryState,
       past_machine_history_state,
       past_machine_history_update!,
       past_stator_history,
       past_rotor_pair_history,
       past_rotor_history,
       past_mechanical_backoff!,
       past_mechanical_matrix_update!,
       past_accumulate_saturable_offsets,
       past_saturable_admittance_offset!,
       past_internal_stator_history,
       past_delta_admittance_terms

"""Zero-size static dispatch token extended by an activated solver backend."""
struct _CompanionDispatch end

@inline function _require_companion_solver()
    solver_available() || require_solver()
    _COMPANION_BOUNDARY_ACTIVE[] || throw(ArgumentError(
        "the active AIMORA solver backend does not advertise optional :companion_boundary support",
    ))
    return nothing
end

_unimplemented_companion(name::Symbol) =
    throw(ArgumentError("the active AIMORA solver backend does not implement CompanionBoundary.$(name)"))

mutable struct BreqivBranchRecord
    r::Float64
    l::Float64
    c::Float64
    rl::Float64
    azr::Float64
    ac1::Float64
    azi::Float64
    a2::Float64
end

BreqivBranchRecord(r::Float64, l::Float64, c::Float64, rl::Float64) =
    BreqivBranchRecord(r, l, c, rl, 0.0, 0.0, 0.0, 0.0)

mutable struct BreqivBranchSetState
    zero::Vector{BreqivBranchRecord}
    positive::Vector{BreqivBranchRecord}
    zero_history::Matrix{Float64}
    positive_history::Array{Float64,3}
    modal::Vector{Float64}
    modal_current::Vector{Float64}
    start_isfd::Int
    start_ibf::Int
    ikf::Int
    isfd::Int
    ibf::Int
end

Base.@kwdef mutable struct PASTMachineHistoryState
    stator_history::Vector{Float64} = zeros(3)
    rotor_history::Vector{Float64} = zeros(4)
    internal_stator_history::Vector{Float64} = zeros(5)
    histq::Vector{Float64} = Float64[]
    shp::Vector{Float64} = Float64[]
    elp::Vector{Float64} = Float64[]
    saturable_ap1::Float64 = 0.0
    saturable_ap2::Float64 = 0.0
    mechanical_iht::Int = 0
    mechanical_ivk::Int = 0
    mechanical_matrix_start::Int = 0
    mechanical_history_start::Int = 0
    mechanical_source_start::Int = 0
    past_state_updated::Bool = false
    stator_history_mutated::Bool = false
    rotor_history_mutated::Bool = false
    internal_stator_history_mutated::Bool = false
    mechanical_backoff_mutated::Bool = false
    mechanical_matrix_mutated::Bool = false
    saturable_offsets_mutated::Bool = false
    saturable_admittance_mutated::Bool = false
end

function _past_float_vector(values)
    return Float64[Float64(value) for value in values]
end

function past_machine_history_state(;
    stator_history = zeros(3),
    rotor_history = zeros(4),
    internal_stator_history = zeros(5),
    histq = Float64[],
    shp = Float64[],
    elp = Float64[],
)
    return PASTMachineHistoryState(
        stator_history = _past_float_vector(stator_history),
        rotor_history = _past_float_vector(rotor_history),
        internal_stator_history = _past_float_vector(internal_stator_history),
        histq = _past_float_vector(histq),
        shp = _past_float_vector(shp),
        elp = _past_float_vector(elp),
    )
end

# ---------------------------------------------------------------------------
# Typed solver boundary stubs (backend extensions specialize on `_CompanionDispatch`)
# ---------------------------------------------------------------------------

_series_rl_companion(::Any, r, l, i_prev, v_prev, dt) =
    _unimplemented_companion(:series_rl_companion)
@inline function series_rl_companion(
    r::Float64, l::Float64, i_prev::Float64, v_prev::Float64, dt::Float64,
)
    _require_companion_solver()
    return _series_rl_companion(_CompanionDispatch(), r, l, i_prev, v_prev, dt)
end

_series_rlc_companion(::Any, r, l, c, i_prev, inductor_voltage_prev, capacitor_voltage_prev, dt) =
    _unimplemented_companion(:series_rlc_companion)
@inline function series_rlc_companion(
    r::Float64,
    l::Float64,
    c::Float64,
    i_prev::Float64,
    inductor_voltage_prev::Float64,
    capacitor_voltage_prev::Float64,
    dt::Float64,
)
    _require_companion_solver()
    return _series_rlc_companion(
        _CompanionDispatch(), r, l, c, i_prev, inductor_voltage_prev, capacitor_voltage_prev, dt,
    )
end

_capacitor_companion(::Any, c, i_prev, v_prev, dt) =
    _unimplemented_companion(:capacitor_companion)
@inline function capacitor_companion(
    c::Float64, i_prev::Float64, v_prev::Float64, dt::Float64,
)
    _require_companion_solver()
    return _capacitor_companion(_CompanionDispatch(), c, i_prev, v_prev, dt)
end

_series_rl_backward_euler_companion(::Any, r, l, i_prev, dt) =
    _unimplemented_companion(:series_rl_backward_euler_companion)
@inline function series_rl_backward_euler_companion(
    r::Float64, l::Float64, i_prev::Float64, dt::Float64,
)
    _require_companion_solver()
    return _series_rl_backward_euler_companion(_CompanionDispatch(), r, l, i_prev, dt)
end

_series_rlc_backward_euler_companion(::Any, r, l, c, i_prev, capacitor_voltage_prev, dt) =
    _unimplemented_companion(:series_rlc_backward_euler_companion)
@inline function series_rlc_backward_euler_companion(
    r::Float64,
    l::Float64,
    c::Float64,
    i_prev::Float64,
    capacitor_voltage_prev::Float64,
    dt::Float64,
)
    _require_companion_solver()
    return _series_rlc_backward_euler_companion(
        _CompanionDispatch(), r, l, c, i_prev, capacitor_voltage_prev, dt,
    )
end

_capacitor_backward_euler_companion(::Any, c, v_prev, dt) =
    _unimplemented_companion(:capacitor_backward_euler_companion)
@inline function capacitor_backward_euler_companion(
    c::Float64, v_prev::Float64, dt::Float64,
)
    _require_companion_solver()
    return _capacitor_backward_euler_companion(_CompanionDispatch(), c, v_prev, dt)
end

_breqiv_modal_transform!(::Any, modal, phase_voltage) =
    _unimplemented_companion(:breqiv_modal_transform!)
@inline function breqiv_modal_transform!(
    modal::AbstractVector{Float64}, phase_voltage::AbstractVector{Float64},
)
    _require_companion_solver()
    return _breqiv_modal_transform!(_CompanionDispatch(), modal, phase_voltage)
end

_breqiv_modal_transform(::Any, phase_voltage) =
    _unimplemented_companion(:breqiv_modal_transform)
@inline function breqiv_modal_transform(phase_voltage::AbstractVector{Float64})
    _require_companion_solver()
    return _breqiv_modal_transform(_CompanionDispatch(), phase_voltage)
end

_breqiv_branch_constants(::Any, r, l, c, rl, delta2) =
    _unimplemented_companion(:breqiv_branch_constants)
@inline function breqiv_branch_constants(
    r::Float64, l::Float64, c::Float64, rl::Float64, delta2::Float64,
)
    _require_companion_solver()
    return _breqiv_branch_constants(_CompanionDispatch(), r, l, c, rl, delta2)
end

_breqiv_initial_injection(::Any, previous_history, azr, modal_voltage) =
    _unimplemented_companion(:breqiv_initial_injection)
@inline function breqiv_initial_injection(
    previous_history::Float64, azr::Float64, modal_voltage::Float64,
)
    _require_companion_solver()
    return _breqiv_initial_injection(_CompanionDispatch(), previous_history, azr, modal_voltage)
end

_breqiv_branch_set!(::Any, rmfd, cikfd, imfd, phase_voltage, ikf, isfd, ibf, delta2) =
    _unimplemented_companion(:breqiv_branch_set!)
@inline function breqiv_branch_set!(
    rmfd::AbstractVector{Float64},
    cikfd::AbstractVector{Float64},
    imfd::AbstractVector{<:Integer},
    phase_voltage::AbstractVector{Float64},
    ikf::Int,
    isfd::Int,
    ibf::Int,
    delta2::Float64,
)
    _require_companion_solver()
    return _breqiv_branch_set!(
        _CompanionDispatch(), rmfd, cikfd, imfd, phase_voltage, ikf, isfd, ibf, delta2,
    )
end

_breqiv_branch_set!(::Any, rmfd, cikfd, imfd, phase_voltage, ikf, isfd, ibf, delta2, modal) =
    _unimplemented_companion(:breqiv_branch_set!)
@inline function breqiv_branch_set!(
    rmfd::AbstractVector{Float64},
    cikfd::AbstractVector{Float64},
    imfd::AbstractVector{<:Integer},
    phase_voltage::AbstractVector{Float64},
    ikf::Int,
    isfd::Int,
    ibf::Int,
    delta2::Float64,
    modal::AbstractVector{Float64},
)
    _require_companion_solver()
    return _breqiv_branch_set!(
        _CompanionDispatch(), rmfd, cikfd, imfd, phase_voltage, ikf, isfd, ibf, delta2, modal,
    )
end

_breqiv_branch_state_from_arrays(::Any, rmfd, cikfd, imfd, nph, ikf, isfd, ibf) =
    _unimplemented_companion(:breqiv_branch_state_from_arrays)
@inline function breqiv_branch_state_from_arrays(
    rmfd::AbstractVector{Float64},
    cikfd::AbstractVector{Float64},
    imfd::AbstractVector{<:Integer},
    nph::Int,
    ikf::Int,
    isfd::Int,
    ibf::Int,
)
    _require_companion_solver()
    return _breqiv_branch_state_from_arrays(
        _CompanionDispatch(), rmfd, cikfd, imfd, nph, ikf, isfd, ibf,
    )
end

_breqiv_branch_state!(::Any, state, phase_voltage, delta2) =
    _unimplemented_companion(:breqiv_branch_state!)
@inline function breqiv_branch_state!(
    state::BreqivBranchSetState, phase_voltage::AbstractVector{Float64}, delta2::Float64,
)
    _require_companion_solver()
    return _breqiv_branch_state!(_CompanionDispatch(), state, phase_voltage, delta2)
end

_write_breqiv_branch_state!(::Any, rmfd, cikfd, state) =
    _unimplemented_companion(:write_breqiv_branch_state!)
@inline function write_breqiv_branch_state!(
    rmfd::AbstractVector{Float64}, cikfd::AbstractVector{Float64}, state::BreqivBranchSetState,
)
    _require_companion_solver()
    return _write_breqiv_branch_state!(_CompanionDispatch(), rmfd, cikfd, state)
end

_modal_current_to_phase!(::Any, phase_current, modal_current) =
    _unimplemented_companion(:modal_current_to_phase!)
@inline function modal_current_to_phase!(
    phase_current::AbstractVector{Float64}, modal_current::AbstractVector{Float64},
)
    _require_companion_solver()
    return _modal_current_to_phase!(_CompanionDispatch(), phase_current, modal_current)
end

_fdcinj_branch_state!(::Any, phase_current, state, phase_voltage) =
    _unimplemented_companion(:fdcinj_branch_state!)
@inline function fdcinj_branch_state!(
    phase_current::AbstractVector{Float64},
    state::BreqivBranchSetState,
    phase_voltage::AbstractVector{Float64},
)
    _require_companion_solver()
    return _fdcinj_branch_state!(_CompanionDispatch(), phase_current, state, phase_voltage)
end

_fdcinj_branch_state!(::Any, state, phase_voltage) =
    _unimplemented_companion(:fdcinj_branch_state!)
@inline function fdcinj_branch_state!(
    state::BreqivBranchSetState, phase_voltage::AbstractVector{Float64},
)
    _require_companion_solver()
    return _fdcinj_branch_state!(_CompanionDispatch(), state, phase_voltage)
end

_past_stator_history(::Any, v1, v2, v3, c1, c2, c3, a1, a2) =
    _unimplemented_companion(:past_stator_history)
@inline function past_stator_history(
    v1::Float64, v2::Float64, v3::Float64,
    c1::Float64, c2::Float64, c3::Float64,
    a1::Float64, a2::Float64,
)
    _require_companion_solver()
    return _past_stator_history(_CompanionDispatch(), v1, v2, v3, c1, c2, c3, a1, a2)
end

_past_rotor_pair_history(
    ::Any, source_current, rotor_current_1, rotor_current_2,
    source_gain_1, self_gain_1, mutual_gain_12,
    source_gain_2, mutual_gain_21, self_gain_2,
    damping_gain_1, damping_gain_2, damrat,
) = _unimplemented_companion(:past_rotor_pair_history)
@inline function past_rotor_pair_history(
    source_current::Float64,
    rotor_current_1::Float64,
    rotor_current_2::Float64,
    source_gain_1::Float64,
    self_gain_1::Float64,
    mutual_gain_12::Float64,
    source_gain_2::Float64,
    mutual_gain_21::Float64,
    self_gain_2::Float64,
    damping_gain_1::Float64,
    damping_gain_2::Float64,
    damrat::Float64,
)
    _require_companion_solver()
    return _past_rotor_pair_history(
        _CompanionDispatch(),
        source_current, rotor_current_1, rotor_current_2,
        source_gain_1, self_gain_1, mutual_gain_12,
        source_gain_2, mutual_gain_21, self_gain_2,
        damping_gain_1, damping_gain_2, damrat,
    )
end

_past_rotor_history(
    ::Any, d_stator_current, q_stator_current,
    d_rotor_current_1, d_rotor_current_2,
    q_rotor_current_1, q_rotor_current_2,
    d_gains, q_gains, damping_gains, damrat,
) = _unimplemented_companion(:past_rotor_history)
@inline function past_rotor_history(
    d_stator_current::Float64,
    q_stator_current::Float64,
    d_rotor_current_1::Float64,
    d_rotor_current_2::Float64,
    q_rotor_current_1::Float64,
    q_rotor_current_2::Float64,
    d_gains::NTuple{6,Float64},
    q_gains::NTuple{6,Float64},
    damping_gains::NTuple{4,Float64},
    damrat::Float64,
)
    _require_companion_solver()
    return _past_rotor_history(
        _CompanionDispatch(),
        d_stator_current, q_stator_current,
        d_rotor_current_1, d_rotor_current_2,
        q_rotor_current_1, q_rotor_current_2,
        d_gains, q_gains, damping_gains, damrat,
    )
end

_past_mechanical_backoff!(
    ::Any, histq, shp, numask, nlocg, nloce,
    a1_current, a2_current, a3_current, afd, afq,
    coupling_gain, omega, delta2;
    iht::Int = 0, ivk::Int = 0, exciter_input::Float64 = 0.0, scale::Float64 = 1.0e-6,
) = _unimplemented_companion(:past_mechanical_backoff!)
@inline function past_mechanical_backoff!(
    histq::AbstractVector{Float64},
    shp::AbstractVector{Float64},
    numask::Int,
    nlocg::Int,
    nloce::Int,
    a1_current::Float64,
    a2_current::Float64,
    a3_current::Float64,
    afd::Float64,
    afq::Float64,
    coupling_gain::Float64,
    omega::Float64,
    delta2::Float64;
    iht::Int = 0,
    ivk::Int = 0,
    exciter_input::Float64 = 0.0,
    scale::Float64 = 1.0e-6,
)
    _require_companion_solver()
    return _past_mechanical_backoff!(
        _CompanionDispatch(),
        histq, shp, numask, nlocg, nloce,
        a1_current, a2_current, a3_current, afd, afq,
        coupling_gain, omega, delta2;
        iht = iht, ivk = ivk, exciter_input = exciter_input, scale = scale,
    )
end

_past_mechanical_matrix_update!(::Any, histq, shp, numask; iht::Int = 0, ivk::Int = 0) =
    _unimplemented_companion(:past_mechanical_matrix_update!)
@inline function past_mechanical_matrix_update!(
    histq::AbstractVector{Float64},
    shp::AbstractVector{Float64},
    numask::Int;
    iht::Int = 0,
    ivk::Int = 0,
)
    _require_companion_solver()
    return _past_mechanical_matrix_update!(
        _CompanionDispatch(), histq, shp, numask; iht = iht, ivk = ivk,
    )
end

_past_saturable_admittance_offset!(::Any, elp, ap1, ap2; offset::Int = 0) =
    _unimplemented_companion(:past_saturable_admittance_offset!)
@inline function past_saturable_admittance_offset!(
    elp::AbstractVector{Float64},
    ap1::Float64,
    ap2::Float64;
    offset::Int = 0,
)
    _require_companion_solver()
    return _past_saturable_admittance_offset!(
        _CompanionDispatch(), elp, ap1, ap2; offset = offset,
    )
end

_past_accumulate_saturable_offsets(::Any, diagonals, off_diagonals, delta_flags) =
    _unimplemented_companion(:past_accumulate_saturable_offsets)
@inline function past_accumulate_saturable_offsets(
    diagonals::AbstractVector{Float64},
    off_diagonals::AbstractVector{Float64},
    delta_flags::AbstractVector{Bool},
)
    _require_companion_solver()
    return _past_accumulate_saturable_offsets(
        _CompanionDispatch(), diagonals, off_diagonals, delta_flags,
    )
end

_past_internal_stator_history(
    ::Any, d_current, q_current, zero_sequence_history, zero_sequence_voltage,
    zero_sequence_gain, d_axis_history, q_axis_history, d_axis_gain, q_axis_gain,
    field_d, field_q, omega,
) = _unimplemented_companion(:past_internal_stator_history)
@inline function past_internal_stator_history(
    d_current::Float64,
    q_current::Float64,
    zero_sequence_history::Float64,
    zero_sequence_voltage::Float64,
    zero_sequence_gain::Float64,
    d_axis_history::Float64,
    q_axis_history::Float64,
    d_axis_gain::Float64,
    q_axis_gain::Float64,
    field_d::Float64,
    field_q::Float64,
    omega::Float64,
)
    _require_companion_solver()
    return _past_internal_stator_history(
        _CompanionDispatch(),
        d_current, q_current, zero_sequence_history, zero_sequence_voltage,
        zero_sequence_gain, d_axis_history, q_axis_history, d_axis_gain, q_axis_gain,
        field_d, field_q, omega,
    )
end

_past_delta_admittance_terms(::Any, diagonal, off_diagonal, is_delta) =
    _unimplemented_companion(:past_delta_admittance_terms)
@inline function past_delta_admittance_terms(
    diagonal::Float64, off_diagonal::Float64, is_delta::Bool,
)
    _require_companion_solver()
    return _past_delta_admittance_terms(
        _CompanionDispatch(), diagonal, off_diagonal, is_delta,
    )
end

_past_machine_history_update!(
    ::Any, state;
    stator = nothing, rotor = nothing, internal_stator = nothing,
    mechanical_backoff = nothing, mechanical_matrix = nothing, saturable = nothing,
) = _unimplemented_companion(:past_machine_history_update!)
@inline function past_machine_history_update!(
    state::PASTMachineHistoryState;
    stator = nothing,
    rotor = nothing,
    internal_stator = nothing,
    mechanical_backoff = nothing,
    mechanical_matrix = nothing,
    saturable = nothing,
)
    _require_companion_solver()
    return _past_machine_history_update!(
        _CompanionDispatch(), state;
        stator = stator,
        rotor = rotor,
        internal_stator = internal_stator,
        mechanical_backoff = mechanical_backoff,
        mechanical_matrix = mechanical_matrix,
        saturable = saturable,
    )
end

_packed_symmetric_index(::Any, i, j) = _unimplemented_companion(:packed_symmetric_index)
@inline function packed_symmetric_index(i::Int, j::Int)
    _require_companion_solver()
    return _packed_symmetric_index(_CompanionDispatch(), i, j)
end

_qyqtr!(::Any, y, nphs, dy, q) = _unimplemented_companion(:qyqtr!)
@inline function qyqtr!(y::AbstractVector{Float64}, nphs::Int, dy, q)
    _require_companion_solver()
    return _qyqtr!(_CompanionDispatch(), y, nphs, dy, q)
end

_qyqtr(::Any, nphs, dy, q) = _unimplemented_companion(:qyqtr)
@inline function qyqtr(nphs::Int, dy, q)
    _require_companion_solver()
    return _qyqtr(_CompanionDispatch(), nphs, dy, q)
end

_banmul!(::Any, ab, x, y, n) = _unimplemented_companion(:banmul!)
@inline function banmul!(ab::AbstractVector{Float64}, x, y::AbstractVector{Float64}, n::Int)
    _require_companion_solver()
    return _banmul!(_CompanionDispatch(), ab, x, y, n)
end

_banmul(::Any, ab, x, n) = _unimplemented_companion(:banmul)
@inline function banmul(ab::AbstractVector{Float64}, x, n::Int = length(x))
    _require_companion_solver()
    return _banmul(_CompanionDispatch(), ab, x, n)
end

_bandel!(::Any, ab, n) = _unimplemented_companion(:bandel!)
@inline function bandel!(ab::AbstractVector{Float64}, n::Int)
    _require_companion_solver()
    return _bandel!(_CompanionDispatch(), ab, n)
end

_bandel(::Any, ab, n) = _unimplemented_companion(:bandel)
@inline function bandel(ab::AbstractVector{Float64}, n::Int = length(ab) ÷ 2)
    _require_companion_solver()
    return _bandel(_CompanionDispatch(), ab, n)
end

end
