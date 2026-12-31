module UnbalancedFaultStudy

using LinearAlgebra
using SHA
using ..FaultDuty
using ..AIMORA: AbstractAIMORASolverBackend,
                SolverUnavailableResult,
                active_solver_backend,
                _solver_unavailable_result

export UNBALANCED_FAULT_CONTRACT_VERSION,
       UNBALANCED_FAULT_STANDARD_ID,
       PhaseBusSpec,
       PhaseVoltageSourceSpec,
       PhaseBranchSpec,
       PhaseTransformerSpec,
       PhaseShuntSpec,
       PhaseConverterSpec,
       AbstractUnbalancedFaultEvent,
       ShuntFaultEvent,
       OpenConductorFaultEvent,
       HighImpedanceFaultEvent,
       UserDefinedFaultEvent,
       FaultStageSpec,
       UnbalancedFaultScenario,
       UnbalancedFaultCase,
       UnbalancedFaultSettings,
       UnbalancedStageDetail,
       sequence_to_phase_matrix,
       phase_to_sequence_matrix,
       balanced_voltage_phasors,
       validate_unbalanced_fault_case,
       unbalanced_fault_signature,
       run_unbalanced_fault

const UNBALANCED_FAULT_CONTRACT_VERSION = v"0.1.0"
const UNBALANCED_FAULT_STANDARD_ID = "AIMORA General Phase/Sequence MNA Fault Analysis"

const _ALPHA = cis(2.0 * pi / 3.0)
const _ALPHA2 = cis(-2.0 * pi / 3.0)
const _FORTESCUE_A = ComplexF64[
    1.0 1.0 1.0;
    1.0 _ALPHA2 _ALPHA;
    1.0 _ALPHA _ALPHA2
]
const _FORTESCUE_AINV = (1.0 / 3.0) * ComplexF64[
    1.0 1.0 1.0;
    1.0 _ALPHA _ALPHA2;
    1.0 _ALPHA2 _ALPHA
]

"""
    sequence_to_phase_matrix(z0, z1, z2 = z1)

Convert sequence impedances `(z0, z1, z2)` into the exact `3x3` phase-domain
matrix `Z_abc = A * diag(z0, z1, z2) * A^-1`.
"""
function sequence_to_phase_matrix(z0::Number, z1::Number, z2::Number = z1)
    Zseq = Diagonal(ComplexF64[ComplexF64(z0), ComplexF64(z1), ComplexF64(z2)])
    return Matrix{ComplexF64}(_FORTESCUE_A * Zseq * _FORTESCUE_AINV)
end

"""
    phase_to_sequence_matrix(M_abc)

Convert a `3x3` phase-domain matrix into its sequence-domain representation
`M_012 = A^-1 * M_abc * A`.
"""
function phase_to_sequence_matrix(M_abc::AbstractMatrix{<:Number})
    size(M_abc) == (3, 3) || throw(ArgumentError("M_abc must be 3x3"))
    return Matrix{ComplexF64}(_FORTESCUE_AINV * Matrix{ComplexF64}(M_abc) * _FORTESCUE_A)
end

"""
    balanced_voltage_phasors(v_mag_pu = 1.0, angle_deg = 0.0)

Return balanced positive-sequence three-phase line-to-neutral voltage phasors
`(Va, Vb, Vc)` in per-unit.
"""
function balanced_voltage_phasors(v_mag_pu::Real = 1.0, angle_deg::Real = 0.0)
    v = Float64(v_mag_pu) * cis(deg2rad(Float64(angle_deg)))
    return (v, v * _ALPHA2, v * _ALPHA)
end

struct PhaseBusSpec
    id::String
    nominal_kv::Float64

    function PhaseBusSpec(id::AbstractString, nominal_kv::Real)
        isempty(strip(id)) && throw(ArgumentError("bus id must be non-empty"))
        kv = Float64(nominal_kv)
        (isfinite(kv) && kv > 0.0) || throw(ArgumentError("nominal_kv must be > 0"))
        return new(String(id), kv)
    end
end

"""
    PhaseVoltageSourceSpec

Three-phase voltage source behind a `3x3` complex phase impedance matrix
`z_abc_ohm` with internal per-unit line-to-neutral phasors `e_abc_pu`.
"""
struct PhaseVoltageSourceSpec
    id::String
    bus_id::String
    z_abc_ohm::Matrix{ComplexF64}
    e_abc_pu::NTuple{3, ComplexF64}
    in_service::Bool

    function PhaseVoltageSourceSpec(
        id::AbstractString,
        bus_id::AbstractString;
        z_abc_ohm::Union{Nothing, AbstractMatrix{<:Number}} = nothing,
        z1_ohm::Union{Nothing, Number} = nothing,
        z2_ohm::Union{Nothing, Number} = z1_ohm,
        z0_ohm::Union{Nothing, Number} = z1_ohm,
        e_abc_pu::NTuple{3, <:Number} = balanced_voltage_phasors(1.0, 0.0),
        in_service::Bool = true,
    )
        isempty(strip(id)) && throw(ArgumentError("source id must be non-empty"))
        Z = if z_abc_ohm !== nothing
            size(z_abc_ohm) == (3, 3) || throw(ArgumentError("z_abc_ohm must be 3x3"))
            Matrix{ComplexF64}(z_abc_ohm)
        elseif z1_ohm !== nothing
            sequence_to_phase_matrix(z0_ohm, z1_ohm, z2_ohm)
        else
            throw(ArgumentError("provide either z_abc_ohm or z1_ohm"))
        end
        abs(det(Z)) > 1e-18 || throw(ArgumentError("source $id z_abc_ohm must be nonsingular"))
        return new(
            String(id), String(bus_id), Z,
            (ComplexF64(e_abc_pu[1]), ComplexF64(e_abc_pu[2]), ComplexF64(e_abc_pu[3])),
            in_service,
        )
    end
end

"""
    PhaseBranchSpec

Mutually coupled three-phase line or cable with full `3x3` series impedance
matrix `z_abc_ohm` (in ohms) and optional `3x3` total shunt admittance
`y_shunt_abc_s` (in siemens, split half at each end).
"""
struct PhaseBranchSpec
    id::String
    from_bus::String
    to_bus::String
    z_abc_ohm::Matrix{ComplexF64}
    y_shunt_abc_s::Matrix{ComplexF64}
    in_service::Bool

    function PhaseBranchSpec(
        id::AbstractString,
        from_bus::AbstractString,
        to_bus::AbstractString;
        z_abc_ohm::Union{Nothing, AbstractMatrix{<:Number}} = nothing,
        z1_ohm::Union{Nothing, Number} = nothing,
        z2_ohm::Union{Nothing, Number} = z1_ohm,
        z0_ohm::Union{Nothing, Number} = z1_ohm === nothing ? nothing : 3.0 * z1_ohm,
        y_shunt_abc_s::AbstractMatrix{<:Number} = zeros(ComplexF64, 3, 3),
        in_service::Bool = true,
    )
        isempty(strip(id)) && throw(ArgumentError("branch id must be non-empty"))
        Z = if z_abc_ohm !== nothing
            size(z_abc_ohm) == (3, 3) || throw(ArgumentError("z_abc_ohm must be 3x3"))
            Matrix{ComplexF64}(z_abc_ohm)
        elseif z1_ohm !== nothing
            sequence_to_phase_matrix(z0_ohm, z1_ohm, z2_ohm)
        else
            throw(ArgumentError("provide either z_abc_ohm or z1_ohm"))
        end
        size(y_shunt_abc_s) == (3, 3) || throw(ArgumentError("y_shunt_abc_s must be 3x3"))
        abs(det(Z)) > 1e-18 || throw(ArgumentError("branch $id z_abc_ohm must be nonsingular"))
        return new(
            String(id), String(from_bus), String(to_bus),
            Z, Matrix{ComplexF64}(y_shunt_abc_s), in_service,
        )
    end
end

"""
    PhaseTransformerSpec

Three-phase two-winding transformer in full `6x6` phase coordinates supporting
exact vector groups `:YNyn0`, `:YNd11`, `:YNd1`, `:Dyn11`, `:Dyn1`, `:Dd0`
(including exact +/-30 degree phase shifts) and neutral grounding impedances.
"""
struct PhaseTransformerSpec
    id::String
    hv_bus::String
    lv_bus::String
    sn_mva::Float64
    z_pu::ComplexF64
    vector_group::Symbol
    zn_hv_ohm::ComplexF64
    zn_lv_ohm::ComplexF64
    in_service::Bool

    function PhaseTransformerSpec(
        id::AbstractString,
        hv_bus::AbstractString,
        lv_bus::AbstractString;
        sn_mva::Real,
        z_pu::Number,
        vector_group::Symbol = :Dyn11,
        zn_hv_ohm::Number = 0.0 + 0.0im,
        zn_lv_ohm::Number = 0.0 + 0.0im,
        in_service::Bool = true,
    )
        isempty(strip(id)) && throw(ArgumentError("transformer id must be non-empty"))
        sn = Float64(sn_mva); z = ComplexF64(z_pu)
        (isfinite(sn) && sn > 0.0 && abs(z) > 1e-12) ||
            throw(ArgumentError("transformer $id sn_mva and |z_pu| must be > 0"))
        vector_group in (:YNyn0, :YNd11, :YNd1, :Dyn11, :Dyn1, :Dd0) ||
            throw(ArgumentError("unsupported vector_group: $vector_group"))
        return new(
            String(id), String(hv_bus), String(lv_bus), sn, z, vector_group,
            ComplexF64(zn_hv_ohm), ComplexF64(zn_lv_ohm), in_service,
        )
    end
end

"""
    PhaseShuntSpec

Three-phase constant-admittance shunt / load (`3x3` matrix in siemens at bus kV).
"""
struct PhaseShuntSpec
    id::String
    bus_id::String
    y_abc_s::Matrix{ComplexF64}
    in_service::Bool

    function PhaseShuntSpec(
        id::AbstractString,
        bus_id::AbstractString,
        y_abc_s::AbstractMatrix{<:Number};
        in_service::Bool = true,
    )
        isempty(strip(id)) && throw(ArgumentError("shunt id must be non-empty"))
        size(y_abc_s) == (3, 3) || throw(ArgumentError("y_abc_s must be 3x3"))
        return new(String(id), String(bus_id), Matrix{ComplexF64}(y_abc_s), in_service)
    end
end

"""
    PhaseConverterSpec

Current-limited three-phase converter injection `(Ia, Ib, Ic)` in kA.
"""
struct PhaseConverterSpec
    id::String
    bus_id::String
    i_abc_ka::NTuple{3, ComplexF64}
    in_service::Bool

    function PhaseConverterSpec(
        id::AbstractString,
        bus_id::AbstractString,
        i_abc_ka::NTuple{3, <:Number};
        in_service::Bool = true,
    )
        isempty(strip(id)) && throw(ArgumentError("converter id must be non-empty"))
        return new(
            String(id), String(bus_id),
            (ComplexF64(i_abc_ka[1]), ComplexF64(i_abc_ka[2]), ComplexF64(i_abc_ka[3])),
            in_service,
        )
    end
end

abstract type AbstractUnbalancedFaultEvent end

"""
    ShuntFaultEvent

Standard shunt fault at `bus_id`:
- `fault_type`: `:three_phase_ground`, `:three_phase`, `:slg`, `:ll`, `:llg`
- `phases`: tuple/vector of phase symbols from `(:a, :b, :c)` matching the fault type
- `zf_ohm`: per-phase fault impedance in ohms (`0.0` for exact bolted MNA constraint)
- `zg_ohm`: common fault-to-ground impedance in ohms (for `:llg` / `:three_phase_ground`)
"""
struct ShuntFaultEvent <: AbstractUnbalancedFaultEvent
    bus_id::String
    fault_type::Symbol
    phases::Vector{Symbol}
    zf_ohm::ComplexF64
    zg_ohm::ComplexF64

    function ShuntFaultEvent(
        bus_id::AbstractString,
        fault_type::Symbol;
        phases::Union{Nothing, AbstractVector{Symbol}} = nothing,
        zf_ohm::Number = 0.0 + 0.0im,
        zg_ohm::Number = 0.0 + 0.0im,
    )
        isempty(strip(bus_id)) && throw(ArgumentError("bus_id must be non-empty"))
        fault_type in (:three_phase_ground, :three_phase, :slg, :ll, :llg) ||
            throw(ArgumentError("unsupported fault_type: $fault_type"))
        ph = if phases === nothing
            if fault_type == :slg
                [:a]
            elseif fault_type == :ll || fault_type == :llg
                [:b, :c]
            else
                [:a, :b, :c]
            end
        else
            collect(Symbol, phases)
        end
        for p in ph
            p in (:a, :b, :c) || throw(ArgumentError("phase must be :a, :b, or :c"))
        end
        length(unique(ph)) == length(ph) || throw(ArgumentError("duplicate phase in ShuntFaultEvent"))
        expected_n = fault_type == :slg ? 1 : ((fault_type == :ll || fault_type == :llg) ? 2 : 3)
        length(ph) == expected_n ||
            throw(ArgumentError("fault_type $fault_type requires $expected_n phase(s), got $(length(ph))"))
        zf = ComplexF64(zf_ohm); zg = ComplexF64(zg_ohm)
        (real(zf) >= 0.0 && real(zg) >= 0.0) || throw(ArgumentError("fault resistances must be >= 0"))
        return new(String(bus_id), fault_type, ph, zf, zg)
    end
end

"""
    OpenConductorFaultEvent

Series open-conductor unbalance (1-open or 2-open, or finite series arc/fuse
impedance) on branch `branch_id` for `open_phases` (subset of `[:a, :b, :c]`).
For infinite open (`series_z_ohm === nothing`), applies the exact mutually
coupled Schur complement `Y_open[C, C] = inv(Z_abc[C, C])`.
"""
struct OpenConductorFaultEvent <: AbstractUnbalancedFaultEvent
    branch_id::String
    open_phases::Vector{Symbol}
    series_z_ohm::Union{Nothing, ComplexF64}

    function OpenConductorFaultEvent(
        branch_id::AbstractString;
        open_phases::AbstractVector{Symbol} = [:a],
        series_z_ohm::Union{Nothing, Number} = nothing,
    )
        isempty(strip(branch_id)) && throw(ArgumentError("branch_id must be non-empty"))
        ph = collect(Symbol, open_phases)
        isempty(ph) && throw(ArgumentError("open_phases must be non-empty"))
        for p in ph
            p in (:a, :b, :c) || throw(ArgumentError("phase must be :a, :b, or :c"))
        end
        length(unique(ph)) == length(ph) || throw(ArgumentError("duplicate phase in open_phases"))
        zs = series_z_ohm === nothing ? nothing : ComplexF64(series_z_ohm)
        if zs !== nothing && real(zs) < 0.0
            throw(ArgumentError("series_z_ohm resistance must be >= 0"))
        end
        return new(String(branch_id), ph, zs)
    end
end

"""
    HighImpedanceFaultEvent

High-impedance single-phase-to-ground fault at `bus_id` on `phase` supporting
both constant high resistance (`r_base_ohm`) and nonlinear current/voltage
dependent soil/arc resistance:
`R_f(|I_ka|) = r_base_ohm + r_arc_ohm / (|I_ka| + i_ref_ka)^exponent + v_arc_kv / max(|I_ka|, 1e-6)`.
"""
struct HighImpedanceFaultEvent <: AbstractUnbalancedFaultEvent
    bus_id::String
    phase::Symbol
    r_base_ohm::Float64
    r_arc_ohm::Float64
    i_ref_ka::Float64
    exponent::Float64
    v_arc_kv::Float64

    function HighImpedanceFaultEvent(
        bus_id::AbstractString,
        phase::Symbol = :a;
        r_base_ohm::Real = 100.0,
        r_arc_ohm::Real = 0.0,
        i_ref_ka::Real = 0.01,
        exponent::Real = 1.0,
        v_arc_kv::Real = 0.0,
    )
        isempty(strip(bus_id)) && throw(ArgumentError("bus_id must be non-empty"))
        phase in (:a, :b, :c) || throw(ArgumentError("phase must be :a, :b, or :c"))
        rb = Float64(r_base_ohm); ra = Float64(r_arc_ohm)
        ir = Float64(i_ref_ka); ex = Float64(exponent); va = Float64(v_arc_kv)
        (rb >= 0.0 && ra >= 0.0 && ir > 0.0 && ex >= 0.0 && va >= 0.0) ||
            throw(ArgumentError("invalid HighImpedanceFaultEvent parameters"))
        (rb > 0.0 || ra > 0.0 || va > 0.0) ||
            throw(ArgumentError("HighImpedanceFaultEvent must have positive base, arc resistance, or arc voltage"))
        return new(String(bus_id), phase, rb, ra, ir, ex, va)
    end
end

"""
    UserDefinedFaultEvent

General user-defined fault boundary admittance matrix `y_fault_siemens` of size
`(3*m) x (3*m)` stamped across the `m` listed `bus_ids` (e.g., `3x3` single-bus
arbitrary shunt impedance network, or `6x6` inter-circuit cross-country fault
connecting phases of two distinct buses).
"""
struct UserDefinedFaultEvent <: AbstractUnbalancedFaultEvent
    bus_ids::Vector{String}
    y_fault_siemens::Matrix{ComplexF64}
    label::String

    function UserDefinedFaultEvent(
        bus_ids::AbstractVector{<:AbstractString},
        y_fault_siemens::AbstractMatrix{<:Number};
        label::AbstractString = "user_defined_fault",
    )
        isempty(bus_ids) && throw(ArgumentError("bus_ids must be non-empty"))
        m = length(bus_ids)
        size(y_fault_siemens) == (3 * m, 3 * m) ||
            throw(ArgumentError("y_fault_siemens must be $(3*m)x$(3*m) for $m bus(es)"))
        return new(String[String(b) for b in bus_ids], Matrix{ComplexF64}(y_fault_siemens), String(label))
    end
end

"""
    FaultStageSpec

One time stage of a fault scenario containing one or more simultaneous
[`AbstractUnbalancedFaultEvent`](@ref) entries active over `duration_s` seconds.
"""
struct FaultStageSpec
    stage_id::String
    duration_s::Float64
    events::Vector{AbstractUnbalancedFaultEvent}

    function FaultStageSpec(
        stage_id::AbstractString,
        events::AbstractVector{<:AbstractUnbalancedFaultEvent};
        duration_s::Real = 0.1,
    )
        isempty(strip(stage_id)) && throw(ArgumentError("stage_id must be non-empty"))
        dur = Float64(duration_s)
        (isfinite(dur) && dur > 0.0) || throw(ArgumentError("duration_s must be > 0"))
        isempty(events) && throw(ArgumentError("stage $stage_id must contain at least one event"))
        return new(String(stage_id), dur, AbstractUnbalancedFaultEvent[e for e in events])
    end
end

"""
    UnbalancedFaultScenario

Ordered sequence of one (single/simultaneous) or more (evolving) fault stages.
"""
struct UnbalancedFaultScenario
    scenario_id::String
    stages::Vector{FaultStageSpec}

    function UnbalancedFaultScenario(
        scenario_id::AbstractString,
        stages::AbstractVector{FaultStageSpec},
    )
        isempty(strip(scenario_id)) && throw(ArgumentError("scenario_id must be non-empty"))
        isempty(stages) && throw(ArgumentError("scenario must contain at least one stage"))
        return new(String(scenario_id), collect(FaultStageSpec, stages))
    end
end

struct UnbalancedFaultCase
    name::String
    frequency_hz::Float64
    base_mva::Float64
    buses::Vector{PhaseBusSpec}
    sources::Vector{PhaseVoltageSourceSpec}
    branches::Vector{PhaseBranchSpec}
    transformers::Vector{PhaseTransformerSpec}
    shunts::Vector{PhaseShuntSpec}
    converters::Vector{PhaseConverterSpec}

    function UnbalancedFaultCase(;
        name::AbstractString = "unbalanced_fault_case",
        frequency_hz::Real = 60.0,
        base_mva::Real = 100.0,
        buses::AbstractVector{PhaseBusSpec},
        sources::AbstractVector{PhaseVoltageSourceSpec} = PhaseVoltageSourceSpec[],
        branches::AbstractVector{PhaseBranchSpec} = PhaseBranchSpec[],
        transformers::AbstractVector{PhaseTransformerSpec} = PhaseTransformerSpec[],
        shunts::AbstractVector{PhaseShuntSpec} = PhaseShuntSpec[],
        converters::AbstractVector{PhaseConverterSpec} = PhaseConverterSpec[],
    )
        f = Float64(frequency_hz); sb = Float64(base_mva)
        (isfinite(f) && f > 0.0 && isfinite(sb) && sb > 0.0) ||
            throw(ArgumentError("frequency_hz and base_mva must be > 0"))
        return new(
            String(name), f, sb,
            collect(PhaseBusSpec, buses),
            collect(PhaseVoltageSourceSpec, sources),
            collect(PhaseBranchSpec, branches),
            collect(PhaseTransformerSpec, transformers),
            collect(PhaseShuntSpec, shunts),
            collect(PhaseConverterSpec, converters),
        )
    end
end

struct UnbalancedFaultSettings
    hif_max_iterations::Int
    hif_tolerance::Float64
    include_branch_contributions::Bool
    include_bus_voltages::Bool

    function UnbalancedFaultSettings(;
        hif_max_iterations::Integer = 80,
        hif_tolerance::Real = 1e-11,
        include_branch_contributions::Bool = true,
        include_bus_voltages::Bool = true,
    )
        hif_max_iterations >= 1 || throw(ArgumentError("hif_max_iterations must be >= 1"))
        tol = Float64(hif_tolerance)
        (isfinite(tol) && tol > 0.0) || throw(ArgumentError("hif_tolerance must be > 0"))
        return new(Int(hif_max_iterations), tol, include_branch_contributions, include_bus_voltages)
    end
end

"""
    UnbalancedStageDetail

Per-stage diagnostic summary attached to `FaultDutyResult.diagnostics["unbalanced_stages"]`.
"""
struct UnbalancedStageDetail
    stage_id::String
    duration_s::Float64
    fault_currents_by_bus_ka::Dict{String, NTuple{3, ComplexF64}}
    open_conductor_recovery_v_pu::Dict{String, NTuple{3, ComplexF64}}
    hif_converged_r_ohm::Dict{String, Float64}
    hif_iterations::Int
    max_kcl_residual_pu::Float64
end

function validate_unbalanced_fault_case(
    case::UnbalancedFaultCase,
    scenario::UnbalancedFaultScenario,
)
    isempty(case.buses) && throw(ArgumentError("case must contain at least one bus"))
    bus_ids = Set{String}()
    for b in case.buses
        b.id in bus_ids && throw(ArgumentError("duplicate bus id: $(b.id)"))
        push!(bus_ids, b.id)
    end
    branch_ids = Set{String}()
    for br in case.branches
        br.id in branch_ids && throw(ArgumentError("duplicate branch id: $(br.id)"))
        push!(branch_ids, br.id)
        (br.from_bus in bus_ids && br.to_bus in bus_ids) ||
            throw(ArgumentError("branch $(br.id) references unknown bus"))
        br.from_bus == br.to_bus && throw(ArgumentError("branch $(br.id) self-loop"))
    end
    for s in case.sources
        s.bus_id in bus_ids || throw(ArgumentError("source $(s.id) references unknown bus $(s.bus_id)"))
    end
    for t in case.transformers
        (t.hv_bus in bus_ids && t.lv_bus in bus_ids) ||
            throw(ArgumentError("transformer $(t.id) references unknown bus"))
        t.hv_bus == t.lv_bus && throw(ArgumentError("transformer $(t.id) self-loop"))
    end
    for sh in case.shunts
        sh.bus_id in bus_ids || throw(ArgumentError("shunt $(sh.id) references unknown bus"))
    end
    for cv in case.converters
        cv.bus_id in bus_ids || throw(ArgumentError("converter $(cv.id) references unknown bus"))
    end
    has_src = any(s -> s.in_service, case.sources) || any(c -> c.in_service, case.converters)
    has_src || throw(ArgumentError("case must contain at least one active source"))
    for st in scenario.stages
        for ev in st.events
            if ev isa ShuntFaultEvent
                ev.bus_id in bus_ids || throw(ArgumentError("ShuntFaultEvent unknown bus $(ev.bus_id)"))
            elseif ev isa OpenConductorFaultEvent
                ev.branch_id in branch_ids || throw(ArgumentError("OpenConductorFaultEvent unknown branch $(ev.branch_id)"))
            elseif ev isa HighImpedanceFaultEvent
                ev.bus_id in bus_ids || throw(ArgumentError("HighImpedanceFaultEvent unknown bus $(ev.bus_id)"))
            elseif ev isa UserDefinedFaultEvent
                for bid in ev.bus_ids
                    bid in bus_ids || throw(ArgumentError("UserDefinedFaultEvent unknown bus $bid"))
                end
            end
        end
    end
    return true
end

function unbalanced_fault_signature(
    case::UnbalancedFaultCase,
    scenario::UnbalancedFaultScenario,
    settings::UnbalancedFaultSettings = UnbalancedFaultSettings(),
)
    ctx = SHA.SHA2_256_CTX()
    _u(x) = SHA.update!(ctx, Vector{UInt8}(codeunits(string(x, "|"))))
    _u("aimora-unbal-fault-v1"); _u(case.name); _u(case.frequency_hz); _u(case.base_mva)
    for b in case.buses; _u(b.id); _u(b.nominal_kv); end
    for s in case.sources; _u(s.id); _u(s.bus_id); _u(s.z_abc_ohm); _u(s.e_abc_pu); _u(s.in_service); end
    for br in case.branches; _u(br.id); _u(br.from_bus); _u(br.to_bus); _u(br.z_abc_ohm); _u(br.in_service); end
    for t in case.transformers; _u(t.id); _u(t.hv_bus); _u(t.lv_bus); _u(t.sn_mva); _u(t.z_pu); _u(t.vector_group); _u(t.in_service); end
    for sh in case.shunts; _u(sh.id); _u(sh.bus_id); _u(sh.y_abc_s); _u(sh.in_service); end
    for cv in case.converters; _u(cv.id); _u(cv.bus_id); _u(cv.i_abc_ka); _u(cv.in_service); end
    _u(scenario.scenario_id)
    for st in scenario.stages
        _u(st.stage_id); _u(st.duration_s)
        for ev in st.events
            _u(typeof(ev)); _u(ev)
        end
    end
    _u(settings.hif_max_iterations); _u(settings.hif_tolerance)
    return bytes2hex(SHA.digest!(ctx))
end

_execute_unbalanced_fault(
    ::AbstractAIMORASolverBackend,
    ::UnbalancedFaultCase,
    ::UnbalancedFaultScenario,
    ::UnbalancedFaultSettings,
) = _solver_unavailable_result(
    :run_unbalanced_fault,
    :short_circuit_unbalanced;
    message = "The active backend does not implement general phase/sequence unbalanced fault analysis.",
)

"""
    run_unbalanced_fault(case::UnbalancedFaultCase, scenario::UnbalancedFaultScenario, settings::UnbalancedFaultSettings = UnbalancedFaultSettings())

Execute a general phase-domain / sequence-domain unbalanced fault scenario
(single, simultaneous, open-conductor, high-impedance, user-defined, or
multi-stage evolving) returning canonical [`FaultDutyResult`](@ref).
"""
function run_unbalanced_fault(
    case::UnbalancedFaultCase,
    scenario::UnbalancedFaultScenario,
    settings::UnbalancedFaultSettings = UnbalancedFaultSettings(),
)
    validate_unbalanced_fault_case(case, scenario)
    backend = active_solver_backend()
    if backend === nothing
        return _solver_unavailable_result(
            :run_unbalanced_fault,
            :short_circuit_unbalanced;
            message = "General phase/sequence unbalanced fault analysis requires an activated AIMORA solver backend.",
        )
    end
    return _execute_unbalanced_fault(backend, case, scenario, settings)
end

end
