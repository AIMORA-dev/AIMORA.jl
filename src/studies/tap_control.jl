export TapControl, TapControlCase, TapStep, TapControlResult, settled_feeder

const TAP_CONTROL_CONTRACT = v"0.1.0"

"""One independently controlled bank phase. Ratios are strictly increasing,
with one-based initial position matching the fixed bank. The first and last
positions are hard limits. Sense RMS |Vphase − Vreturn| at the named bus.
The closed interval target_v ± half_band_v holds. low_action is :increase
or :decrease for low voltage. High voltage requests the opposite action.
Reverse power does not automatically change the declared sensing direction.
"""
struct TapControl
    bank_id::String
    phase::Symbol
    ratios::Vector{Float64}
    initial::Int
    sense_bus::String
    sense_phase::Symbol
    sense_return::Symbol
    target_v::Float64
    half_band_v::Float64
    low_action::Symbol
    function TapControl(bank_id::AbstractString,phase::Symbol,ratios::AbstractVector{<:Real},
                        initial::Integer,bus::AbstractString,sense::Symbol,ret::Symbol,
                        target::Real,half_band::Real,action::Symbol)
        (any(x->x isa Bool,ratios) || initial isa Bool || target isa Bool || half_band isa Bool) &&
            throw(ArgumentError("Require numeric tap ratios, position, target and half-band"))
        new(bank_id,phase,collect(Float64,ratios),initial,bus,sense,ret,target,half_band,action)
    end
end

"""Steady-state control in declared priority order. Re-solve the fixed bank
after one position change by the first out-of-band control and restart the
scan. Terminate on settlement, a blocked request, a repeated position vector
or a refused electrical solve. No switching times, delay or chronology.
"""
struct TapControlCase{T<:RegulatedTree}
    feeder::T
    controls::Vector{TapControl}
end

"""One converged electrical evaluation. move is a requested change, not a
commit. Its absolute value is the one-based control index and its sign is
the step direction. Zero denotes settlement of every control.
"""
struct TapStep
    positions::Vector{Int}
    sensed_v::Vector{Float64}
    move::Int
end

"""Only :converged carries an operating point. On failure steps remain
diagnostic and the caller's initial settings are unchanged.
"""
struct TapControlResult
    signature::String
    status::Symbol
    diagnostics::Vector{Diagnostic}
    steps::Vector{TapStep}
    point::Union{Nothing,FourWireResult}
    output_digest::String
    function TapControlResult(signature,status,diagnostics,steps,point)
        fields = Tuple{fieldtypes(TapControlResult)[1:5]...}
        data = convert(fields, (signature,status,diagnostics,steps,point))
        new(data...,output_identity(data))
    end
end

network_case(c::TapControlCase) = network_case(c.feeder)
signature(c::TapControlCase) = AIMORA.PhysicalParameters.digest((
    :tap_control,TAP_CONTROL_CONTRACT,signature(c.feeder),c.controls))
intact(r::TapControlResult) = r.output_digest ==
    output_identity((r.signature,r.status,r.diagnostics,r.steps,r.point))
failure(c::TapControlCase,status,errors) =
    TapControlResult(signature(c),status,errors,TapStep[],nothing)

function validate_case(c::TapControlCase)
    errors = validate_case(c.feeder)
    isempty(errors) || return errors
    tree = network_case(c)
    wires = Dict(x.to_bus=>x.line.order for x in tree.spans)
    wires[tree.source_bus] = collect(keys(tree.source_v))
    orders = Dict(x.line.id=>x.line.order for x in tree.spans)
    fixed = Dict{Tuple{String,Symbol},Float64}()
    for b in c.feeder.regulators
        wires[b.output_bus] = orders[b.span]
        for tap in b.taps
            fixed[(b.id,tap.phase)] = tap.ratio
        end
    end
    isempty(c.controls) && push!(errors,Diagnostic(:tap_control,tree.revision,"Declare a control"))
    for q in c.controls
        key = (q.bank_id,q.phase)
        start = pop!(fixed,key,nothing)
        if isnothing(start)
            push!(errors,Diagnostic(:tap_control,q.bank_id,"Require a distinct existing bank phase"))
        elseif !(length(q.ratios)>=2 && all(a->positive(a) && isfinite(inv(a)),q.ratios) &&
                all(i->q.ratios[i-1]<q.ratios[i],2:length(q.ratios)) &&
                checkbounds(Bool,q.ratios,q.initial) && q.ratios[q.initial]==start)
            push!(errors,Diagnostic(:tap_positions,q.bank_id,"Require increasing positive ratios and the declared initial tap"))
        end
        if !(haskey(wires,q.sense_bus) && q.sense_phase in (:A,:B,:C) &&
                q.sense_phase!=q.sense_return && q.sense_phase in wires[q.sense_bus] &&
                q.sense_return in wires[q.sense_bus])
            push!(errors,Diagnostic(:tap_sense,q.bank_id,"Require two distinct local sensing conductors"))
        end
        lo,hi = q.target_v-q.half_band_v,q.target_v+q.half_band_v
        if !(positive(q.target_v) && nonnegative(q.half_band_v) && positive(lo) &&
                isfinite(hi) && (iszero(q.half_band_v) || lo<q.target_v<hi) &&
                q.low_action in (:increase,:decrease))
            push!(errors,Diagnostic(:tap_settings,q.bank_id,"Check positive RMS range and explicit low-voltage action"))
        end
    end
    errors
end

# Rebuild from declared positions. A user can share a tap vector between
# distinct banks, so copy each separately before assigning controlled phases.
function fixed_setting(c::TapControlCase,positions::Vector{Int})
    banks = [RegulatorBank(b.id,b.output_bus,b.span,copy(b.taps)) for b in c.feeder.regulators]
    for (q,index) in zip(c.controls,positions)
        b = only(filter(x->x.id==q.bank_id,banks))
        k = findfirst(x->x.phase===q.phase,b.taps)
        a = q.ratios[index]
        b.taps[k] = FixedTap(q.phase,a,tap_polarity(a))
    end
    RegulatedTree(deepcopy(c.feeder.feeder),banks)
end

function current_result(c::TapControlCase,r::TapControlResult)
    r.status===:converged && !isnothing(r.point) && intact(r) && signature(c)==r.signature &&
        isempty(validate_case(c)) && !isempty(r.steps) && last(r.steps).move==0 &&
        current_result(fixed_setting(c,last(r.steps).positions),r.point)
end

"""Recover an independent fixed operating case for loading and voltage-drop reports."""
function settled_feeder(c::TapControlCase,r::TapControlResult)
    current_result(c,r) || throw(ArgumentError("Require a current settled tap result"))
    fixed_setting(c,last(r.steps).positions)
end
