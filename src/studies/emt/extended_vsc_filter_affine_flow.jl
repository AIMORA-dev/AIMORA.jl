# Held positive-capacitance flow for a Series-L three-wire or LCL four-wire
# circuit. Admit only if physical first-exit bounds exclude every gate mode
# surface over the scheduled interval.
struct _ExtendedVSCFilterAffineWork{Rows}
    rows::Rows
end

_vsc_affine_power_rows(model::_ExtendedVSCFilterAffineWork, _, _) = model.rows

function _vsc_filter_affine_invariant(r, winding, state, caps, rc, left, right, lcl)
    Z = _VSCAffineInterval
    h = Z(right) - Z(left)
    p = r.parameters
    valves = r.bridge_topology.valves
    dc = Z(r.dc_link_capacitor.v_prev)
    pad = Z(p.dc_source_voltage_v) / 40
    low, high = (dc-pad).lo, (dc+pad).hi
    low > 0 || return false
    cap = caps[1]
    drive = Z(p.dc_source_voltage_v)
    source = _vsc_filter_sqrt(Z(2)/3)*p.grid_line_line_rms_v*
        (Z(1)+abs(p.scenario.negative_sequence_voltage_ratio)+abs(p.scenario.zero_sequence_voltage_ratio)+
         sum(abs, p.scenario.harmonic_voltage_ratios; init=0.0))
    wind_bound = Z(maximum(abs,state) + (lcl ? 6.0 : 1.5))
    shunt_bound = lcl ? Z(maximum(c->_vsc_absmax(Z(c.v_prev)),r.shunt_capacitors) + 10) : Z(0)
    grid_bound = lcl ? Z(maximum(b->abs(b.i_prev),r.grid_filters)+2) : Z(0)
    forces = map(enumerate(winding)) do (j,b)
        load = lcl ? (j==4 ? Z(0) : shunt_bound) : source + p.grid_source_resistance_ohm*wind_bound
        Z(high)+load+b.r*wind_bound
    end
    inverse_l = map(b->Z(1)/b.l,winding)
    common = sum(f*l for (f,l) in zip(forces,inverse_l))/sum(inverse_l)
    all((Z(abs(i))+h*(f+common)*l).hi<wind_bound.lo
        for (i,f,l) in zip(state,forces,inverse_l)) || return false
    if lcl
        for (j,branch) in enumerate(r.grid_filters)
            shunt=r.shunt_capacitors[j]
            grid_rate=(shunt_bound+source+(Z(branch.r)+p.grid_source_resistance_ohm)*grid_bound)/branch.l
            shunt_rate=(wind_bound+grid_bound+p.filter.shunt_damping_conductance_s*shunt_bound)/shunt.c
            (abs(branch.i_prev)+h*grid_rate).hi<grid_bound.lo || return false
            (abs(shunt.v_prev)+h*shunt_rate).hi<shunt_bound.lo || return false
        end
    end
    branch_bound = map(valves) do v
        offset, g = Nonlinear._power_semiconductor_channel_current_jacobian(v,0.0)
        Z(abs(offset))+abs(g)*Z(high)+Z(high)/v.snubber.resistance_ohm
    end
    dc_in = (Z(low,high)-drive)*r.dc_source.g
    rail_rate=(Z(_vsc_absmax(dc_in))+(sum(branch_bound)+length(winding)*wind_bound)/2)/
        r.dc_link_capacitor.c
    (dc-h*rail_rate).lo>low && (dc+h*rail_rate).hi<high || return false
    # At either face of a port pair the other junction stays positive.
    # Integrate each RC envelope with its own time constant through h.
    ranges = map(eachindex(valves)) do j
        v=valves[j]
        exponent=0-h/(Z(v.snubber.resistance_ohm)*v.snubber.capacitance_f)
        decay=Z(prevfloat(exp(exponent.lo)),nextfloat(exp(exponent.hi)))
        old=Z(rc[j])
        (decay*old,decay*old+(1-decay)*Z(high))
    end
    for j in eachindex(winding)
        a,b=valves[2j-1],valves[2j]
        vf=Z(Nonlinear.power_semiconductor_forward_turn_on_voltage(a))
        ra=Z(1)/a.snubber.resistance_ohm
        rb=Z(1)/b.snubber.resistance_ohm
        c_a,c_b=ranges[2j-1],ranges[2j]
        offset,g=Nonlinear._power_semiconductor_channel_current_jacobian(a,0.0)
        at_knee=(Z(low)-vf-c_b[2])*rb+(c_a[1]-vf)*ra-wind_bound-
            (Z(offset)+g*vf)
        at_lower_zero=(Z(low)*g+offset)+(Z(low)-c_a[2])*ra+c_b[1]*rb-wind_bound
        (at_knee/(2cap)-rail_rate/2).lo>0 || return false
        (at_lower_zero/(2cap)-rail_rate/2).lo>0 || return false
    end
    return true
end

_vsc_filter_natural_candidate(args...) = nothing
_vsc_filter_graded_held_candidate(args...) = nothing
_vsc_filter_positive_held_candidate(args...) = nothing
_vsc_filter_multigraded_held_candidate(args...) = nothing

function _vsc_filter_sqrt(x::_VSCAffineInterval)
    return _VSCAffineInterval(prevfloat(sqrt(x.lo)),nextfloat(sqrt(x.hi)))
end

const _CERTIFIED_FILTER_PRECISION_CAPABILITY_ID = :certified_filter_flow_precision_carry
const _CERTIFIED_FILTER_PRECISION_MIN_VERSION = v"1.0.0"

function _certified_filter_backend_compatible(backend)
    backend === nothing && return false
    aimora = parentmodule(@__MODULE__)
    for cap in aimora.solver_capabilities(backend)
        if cap.id === _CERTIFIED_FILTER_PRECISION_CAPABILITY_ID &&
           cap.representation === :double_double_endpoint_carry &&
           cap.fidelity === :production &&
           cap.version >= _CERTIFIED_FILTER_PRECISION_MIN_VERSION
            return true
        end
    end
    return false
end

function _require_certified_filter_backend!()
    aimora = parentmodule(@__MODULE__)
    backend = aimora.active_solver_backend()
    backend === nothing && throw(ArgumentError(
        "certified_filter_flow requires an active AIMORA solver backend providing " *
        "capability $(_CERTIFIED_FILTER_PRECISION_CAPABILITY_ID) >= $(_CERTIFIED_FILTER_PRECISION_MIN_VERSION)",
    ))
    _certified_filter_backend_compatible(backend) || throw(ArgumentError(
        "active solver backend $(typeof(backend)) is incompatible with certified_filter_flow: " *
        "missing required capability $(_CERTIFIED_FILTER_PRECISION_CAPABILITY_ID) " *
        "(:double_double_endpoint_carry, :production, >= $(_CERTIFIED_FILTER_PRECISION_MIN_VERSION)); " *
        "upgrade the solver backend to a compatible paired revision before running certified_filter_flow",
    ))
    return nothing
end

function _extended_vsc_filter_affine_flow!(r,left,right;
        gate_time=something(Nonlinear.power_semiconductor_bridge_gate_transition_time(
            r.bridge_topology),Inf))
    _require_certified_filter_backend!()
    p=r.parameters
    series=p.filter.family===SwitchDetailedVSC.SeriesLFilter && p.wire_form===SwitchDetailedVSC.ThreeWireForm
    lcl=p.filter.family===SwitchDetailedVSC.LCLFilter && p.wire_form===SwitchDetailedVSC.FourWireForm
    (series || lcl) || return nothing
    gate_time>=right || return nothing
    layout=r.layout
    poles=lcl ? (layout.pole...,layout.neutral_pole) : layout.pole
    winding=lcl ? (r.converter_filters...,r.neutral_filter) : r.converter_filters
    valves=r.bridge_topology.valves
    pairs=length(winding)
    nvalves=2pairs
    length(valves)==nvalves || return nothing
    reversed=Int[]
    legacy=true
    for (j,node) in enumerate(poles)
        upper,lower=valves[2j-1],valves[2j]
        upper.a==layout.dc_positive && upper.b==node && lower.a==node && lower.b==layout.dc_negative || return nothing
        legacy &= upper.gate_driver.applied_on && upper.closed && !upper.reverse_diode_conducting &&
            !lower.gate_driver.applied_on && !lower.closed && !lower.reverse_diode_conducting
        for position in (2j-1,2j)
            valve=valves[position]
            valve isa Nonlinear.IGBTSwitch && valve.holding_current==0 || return nothing
            (!valve.closed || (valve.gate_driver.applied_on && !valve.reverse_diode_conducting)) ||
                return nothing
            if valve.reverse_diode_conducting
                push!(reversed,position)
            end
        end
    end
    junctions=map(valves) do valve
        f=valve.extended_fidelity
        f===nothing && return nothing
        f.channel_temperature_law === nothing || return nothing
        f.recovered_charge===nothing && f.turn_off_tail===nothing &&
            f.thermal===nothing && f.switching_energy===nothing || return nothing
        return f.junction_charge
    end
    any(isnothing,junctions) && return nothing
    voltage=map(q->q.previous_voltage_v,junctions)
    graded=findall(v->v<0,voltage)
    for (j,valve) in enumerate(valves)
        v=voltage[j]
        threshold=Nonlinear.power_semiconductor_forward_turn_on_voltage(valve)
        reverse_knee=-Nonlinear.power_semiconductor_reverse_turn_on_voltage(valve)
        admitted = j in reversed ? v<reverse_knee :
            valve.closed ? v>threshold :
            reverse_knee<v && v!=0 && (!valve.gate_driver.applied_on || v<threshold)
        admitted || return nothing
    end
    caps=map(q->q.zero_bias_capacitance_f,junctions)
    all(==(caps[1]),caps) || return nothing
    rc=map(v->v.snubber.capacitor_voltage_v,valves)
    rail=r.dc_link_capacitor.v_prev
    # The all-positive affine invariant uses this RC sign assumption.
    # The graded proof transports the signed physical RC states directly.
    (legacy ? all(v->0<=v<=rail,rc) : all(isfinite,rc)) || return nothing
    # The unsagged voltage and acceleration bounds remain conservative for
    # a constant attenuation. Refuse disconnected spans and unsplit edges.
    for source in r.grid_sources
        factor = _vsc_grid_span_multiplier(source,left,right-left)
        factor !== nothing && 0.0 <= factor <= 1.0 || return nothing
    end
    r.dc_source.value(left)==p.dc_source_voltage_v==r.dc_source.value(right) || return nothing
    direct=map(b->b.i_prev,winding)
    abs(sum(direct))<=1e-10 || return nothing
    for j in eachindex(valves)
        q,c=Nonlinear._power_semiconductor_junction_charge_capacitance(junctions[j],voltage[j])
        q==junctions[j].previous_charge_c && c==junctions[j].last_capacitance_f || return nothing
        # Both endpoints of each stored oriented voltage must name the same rail.
        abs(voltage[j]+voltage[isodd(j) ? j+1 : j-1]-rail)<=8eps(rail) || return nothing
    end
    result=setprecision(BigFloat,160) do
        if length(graded)>1 || (!isempty(graded) && isempty(reversed))
            return _vsc_filter_multigraded_held_candidate(r,winding,voltage,direct,rc,left,right,lcl,graded)
        elseif !isempty(reversed)
            return _vsc_filter_graded_held_candidate(r,winding,voltage,direct,rc,left,right,lcl,only(reversed))
        end
        if !legacy
            return _vsc_filter_positive_held_candidate(r,winding,voltage,direct,rc,left,right,lcl)
        end
        if _vsc_filter_affine_invariant(r,winding,direct,caps,rc,left,right,lcl)
            return _vsc_filter_affine_solution(r,winding,voltage,direct,rc,left,right,lcl)
        end
        natural = _vsc_filter_natural_candidate(r,winding,voltage,direct,rc,left,right,lcl)
        natural === nothing || return natural
        return _vsc_filter_positive_held_candidate(r,winding,voltage,direct,rc,left,right,lcl)
    end
    result===nothing && return nothing
    return _vsc_filter_affine_commit!(r,winding,poles,result,right,lcl)
end

@inline function _vsc_filter_midpoint_lo(z::_VSCAffineInterval)
    center = z.lo + (z.hi - z.lo) / 2
    hi = Float64(center)
    return Float64(center - BigFloat(hi))
end

function _vsc_filter_current_state_hi(r, winding, voltage, direct, rc, lcl)
    legs = length(winding)
    x = Float64[r.dc_link_capacitor.v_prev]
    for j in 1:legs
        push!(x, voltage[2j])
    end
    append!(x, direct)
    if lcl || r.shunt_capacitors !== nothing
        for c in something(r.shunt_capacitors, ())
            push!(x, c.v_prev)
        end
    end
    if lcl && r.grid_filters !== nothing
        for b in r.grid_filters
            push!(x, b.i_prev)
        end
    end
    append!(x, rc)
    return x
end

function _vsc_filter_active_state_lo(r, state_hi::Vector{Float64})
    n = length(state_hi)
    if hasproperty(r, :certified_state_hi) && hasproperty(r, :certified_state_lo) &&
            length(r.certified_state_hi) == n && length(r.certified_state_lo) == n &&
            r.certified_state_hi == state_hi
        return copy(r.certified_state_lo)
    end
    return zeros(Float64, n)
end

function _vsc_filter_junction_energy_bf(junction, v::BigFloat)
    c0 = BigFloat(junction.zero_bias_capacitance_f)
    v >= 0 && return (c0 * v * v) / 2
    vj = BigFloat(junction.junction_voltage_v)
    m = BigFloat(junction.grading_exponent)
    z = log1p((-v) / vj)
    return c0 * vj * vj * (
        expm1((BigFloat(2) - m) * z) / (BigFloat(2) - m) -
        expm1((BigFloat(1) - m) * z) / (BigFloat(1) - m)
    )
end

function _vsc_filter_stored_energy_bf(r, winding, x_hi::Vector{Float64}, x_lo::Vector{Float64}, lcl::Bool)
    legs = length(winding)
    valves = r.bridge_topology.valves
    x_bf(k) = BigFloat(x_hi[k]) + BigFloat(x_lo[k])
    v_dc = x_bf(1)
    energy = (BigFloat(r.dc_link_capacitor.c) * v_dc * v_dc) / 2
    for j in 1:legs
        iw = x_bf(1 + legs + j)
        energy += (BigFloat(winding[j].l) * iw * iw) / 2
    end
    idx = 1 + 2legs
    if lcl || r.shunt_capacitors !== nothing
        shunts = something(r.shunt_capacitors, ())
        for cap in shunts
            idx += 1
            vs = x_bf(idx)
            energy += (BigFloat(cap.c) * vs * vs) / 2
        end
    end
    if lcl && r.grid_filters !== nothing
        for branch in r.grid_filters
            idx += 1
            ig = x_bf(idx)
            energy += (BigFloat(branch.l) * ig * ig) / 2
        end
    end
    snub_offset = length(x_hi) - length(valves)
    for (j, valve) in enumerate(valves)
        vp = x_bf(1 + (j + 1) ÷ 2)
        vj = isodd(j) ? (v_dc - vp) : vp
        energy += _vsc_filter_junction_energy_bf(valve.extended_fidelity.junction_charge, vj)
        vs = x_bf(snub_offset + j)
        energy += (BigFloat(valve.snubber.capacitance_f) * vs * vs) / 2
    end
    return energy
end

function _vsc_filter_affine_chart(r,winding,voltage,direct,rc,left,lcl;
                                  opened=0,reversed=0,mode_override=nothing)
    Z=_VSCAffineInterval
    p=r.parameters
    scenario=p.scenario
    valves=r.bridge_topology.valves
    legs=length(winding)
    state_hi=_vsc_filter_current_state_hi(r,winding,voltage,direct,rc,lcl)
    state_lo=_vsc_filter_active_state_lo(r,state_hi)
    initial=[Z(state_hi[k])+Z(state_lo[k]) for k in eachindex(state_hi)]
    physical=length(initial)
    orders=(1,scenario.harmonic_orders...)
    n=physical+2length(orders)+1
    unit(j)=Z.(1:n .== j)
    harmonic=fill(Z(0),n,n)
    pi_=Z(prevfloat(BigFloat(pi)),nextfloat(BigFloat(pi)))
    omega=2pi_*p.frequency_hz
    crest=_vsc_filter_sqrt(Z(2)/3)*p.grid_line_line_rms_v
    source=[fill(Z(0),n) for _ in 1:3]
    for (k,order) in enumerate(orders)
        a=physical+2k-1
        b=a+1
        rate=order*omega
        harmonic[a,b]=0-rate
        harmonic[b,a]=rate
        angle=rate*Z(left)
        push!(initial,_vsc_affine_trig(cos,angle),_vsc_affine_trig(sin,angle))
        for j in 1:3
            phi=2*(j-1)*pi_/3
            cp=_vsc_affine_trig(cos,phi)
            sp=_vsc_affine_trig(sin,phi)
            if k==1
                source[j][a]=crest*((Z(1)+scenario.negative_sequence_voltage_ratio)*cp+scenario.zero_sequence_voltage_ratio)
                source[j][b]=crest*(Z(1)-scenario.negative_sequence_voltage_ratio)*sp
            else
                sign=mod(order,6)==5 ? -1 : 1
                source[j][a]=crest*scenario.harmonic_voltage_ratios[k-1]*cp
                source[j][b]=crest*scenario.harmonic_voltage_ratios[k-1]*sign*sp
            end
        end
    end
    # Scale the entire phase waveform before forming grid currents and work.
    # Preserve the original interval widths for unaffected phases.
    for j in eachindex(source)
        factor = _extended_vsc_grid_fault_multiplier(r.grid_sources[j],left)
        factor == 1.0 || (source[j] .*= factor)
    end
    push!(initial,Z(1))
    rail=unit(1)
    poles=map(j->unit(1+j),1:legs)
    coils=map(j->unit(1+legs+j),1:legs)
    shunt=map(j->unit(1+2legs+j),1:3)
    gridcoil=lcl ? map(j->unit(4+2legs+j),1:3) : coils[1:3]
    snubber=map(j->unit(physical-length(valves)+j),eachindex(valves))
    volt=map(eachindex(valves)) do j
        pole=poles[(j+1)÷2]
        isodd(j) ? rail-pole : pole
    end
    modes=map(eachindex(valves)) do j
        mode_override===nothing || return mode_override[j]
        j==reversed && return :reverse
        j==opened && return :open
        return valves[j].closed ? :forward : valves[j].reverse_diode_conducting ? :reverse : :open
    end
    channel=map(eachindex(valves)) do j
        offset,g=if j==reversed || (mode_override!==nothing && modes[j]===:reverse)
            diode=valves[j].antiparallel_diode
            (diode.forward_voltage_v*diode.on_conductance_s,diode.on_conductance_s)
        elseif j==opened || (mode_override!==nothing && modes[j]===:open)
            (0.0,valves[j].off_conductance)
        elseif mode_override!==nothing
            (-valves[j].forward_voltage_drop_v*valves[j].on_conductance,valves[j].on_conductance)
        else
            Nonlinear._power_semiconductor_channel_current_jacobian(valves[j],0.0)
        end
        volt[j].*g+unit(n).*offset
    end
    snub=map(j->(volt[j]-snubber[j])./valves[j].snubber.resistance_ohm,eachindex(valves))
    currents=map(+,channel,snub)
    dc_source=unit(n).*p.dc_source_voltage_v
    dc=(dc_source-rail).*r.dc_source.g
    c=Z(valves[1].extended_fidelity.junction_charge.zero_bias_capacitance_f)
    rail_rate=(dc-(sum(currents)+sum(coils))./2)./Ref(Z(r.dc_link_capacitor.c)+legs*c/2)
    harmonic[1,:]=rail_rate
    for j in 1:legs
        harmonic[1+j,:]=rail_rate./2+(currents[2j-1]-currents[2j]-coils[j])./Ref(2c)
    end
    grid=map(1:3) do j
        g=Z(1)/r.grid_sources[j].resistance_ohm
        load=Z(r.grid_loads[j].g)
        (gridcoil[j]+source[j].*Ref(g))./Ref(g+load)
    end
    load=lcl ? (shunt...,fill(Z(0),n)) : Tuple(grid)
    forces=map(j->poles[j]-load[j]-coils[j].*winding[j].r,1:legs)
    inverse_l=map(b->Z(1)/b.l,winding)
    common=sum(forces[j].*Ref(inverse_l[j]) for j in 1:legs)./Ref(sum(inverse_l))
    for j in 1:legs
        harmonic[1+legs+j,:]=(forces[j]-common).*Ref(inverse_l[j])
    end
    if lcl
        for j in 1:3
            cb=r.shunt_capacitors[j]
            gb=r.grid_filters[j]
            harmonic[1+2legs+j,:]=(coils[j]-gridcoil[j]-shunt[j].*r.shunt_damping[j].g)./cb.c
            harmonic[4+2legs+j,:]=(shunt[j]-grid[j]-gridcoil[j].*gb.r)./gb.l
        end
    end
    for j in eachindex(valves)
        harmonic[physical-length(valves)+j,:]=snub[j]./valves[j].snubber.capacitance_f
    end
    ac=map(j->(source[j]-grid[j])./r.grid_sources[j].resistance_ohm,1:3)
    work=[(dc_source,dc),((source[j],ac[j]) for j in 1:3)...,
           (dc_source-rail,dc),((source[j]-grid[j],ac[j]) for j in 1:3)...,
           ((coils[j],coils[j].*winding[j].r) for j in 1:legs)...]
    if lcl
        append!(work,((gridcoil[j],gridcoil[j].*r.grid_filters[j].r) for j in 1:3))
    end
    append!(work,((grid[j],grid[j].*r.grid_loads[j].g) for j in 1:3))
    if lcl
        append!(work,((shunt[j],shunt[j].*r.shunt_damping[j].g) for j in 1:3))
    end
    channels_first=length(work)+1
    append!(work,zip(volt,channel))
    snubbers_first=length(work)+1
    append!(work,((snub[j],snub[j].*valves[j].snubber.resistance_ohm) for j in eachindex(valves)))

    return (;generator=harmonic,state=initial,physical,grid,volt,work,channels_first,snubbers_first,modes)
end

function _vsc_filter_affine_solution(r,winding,voltage,direct,rc,left,right,lcl)
    Z=_VSCAffineInterval
    chart=_vsc_filter_affine_chart(r,winding,voltage,direct,rc,left,lcl)
    (;generator,state,physical,grid,volt,work,channels_first,snubbers_first)=chart
    valves=r.bridge_topology.valves
    duration=Z(right)-Z(left)
    endpoint=_vsc_affine_matvec(_vsc_affine_exponential(generator,duration),state)
    represent(v)=Float64(v.lo+(v.hi-v.lo)/2)
    endings=map(represent,endpoint[1:physical])
    endings_lo=map(_vsc_filter_midpoint_lo,endpoint[1:physical])
    endpoint_grid=map(row->represent(sum(row.*endpoint)),grid)
    v_end=map(row->sum(row.*endpoint),volt)
    for j in eachindex(valves)
        threshold=isodd(j) ? Nonlinear.power_semiconductor_forward_turn_on_voltage(valves[j]) : 0.0
        v_end[j].lo>threshold || return nothing
    end
    integrals=_vsc_affine_signed_work(_ExtendedVSCFilterAffineWork(work),generator,state,left,right;duration)
    work_values=map(represent,integrals)
    work_scale=max(sum(abs,work_values),eps())
    sum(nextfloat(Float64(_vsc_absmax(v-Z(x)))) for (v,x) in zip(integrals,work_values))<=1e-6*work_scale ||
        return nothing
    return (;endings,endings_lo,endpoint_grid,work=work_values,channels_first,snubbers_first)
end

function _vsc_filter_set_storage!(r,winding,poles,result,lcl)
    x=result.endings
    n=length(winding)
    v=_extended_vsc_linear_system(r).v
    layout=r.layout
    v[layout.dc_positive]=v[layout.dc_negative]+x[1]
    r.dc_link_capacitor.v_prev=x[1]
    for j in 1:n
        v[poles[j]]=v[layout.dc_negative]+x[1+j]
        winding[j].i_prev=winding[j].i_last=x[1+n+j]
    end
    for j in 1:3
        neutral=iszero(layout.grid_neutral) ? 0.0 : v[layout.grid_neutral]
        v[layout.grid[j]]=neutral+result.endpoint_grid[j]
        if lcl
            cap=r.shunt_capacitors[j]
            cap.v_prev=x[1+2n+j]
            v[layout.filter[j]]=neutral+cap.v_prev
            coil=r.grid_filters[j]
            coil.i_prev=coil.i_last=x[4+2n+j]
        end
    end
    valves=r.bridge_topology.valves
    for (j,valve) in enumerate(valves)
        z=isodd(j) ? x[1]-x[1+(j+1)÷2] : x[1+(j+1)÷2]
        junction=valve.extended_fidelity.junction_charge
        q,c=Nonlinear._power_semiconductor_junction_charge_capacitance(junction,z)
        junction.previous_voltage_v=z
        junction.previous_charge_c=junction.last_charge_c=q
        junction.last_capacitance_f=c
        valve.snubber.capacitor_voltage_v=x[length(x)-length(valves)+j]
    end
    return nothing
end

function _vsc_filter_commit_event!(r,winding,poles,event,lcl)
    direction = if event.kind === :forward_extinction || event.kind === :reverse_onset
        -1
    elseif event.kind === :reverse_extinction || event.kind === :forward_onset
        1
    else
        throw(EMTHybridGuardCertificationError(:junction_channel,event.clock,event.clock,
            "unknown certified filter event"))
    end
    _vsc_filter_set_storage!(r,winding,poles,event,lcl)
    _resolve_extended_vsc_boundary!(r,event.clock)
    valve=r.bridge_topology.valves[event.position]
    junction=valve.extended_fidelity.junction_charge
    charge=junction.previous_charge_c
    incoming=junction.last_displacement_current_a/junction.last_capacitance_f
    if event.kind === :forward_extinction
        Nonlinear.apply_power_semiconductor_forward_extinction!(valve,event.clock)
    elseif event.kind === :forward_onset
        (!valve.closed && !valve.reverse_diode_conducting && valve.gate_driver.applied_on) ||
            throw(EMTHybridGuardCertificationError(:junction_channel,event.clock,event.clock,
                "forward onset lost its armed open-side state"))
        Nonlinear.apply_power_semiconductor_forward_turn_on!(valve,event.clock)
    elseif event.kind === :reverse_extinction
        diode=valve.antiparallel_diode
        residual=(junction.previous_voltage_v+diode.forward_voltage_v)*diode.on_conductance_s
        abs(residual)<=1e-10 || throw(EMTHybridGuardCertificationError(
            :junction_channel,event.clock,event.clock,"reverse extinction lost its current root"))
        Nonlinear.apply_power_semiconductor_reverse_extinction!(valve,event.clock)
    else
        Nonlinear.apply_power_semiconductor_reverse_turn_on!(valve,event.clock)
    end
    _resolve_extended_vsc_boundary!(r,event.clock)
    outgoing=junction.last_displacement_current_a/junction.last_capacitance_f
    direction*incoming>0 && direction*outgoing>0 || throw(EMTHybridGuardCertificationError(
        :junction_channel,event.clock,event.clock,"filter event lost its directed right limit"))
    return (;event.position,event.kind,event.clock,charge,incoming,outgoing)
end

function _vsc_filter_affine_commit!(r,winding,poles,result,right,lcl)
    valves=r.bridge_topology.valves
    start_voltage=map(v->v.extended_fidelity.junction_charge.previous_voltage_v,valves)
    start_direct=map(b->b.i_prev,winding)
    start_rc=map(v->v.snubber.capacitor_voltage_v,valves)
    start_hi=_vsc_filter_current_state_hi(r,winding,start_voltage,start_direct,start_rc,lcl)
    start_lo=_vsc_filter_active_state_lo(r,start_hi)
    events=map(event->_vsc_filter_commit_event!(r,winding,poles,event,lcl),get(result,:events,()))
    _vsc_filter_set_storage!(r,winding,poles,result,lcl)
    work=result.work
    for (j,valve) in enumerate(valves)
        valve.semiconductor_dissipated_energy_j+=work[result.channels_first+j-1]
        valve.snubber.dissipated_energy_j+=work[result.snubbers_first+j-1]
    end
    _resolve_extended_vsc_boundary!(r,right)
    _require_extended_vsc_channel_mode!(r,right)
    end_hi=Float64.(result.endings)
    hasproperty(result,:endings_lo) || throw(EMTHybridGuardCertificationError(
        :junction_channel,right,right,
        "certified filter backend returned endpoint state without double-double carry (`endings_lo`)",
    ))
    end_lo=Float64.(result.endings_lo)
    length(end_lo)==length(end_hi) || throw(EMTHybridGuardCertificationError(
        :junction_channel,right,right,
        "certified filter backend returned mismatched `endings_lo` length",
    ))
    delta_bf,external_bf,losses_bf,residual_bf = setprecision(BigFloat,160) do
        e0=_vsc_filter_stored_energy_bf(r,winding,start_hi,start_lo,lcl)
        e1=_vsc_filter_stored_energy_bf(r,winding,end_hi,end_lo,lcl)
        d_bf=e1-e0
        ext_bf=sum(BigFloat,view(work,1:4))
        los_bf=sum(BigFloat,view(work,5:length(work)))
        return d_bf,ext_bf,los_bf,ext_bf-los_bf-d_bf
    end
    delta=Float64(delta_bf)
    external=Float64(external_bf)
    losses=Float64(losses_bf)
    residual=Float64(residual_bf)
    abs(residual)<=1e-6*max(abs(external),abs(losses)+abs(delta),eps()) ||
        throw(EMTHybridGuardCertificationError(:junction_channel,right,right,
            "affine filter work fails stored-energy balance"))
    if hasproperty(r,:certified_state_hi) && hasproperty(r,:certified_state_lo)
        resize!(r.certified_state_hi,length(end_hi))
        copyto!(r.certified_state_hi,end_hi)
        resize!(r.certified_state_lo,length(end_lo))
        copyto!(r.certified_state_lo,end_lo)
    end
    r.cumulative_energy_residual_j+=residual
    return (;events,work,delta,method=get(result,:method,isempty(events) ? :certified_filter_affine : :certified_filter_natural))
end

# For a passive fixed-mode electrical chart, the energy norm of the
# acceleration grows at most by the norm of the differentiated sources.
# Bounds on all individual voltage curvatures follow from that same norm.
function _vsc_filter_affine_curvature(r,winding,chart,accel,dt,lcl)
    Z=_VSCAffineInterval
    square(x)=x*x
    legs=length(winding)
    valves=r.bridge_topology.valves
    energy=Z(r.dc_link_capacitor.c)*square(Z(_vsc_absmax(accel[1])))
    for j in eachindex(valves)
        v=valves[j]
        cap=v.extended_fidelity.junction_charge.zero_bias_capacitance_f
        aval=Z(_vsc_absmax(sum(chart.volt[j].*accel)))
        avrc=Z(_vsc_absmax(accel[chart.physical-length(valves)+j]))
        energy+=cap*square(aval)+v.snubber.capacitance_f*square(avrc)
    end
    for j in 1:legs
        energy+=winding[j].l*square(Z(_vsc_absmax(accel[1+legs+j])))
    end
    if lcl
        for j in 1:3
            energy+=r.shunt_capacitors[j].c*square(Z(_vsc_absmax(accel[1+2legs+j])))
            energy+=r.grid_filters[j].l*square(Z(_vsc_absmax(accel[4+2legs+j])))
        end
    end
    p=r.parameters
    scenario=p.scenario
    pi_=Z(prevfloat(BigFloat(pi)),nextfloat(BigFloat(pi)))
    omega=2pi_*p.frequency_hz
    source_accel=square(omega)*_vsc_filter_sqrt(Z(2)/3)*p.grid_line_line_rms_v*
        (Z(1)+abs(scenario.negative_sequence_voltage_ratio)+abs(scenario.zero_sequence_voltage_ratio)+
         sum(square(Z(k))*abs(v) for (k,v) in zip(scenario.harmonic_orders,scenario.harmonic_voltage_ratios);init=Z(0)))
    # Elimination of the grid load attenuates the source by a factor
    # at most one. The winding KCL projection is orthogonal in L.
    source_windings=lcl ? r.grid_filters : r.converter_filters
    norm_rate=source_accel*_vsc_filter_sqrt(sum(Z(1)/w.l for w in source_windings))
    cmin=minimum(v->v.extended_fidelity.junction_charge.zero_bias_capacitance_f,valves)
    return ((_vsc_filter_sqrt(Z(max(0,energy.hi)))+dt*norm_rate)/_vsc_filter_sqrt(Z(cmin))).hi
end

function _vsc_filter_affine_forward_bracket(r,winding,chart,left,right,lcl; grade=0)
    Z=_VSCAffineInterval
    A=chart.generator
    square=_vsc_affine_matmul(A,A)
    span=Z(BigFloat(right)-BigFloat(left))
    valves=r.bridge_topology.valves
    knees=map(eachindex(valves)) do j
        isodd(j) && j!=grade ? Nonlinear.power_semiconductor_forward_turn_on_voltage(valves[j]) : 0.0
    end
    rows=copy(chart.volt)
    if grade!=0
        # The exact reset is at the forward knee. Retain the opposite
        # forward guard as a rival while searching for the grading join.
        push!(rows,map(v->0-v,chart.volt[grade]))
        push!(knees,-Nonlinear.power_semiconductor_forward_turn_on_voltage(valves[grade]))
    end
    guards(x)=[sum(row.*x)-k for (row,k) in zip(rows,knees)]
    transitions=Dict{Int,Matrix{Z}}()
    function scan(lo,hi,inlet,endpoint,depth)
        h=Z(hi-lo)
        low,high=guards(inlet),guards(endpoint)
        rates=_vsc_affine_matvec(A,inlet)
        curvature=_vsc_filter_affine_curvature(r,winding,chart,_vsc_affine_matvec(square,inlet),h,lcl)
        change=(Z(curvature)*h).hi
        interpolation=(Z(curvature)*h*h/8).hi
        signs=map(rows) do row
            slope=sum(row.*rates)
            slope+Z(-change,change)
        end
        separated=map(low,high,signs) do a,b,d
            if d.hi<0
                return b.lo>0
            elseif d.lo>0
                return a.lo>0
            end
            return min(a.lo,b.lo)>interpolation
        end
        grade!=0 && iszero(lo) && signs[end].lo>0 && (separated[end]=true)
        all(separated) && return :clear
        count(!,separated)==1 && h.hi<=HybridEventPolicy().root_time_tolerance_s && begin
            j=findfirst(!,separated)
            if (grade==0 ? j<=length(valves) && isodd(j) : j==grade) &&
                    low[j].lo>0 && high[j].hi<0 && signs[j].hi<0
                return (;position=j,lower=lo,upper=hi,incoming=signs[j],low=low[j],high=high[j])
            end
        end
        depth>=24 && return nothing
        mid=(lo+hi)/2
        advance=get!(transitions,depth) do
            _vsc_affine_exponential(A,h/2)
        end
        center=_vsc_affine_matvec(advance,inlet)
        first=scan(lo,mid,inlet,center,depth+1)
        return first===:clear ? scan(mid,hi,center,endpoint,depth+1) : first
    end
    endpoint=_vsc_affine_matvec(_vsc_affine_exponential(A,span),chart.state)
    return scan(BigFloat(0),span.hi,chart.state,endpoint,0)
end

function _vsc_filter_refine_affine_clock(chart,bracket,knee)
    Z=_VSCAffineInterval
    A=chart.generator
    evaluate(t)=_vsc_affine_matvec(_vsc_affine_exponential(A,t),chart.state)
    lo,hi=bracket.lower,bracket.upper
    row=chart.volt[bracket.position]
    for _ in 1:56
        mid=(lo+hi)/2
        g=sum(row.*evaluate(Z(mid)))-knee
        if g.lo>0
            lo=mid
        elseif g.hi<0
            hi=mid
        else
            break
        end
        hi-lo<=big"1e-24" && break
    end
    event=(lo+hi)/2
    radius=max(event-lo,hi-event)
    center=evaluate(Z(event))
    enclosure=_vsc_affine_matvec(_vsc_affine_exponential(A,Z(-radius,radius)),center)
    return (;event,lo,hi,radius,enclosure)
end

function _vsc_filter_affine_reset_chart(r,winding,chart,bracket,voltage,direct,rc,left,lcl)
    Z=_VSCAffineInterval
    j=bracket.position
    valve=r.bridge_topology.valves[j]
    knee=Nonlinear.power_semiconductor_forward_turn_on_voltage(valve)
    (;event,lo,hi,radius,enclosure)=_vsc_filter_refine_affine_clock(chart,bracket,knee)
    A=chart.generator
    row=chart.volt[j]
    target=_vsc_filter_affine_chart(r,winding,voltage,direct,rc,left,lcl;opened=j)
    incoming=sum(row.*_vsc_affine_matvec(A,enclosure))
    outgoing=sum(row.*_vsc_affine_matvec(target.generator,enclosure))
    incoming.hi<0 && outgoing.hi<0 || return nothing
    work=_vsc_affine_signed_work(_ExtendedVSCFilterAffineWork(chart.work),A,chart.state,
        left,left;duration=Z(event))
    after=merge(target,(;state=enclosure))
    return (;after,event,lo,hi,radius,incoming,outgoing,work)
end
