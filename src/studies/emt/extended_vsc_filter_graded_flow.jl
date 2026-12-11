# The affine electrical chart already contains the full fixed-mode currents
# and source dynamics. A change in one junction capacitance is rank one in
# its physical charge mass matrix. This evaluates the graded dynamics
# without changing the branch equations in either filter topology.
function _vsc_filter_graded_mass_column(runtime, position)
    valves=runtime.bridge_topology.valves
    count=length(valves)÷2
    cap=valves[1].extended_fidelity.junction_charge.zero_bias_capacitance_f
    rail_mass=runtime.dc_link_capacitor.c+count*cap/2
    leg=(position+1)÷2
    rail_coefficient=inv(2rail_mass)
    pole_coefficient=iseven(position) ? inv(2cap) : -inv(2cap)
    column=fill(rail_coefficient/2,count+1)
    column[1]=rail_coefficient
    column[1+leg]+=pole_coefficient
    return column
end

function _vsc_filter_graded_model(runtime, chart, position)
    midpoint(v)=Float64(v.lo+(v.hi-v.lo)/2)
    incidence=map(midpoint,chart.volt[position])
    column=_vsc_filter_graded_mass_column(runtime,position)
    sensitivity=sum(incidence[j]*column[j] for j in eachindex(column))
    junction=runtime.bridge_topology.valves[position].extended_fidelity.junction_charge
    return (;generator=map(midpoint,chart.generator),incidence,column,sensitivity,junction,
        work=map(pair->map(row->map(midpoint,row),pair),chart.work))
end

function _vsc_filter_graded_rate!(out,state,model)
    n=length(model.incidence)
    for i in 1:n
        out[i]=sum(model.generator[i,j]*state[j] for j in 1:n)
    end
    v=sum(model.incidence[j]*state[j] for j in 1:n)
    cap=Nonlinear.power_semiconductor_junction_capacitance(model.junction,v)
    delta=cap-model.junction.zero_bias_capacitance_f
    denominator=1+delta*model.sensitivity
    denominator>0 || return false
    dv=sum(model.incidence[j]*out[j] for j in 1:n)
    correction=delta*dv/denominator
    for j in eachindex(model.column)
        out[j]-=model.column[j]*correction
    end
    for (j,(left,right)) in enumerate(model.work)
        out[n+j]=sum(left[k]*state[k] for k in 1:n)*sum(right[k]*state[k] for k in 1:n)
    end
    return true
end
