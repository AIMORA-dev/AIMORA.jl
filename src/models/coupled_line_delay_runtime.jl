export CoupledLineDelayRuntimePreparation, CoupledLineDelayRuntimeState

struct CoupledLineDelayRuntimePreparation
    settings::CoupledLineRuntimeSettings
    phase_order::Vector{Symbol}
    model::CoupledLineDelayModel
    source_frequency_band_hz::Tuple{Float64,Float64}
    companion_admittance_s::Matrix{Float64}
    modal_voltage_inverse::Matrix{Float64}
    delay_steps::Matrix{Int}
    delay_fractions::Vector{Float64}
    history_length::Int
    section_shunt_s::Matrix{Float64}
    section_resistance_ohm::Matrix{Float64}
    section_residues_ohm::Vector{Matrix{Float64}}
    local_node_inverse_ohm::Matrix{Float64}
    local_series_inverse_s::Matrix{Float64}
    residue_old_gain::Vector{Float64}
    residue_midpoint_gain::Vector{Float64}
    deterministic_signature_sha256::String
end

function prepare_coupled_line_runtime(fit::CoupledLineDelayFitResult,
    settings::CoupledLineRuntimeSettings)
    settings.prewarp_frequency_hz === nothing ||
        throw(ArgumentError("prewarp is unavailable with explicit coupled line delays"))
    model = deepcopy(fit.model)
    response = fit.source_response
    fit.deterministic_signature_sha256 == CoupledLineFitting._coupled_line_delay_fit_signature(
        model,response,fit.relative_fit_tolerance) ||
        throw(ArgumentError("coupled delay fit changed since certification"))
    dt = settings.timestep_s
    band = extrema(fit.source_response.frequencies_hz)
    top_clock = pi*last(band)*dt
    top_clock < pi/2 && tan(top_clock)/top_clock-1 <= settings.maximum_relative_frequency_warp ||
        throw(ArgumentError("timestep exceeds coupled delay runtime frequency-warp limit"))
    delay = model.modal_half_section_delay_s ./ dt
    all(>=(1.0),delay) ||
        throw(ArgumentError("timestep must not exceed the shortest coupled half-section delay"))
    shortest = minimum(delay)
    sections = model.section_count
    # Allocate integer minimum delays along the spatial grid. Round cumulative
    # distance, keeping the schedule symmetric and each endpoint reflection
    # prefix at or after its physical minimum delay.
    prefix = ceil.(Int, (0:sections) .* shortest)
    full_steps = 2last(prefix)
    if any(prefix[k+1] + ceil(Int,(2sections-k)*shortest) > full_steps
           for k in 0:sections-1)
        prefix[end] += 1
    end
    baseline = vcat(diff(prefix),reverse(diff(prefix)))
    extra = delay .- shortest
    extra_steps = floor.(Int,extra)
    delay_steps = extra_steps .+ transpose(baseline)
    delay_fractions = extra .- extra_steps
    phase_count = length(model.phase_order)
    unit = Matrix{Float64}(I,phase_count,phase_count)
    voltage_inverse = model.modal_voltage_per_sqrt_w \ unit
    line_conductance = model.modal_current_per_sqrt_w*voltage_inverse
    line_conductance = (line_conductance+transpose(line_conductance))/2
    section_length = model.length_m/model.section_count
    shunt = (section_length/2) .* (model.shunt_factor_s_per_m*transpose(model.shunt_factor_s_per_m))
    resistance = section_length .* (model.resistance_factor_ohm_per_m*transpose(model.resistance_factor_ohm_per_m))
    residues = [section_length .* (factor*transpose(factor)) for factor in model.residue_factors_ohm_per_m]
    rate_clock = model.rates_per_s .* (dt/2)
    old_gain = (1 .- rate_clock)./(1 .+ rate_clock)
    midpoint_gain = rate_clock./(1 .+ rate_clock)
    node_matrix = Symmetric(line_conductance+shunt)
    node_inverse = cholesky(node_matrix) \ unit
    series = copy(resistance)
    for (matrix,b) in zip(residues,midpoint_gain)
        series .+= (1-b) .* matrix
    end
    series_matrix = Symmetric(series + 2node_inverse)
    for matrix in (node_matrix,series_matrix)
        cond(matrix) <= settings.maximum_condition_number ||
            throw(ArgumentError("coupled delay runtime companion is ill-conditioned"))
    end
    series_inverse = cholesky(series_matrix) \ unit
    ports = [line_conductance zero(line_conductance);zero(line_conductance) line_conductance]
    signature = _runtime_sha256() do io
        _write_runtime_values(io, (settings.deterministic_signature_sha256, model.length_m,
            model.section_count, length(model.phase_order), length(model.rates_per_s), band...))
        for values in (model.phase_order, model.reference_impedance_ohm,
            model.modal_voltage_per_sqrt_w, model.modal_current_per_sqrt_w,
            model.modal_half_section_delay_s, resistance, shunt, model.rates_per_s, residues...)
            _write_runtime_values(io,values)
        end
    end
    prepared = CoupledLineDelayRuntimePreparation(settings,copy(model.phase_order),model,band,
        ports,voltage_inverse,delay_steps,delay_fractions,maximum(delay_steps)+2,
        shunt,resistance,residues,node_inverse,series_inverse,old_gain,midpoint_gain,signature)
    error = maximum(zip(response.frequencies_hz,response.scattering_matrices)) do (frequency,target)
        value = coupled_line_runtime_discrete_response(prepared,frequency)
        opnorm(value-target)/max(opnorm(target),1.0e-12)
    end
    error <= fit.relative_fit_tolerance ||
        throw(ArgumentError("coupled delay timestep fails the discrete full-port accuracy gate: $error"))
    return prepared
end

mutable struct CoupledLineDelayRuntimeState
    preparation::CoupledLineDelayRuntimePreparation
    left_history::Array{Float64,3}
    outgoing_history::Array{Float64,3}
    previous_local_voltage_v::Matrix{Float64}
    previous_series_current_a::Matrix{Float64}
    relaxation_current_a::Array{Float64,3}
    terminal_voltage_v::Vector{Float64}
    terminal_current_a::Vector{Float64}
    history_current_a::Vector{Float64}
    accepted_step_count::Int
    accepted_time_s::Float64
    in_flight_energy_j::Float64
    relaxation_energy_j::Float64
    dissipated_energy_j::Float64
    terminal_work_j::Float64
    maximum_kcl_residual_a::Float64
end

function coupled_line_runtime_state(preparation::CoupledLineDelayRuntimePreparation)
    n = length(preparation.phase_order)
    sections = preparation.model.section_count
    return CoupledLineDelayRuntimeState(preparation,
        zeros(n,4sections,preparation.history_length),
        zeros(n,4sections,preparation.history_length),
        zeros(n,2sections),zeros(n,sections),zeros(n,length(preparation.section_residues_ohm),sections),
        zeros(2n),zeros(2n),zeros(2n),0,0.0,0.0,0.0,0.0,0.0,0.0)
end

function _coupled_delay_waves(state::CoupledLineDelayRuntimeState, tick::Int; right=false)
    prep = state.preparation
    history = state.outgoing_history
    endpoints = right ? history : state.left_history
    incoming = Matrix{Float64}(undef,size(history,1),size(history,2))
    power = 0.0
    interpolation_loss = 0.0
    for port in axes(incoming,2)
        opposite = isodd(port) ? port+1 : port-1
        for phase in axes(incoming,1)
            lag = prep.delay_steps[phase,cld(port,2)]
            fraction = prep.delay_fractions[phase]
            first = endpoints[phase,opposite,mod1(tick-lag,prep.history_length)]
            second = endpoints[phase,opposite,mod1(tick-lag-1,prep.history_length)]
            third = history[phase,opposite,mod1(tick-lag-2,prep.history_length)]
            previous = history[phase,opposite,mod1(tick-lag-1,prep.history_length)]
            mid_a,mid_b = (first+previous)/2,(second+third)/2
            incoming[phase,port] = (1-fraction)*first + fraction*second
            power += (1-fraction)*mid_a^2 + fraction*mid_b^2
            interpolation_loss += fraction*(1-fraction)*(mid_a-mid_b)^2
        end
    end
    return incoming,power,interpolation_loss
end

function _coupled_delay_terminal_history(prep,incoming)
    current = prep.model.modal_current_per_sqrt_w
    return -2 .* vcat(current*first(eachcol(incoming)),current*last(eachcol(incoming)))
end

"""
Advance the coupled delayed line from accepted terminal voltages. All delayed
waves are known before the solve. The section series and shunt equations are
solved locally, and signed power is integrated at the step midpoint. The
fractional delay is a parallel pair of integer delays with weights summing to
one; recombining the two paths adds the recorded interpolation loss.
"""
function accept_coupled_line_runtime_step!(state::CoupledLineDelayRuntimeState,voltage)
    prep = state.preparation
    n = length(prep.phase_order)
    input = Float64.(collect(voltage))
    length(input)==2n && all(isfinite,input) ||
        throw(ArgumentError("coupled delay terminal voltage must contain finite values at both ports"))
    tick = state.accepted_step_count+1
    incoming,leaving_power,interpolation_loss = _coupled_delay_waves(state,tick)
    outgoing = similar(incoming)
    currents = similar(state.previous_series_current_a)
    local_voltage = similar(state.previous_local_voltage_v)
    relaxation = similar(state.relaxation_current_a)
    excitation = prep.model.modal_current_per_sqrt_w
    outgoing[:,1] = prep.modal_voltage_inverse*input[1:n] - incoming[:,1]
    outgoing[:,end] = prep.modal_voltage_inverse*input[n+1:2n] - incoming[:,end]
    section_dissipation = 0.0
    new_storage = 0.0
    worst_kcl = 0.0
    for cell in axes(currents,2)
        left,right = 4cell-2,4cell-1
        v_left,v_right = 2cell-1,2cell
        left_source = 2excitation*incoming[:,left]
        right_source = 2excitation*incoming[:,right]
        previous_current = state.previous_series_current_a[:,cell]
        history_voltage = zeros(n)
        for k in eachindex(prep.section_residues_ohm)
            predicted = prep.residue_old_gain[k]*state.relaxation_current_a[:,k,cell] +
                prep.residue_midpoint_gain[k]*previous_current
            relaxation[:,k,cell] = predicted
            history_voltage .-= prep.section_residues_ohm[k]*predicted
        end
        current = prep.local_series_inverse_s *
            (prep.local_node_inverse_ohm*(left_source-right_source)-history_voltage)
        currents[:,cell] = current
        vl = prep.local_node_inverse_ohm*(left_source-current)
        vr = prep.local_node_inverse_ohm*(right_source+current)
        local_voltage[:,v_left] = vl
        local_voltage[:,v_right] = vr
        outgoing[:,left] = prep.modal_voltage_inverse*vl-incoming[:,left]
        outgoing[:,right] = prep.modal_voltage_inverse*vr-incoming[:,right]
        if cell < size(currents,2)
            outgoing[:,right+1] = incoming[:,right+2]
            outgoing[:,right+2] = incoming[:,right+1]
        end
        midpoint_current = (previous_current+current)/2
        midpoint_left = (state.previous_local_voltage_v[:,v_left]+vl)/2
        midpoint_right = (state.previous_local_voltage_v[:,v_right]+vr)/2
        section_dissipation += dot(midpoint_current,prep.section_resistance_ohm*midpoint_current) +
            dot(midpoint_left,prep.section_shunt_s*midpoint_left) +
            dot(midpoint_right,prep.section_shunt_s*midpoint_right)
        for k in eachindex(prep.section_residues_ohm)
            matrix = prep.section_residues_ohm[k]
            relaxation[:,k,cell] .+= prep.residue_midpoint_gain[k]*current
            residue_current = relaxation[:,k,cell]
            dissipative = midpoint_current-(residue_current+state.relaxation_current_a[:,k,cell])/2
            section_dissipation += dot(dissipative,matrix*dissipative)
            new_storage += dot(residue_current,matrix*residue_current)/(2prep.model.rates_per_s[k])
        end
        left_kcl = excitation*(outgoing[:,left]-incoming[:,left]) +
            prep.section_shunt_s*vl + current
        right_kcl = excitation*(outgoing[:,right]-incoming[:,right]) +
            prep.section_shunt_s*vr - current
        worst_kcl = max(worst_kcl,maximum(abs,left_kcl),maximum(abs,right_kcl))
    end
    terminal_current = prep.companion_admittance_s*input+_coupled_delay_terminal_history(prep,incoming)
    midpoint_voltage = (state.terminal_voltage_v+input)/2
    midpoint_current = (state.terminal_current_a+terminal_current)/2
    dt = prep.settings.timestep_s
    step_work = dt*dot(midpoint_voltage,midpoint_current)
    step_loss = dt*(section_dissipation+interpolation_loss)
    previous_waves = view(state.outgoing_history,:,:,mod1(tick-1,prep.history_length))
    in_flight = state.in_flight_energy_j + dt*(sum(abs2,(previous_waves+outgoing)/2)-leaving_power)
    all(isfinite,(step_work,step_loss,in_flight,new_storage,worst_kcl)) ||
        throw(ArgumentError("coupled delay step has nonfinite power or current balance"))
    worst_kcl <= prep.settings.kcl_absolute_tolerance_a ||
        throw(ArgumentError("coupled delay step failed its current balance"))
    total_work = state.terminal_work_j+step_work
    total_loss = state.dissipated_energy_j+step_loss
    balance = total_work-total_loss-in_flight-new_storage
    roundoff = 256eps(max(abs(total_work),abs(total_loss),abs(in_flight),abs(new_storage)))
    abs(balance) <= prep.settings.energy_absolute_tolerance_j+roundoff ||
        throw(ArgumentError("coupled delay step failed its discrete energy balance"))

    # The next stamp reads lagged surrounding endpoints only. Its history can
    # depend on this accepted outgoing wave if a modal delay is one step.
    state.left_history[:,:,mod1(tick,prep.history_length)] .= outgoing
    state.outgoing_history[:,:,mod1(tick,prep.history_length)] .= outgoing
    next_incoming,_,_ = _coupled_delay_waves(state,tick+1)
    state.previous_local_voltage_v .= local_voltage
    state.previous_series_current_a .= currents
    state.relaxation_current_a .= relaxation
    state.terminal_voltage_v .= input
    state.terminal_current_a .= terminal_current
    state.history_current_a .= _coupled_delay_terminal_history(prep,next_incoming)
    state.accepted_step_count = tick
    state.accepted_time_s = tick*dt
    state.in_flight_energy_j = in_flight
    state.relaxation_energy_j = new_storage
    state.dissipated_energy_j = total_loss
    state.terminal_work_j = total_work
    state.maximum_kcl_residual_a = max(state.maximum_kcl_residual_a,worst_kcl)
    return state
end

function coupled_line_runtime_diagnostics(state::CoupledLineDelayRuntimeState)
    total_storage = state.in_flight_energy_j+state.relaxation_energy_j
    return (; state.accepted_step_count,state.accepted_time_s,state.in_flight_energy_j,
        state.relaxation_energy_j,state.dissipated_energy_j,state.terminal_work_j,
        state.maximum_kcl_residual_a,
        energy_residual_j=state.terminal_work_j-state.dissipated_energy_j-total_storage)
end

function initialize_coupled_line_runtime_deenergized!(state::CoupledLineDelayRuntimeState)
    initial = coupled_line_runtime_state(state.preparation)
    _copy_coupled_delay_state!(state,_coupled_delay_payload(initial))
    return state
end

const CoupledLineDelayPayload = NamedTuple{
    (:waves,:left_waves,:node_voltages,:series_currents,:relaxation,
     :terminal_voltage,:terminal_current,:history_current,:tick,:time_s,:ledger),
    Tuple{Array{Float64,3},Array{Float64,3},Matrix{Float64},Matrix{Float64},Array{Float64,3},
          Vector{Float64},Vector{Float64},Vector{Float64},Int,Float64,NTuple{5,Float64}},
}

function _coupled_delay_payload(state)
    return (waves=state.outgoing_history,left_waves=state.left_history,node_voltages=state.previous_local_voltage_v,
        series_currents=state.previous_series_current_a,relaxation=state.relaxation_current_a,
        terminal_voltage=state.terminal_voltage_v,terminal_current=state.terminal_current_a,
        history_current=state.history_current_a,tick=state.accepted_step_count,
        time_s=state.accepted_time_s,ledger=(state.in_flight_energy_j,state.relaxation_energy_j,
            state.dissipated_energy_j,state.terminal_work_j,state.maximum_kcl_residual_a))
end

function _copy_coupled_delay_state!(state,payload::CoupledLineDelayPayload)
    destinations = _coupled_delay_payload(state)
    for (destination,source) in zip(first(values(destinations),8),first(values(payload),8))
        copyto!(destination,source)
    end
    state.accepted_step_count = payload.tick
    state.accepted_time_s = payload.time_s
    state.in_flight_energy_j,state.relaxation_energy_j,state.dissipated_energy_j,
        state.terminal_work_j,state.maximum_kcl_residual_a = payload.ledger
    return state
end

struct CoupledLineDelayRuntimeSnapshot
    preparation_signature::String
    payload::CoupledLineDelayPayload
    signature::String
end

function _coupled_delay_snapshot_signature(preparation,payload)
    _runtime_sha256() do io
        _write_runtime_value(io,preparation)
        for array in first(values(payload),length(payload)-3)
            _write_runtime_values(io,size(array))
            _write_runtime_values(io,array)
        end
        _write_runtime_values(io,(payload.tick,payload.time_s,payload.ledger...))
    end
end

function coupled_line_runtime_snapshot(state::CoupledLineDelayRuntimeState)
    preparation = state.preparation.deterministic_signature_sha256
    payload = deepcopy(_coupled_delay_payload(state))
    return CoupledLineDelayRuntimeSnapshot(preparation,payload,
        _coupled_delay_snapshot_signature(preparation,payload))
end

function restore_coupled_line_runtime_snapshot!(state::CoupledLineDelayRuntimeState,
    snapshot::CoupledLineDelayRuntimeSnapshot)
    preparation = state.preparation
    snapshot.preparation_signature == preparation.deterministic_signature_sha256 &&
        snapshot.signature == _coupled_delay_snapshot_signature(snapshot.preparation_signature,snapshot.payload) ||
        throw(ArgumentError("coupled delay snapshot identity or preparation changed"))
    saved = snapshot.payload
    existing = _coupled_delay_payload(state)
    for (dest,source) in zip(first(values(existing),8),first(values(saved),8))
        size(dest)==size(source) && all(isfinite,source) ||
            throw(ArgumentError("coupled delay snapshot state dimensions or values are invalid"))
    end
    saved.tick >= 0 && saved.time_s == saved.tick*preparation.settings.timestep_s &&
        isfinite(saved.time_s) && all(isfinite,saved.ledger) ||
        throw(ArgumentError("coupled delay snapshot clock or energy ledger is invalid"))
    return _copy_coupled_delay_state!(state,saved)
end

function _coupled_line_runtime_snapshot_dictionary(snapshot::CoupledLineDelayRuntimeSnapshot)
    data = Dict{String,Any}("schema"=>"aimora.coupled_delay_line_snapshot.v2",
        "preparation_signature"=>snapshot.preparation_signature,"signature"=>snapshot.signature,
        "tick"=>snapshot.payload.tick,"time_s"=>snapshot.payload.time_s,
        "ledger"=>collect(snapshot.payload.ledger))
    for (name,array) in zip(first(keys(snapshot.payload),8),first(values(snapshot.payload),8))
        data[String(name)] = Dict("shape"=>collect(size(array)),"values"=>vec(array))
    end
    return data
end

function _coupled_delay_snapshot_from_dictionary(data)
    old = get(data,"schema","")=="aimora.coupled_delay_line_snapshot.v1"
    old || get(data,"schema","")=="aimora.coupled_delay_line_snapshot.v2" ||
        throw(ArgumentError("unsupported coupled delay runtime snapshot schema"))
    function array(name)
        values = data[name]
        return Array(reshape(Float64.(values["values"]),Int.(values["shape"])...))
    end
    payload = (waves=array("waves"),left_waves=array(old ? "waves" : "left_waves"),node_voltages=array("node_voltages"),
        series_currents=array("series_currents"),relaxation=array("relaxation"),
        terminal_voltage=array("terminal_voltage"),terminal_current=array("terminal_current"),
        history_current=array("history_current"),tick=Int(data["tick"]),
        time_s=Float64(data["time_s"]),ledger=Tuple(Float64.(data["ledger"])))
    preparation = String(data["preparation_signature"])
    signature = String(data["signature"])
    if old
        # A v1 wave sample had no jump. Authenticate before expanding it.
        legacy = Base.structdiff(payload,(left_waves=nothing,))
        signature == _coupled_delay_snapshot_signature(preparation,legacy) ||
            throw(ArgumentError("invalid legacy delay snapshot signature"))
        signature = _coupled_delay_snapshot_signature(preparation,payload)
    end
    return CoupledLineDelayRuntimeSnapshot(preparation,payload,signature)
end

function coupled_line_runtime_discrete_response(preparation::CoupledLineDelayRuntimePreparation,
    frequency_hz::Real)
    frequency = Float64(frequency_hz)
    isfinite(frequency) && 0.0 <= frequency <= last(preparation.source_frequency_band_hz) ||
        throw(ArgumentError("coupled delay runtime frequency exceeds its accepted source band"))
    angle = pi*frequency*preparation.settings.timestep_s
    lag = cis(-2angle)
    fractional = (1 .- preparation.delay_fractions) .+ preparation.delay_fractions .* lag
    propagation = lag .^ preparation.delay_steps .* fractional
    s = ComplexF64(im*2tan(angle)/preparation.settings.timestep_s)
    model = preparation.model
    series = CoupledLineFitting._coupled_line_delay_series_impedance(model,s)
    return CoupledLineFitting._coupled_line_delay_scattering(model,eachcol(propagation),series)
end

function coupled_line_runtime_terminal_admittance(preparation::CoupledLineDelayRuntimePreparation,
    frequency_hz::Real)
    scattering = coupled_line_runtime_discrete_response(preparation,frequency_hz)
    return coupled_line_scattering_to_admittance(scattering,preparation.model.reference_impedance_ohm)
end

function coupled_line_runtime_report_text(state::CoupledLineDelayRuntimeState)
    diagnostics = coupled_line_runtime_diagnostics(state)
    io = IOBuffer()
    println(io,"AIMORA coupled transmission line with propagation delays")
    println(io,"preparation_signature=",state.preparation.deterministic_signature_sha256)
    for (name,value) in pairs(diagnostics)
        println(io,name,'=',value)
    end
    return String(take!(io))
end

# At an arrival or external switch the endpoint already recorded on the
# left finishes the previous work interval. The right launch starts the next
# interval without advancing either the ring or the relaxation states.
function _delay_arrival(state::CoupledLineDelayRuntimeState)
    tick = state.accepted_step_count
    left = first(_coupled_delay_waves(state,tick))
    right = first(_coupled_delay_waves(state,tick;right=true))
    return left != right
end

function _fixed_state_companion(state::CoupledLineDelayRuntimeState)
    prep = state.preparation
    incoming = first(_coupled_delay_waves(state,state.accepted_step_count;right=true))
    return (;incoming,conductance=prep.companion_admittance_s,
        history=_coupled_delay_terminal_history(prep,incoming))
end

function _project_fixed_state!(state::CoupledLineDelayRuntimeState,b,voltage)
    prep = state.preparation
    n = length(prep.phase_order)
    incoming = b.incoming
    outgoing = similar(incoming)
    outgoing[:,1] = prep.modal_voltage_inverse*voltage[1:n] - incoming[:,1]
    outgoing[:,end] = prep.modal_voltage_inverse*voltage[n+1:2n] - incoming[:,end]
    currents = similar(state.previous_series_current_a)
    local_voltage = similar(state.previous_local_voltage_v)
    series = prep.section_resistance_ohm + 2prep.local_node_inverse_ohm
    for residue in prep.section_residues_ohm
        series .+= residue
    end
    cond(series) <= prep.settings.maximum_condition_number ||
        throw(ArgumentError("ill-conditioned fixed-state delay section"))
    excitation = prep.model.modal_current_per_sqrt_w
    worst = 0.0
    for cell in axes(currents,2)
        left,right = 4cell-2,4cell-1
        ls,rs = 2excitation*incoming[:,left],2excitation*incoming[:,right]
        rhs = prep.local_node_inverse_ohm*(ls-rs)
        for (k,residue) in enumerate(prep.section_residues_ohm)
            rhs .+= residue*state.relaxation_current_a[:,k,cell]
        end
        current = series \ rhs
        vl = prep.local_node_inverse_ohm*(ls-current)
        vr = prep.local_node_inverse_ohm*(rs+current)
        local_voltage[:,2cell-1] = vl
        local_voltage[:,2cell] = vr
        currents[:,cell] = current
        outgoing[:,left] = prep.modal_voltage_inverse*vl-incoming[:,left]
        outgoing[:,right] = prep.modal_voltage_inverse*vr-incoming[:,right]
        if cell < size(currents,2)
            outgoing[:,right+1] = incoming[:,right+2]
            outgoing[:,right+2] = incoming[:,right+1]
        end
        worst = max(worst,maximum(abs,excitation*(outgoing[:,left]-incoming[:,left]) +
            prep.section_shunt_s*vl + current),maximum(abs,excitation*(outgoing[:,right]-incoming[:,right]) +
            prep.section_shunt_s*vr - current))
    end
    terminal = b.conductance*voltage+b.history
    worst <= prep.settings.kcl_absolute_tolerance_a && all(isfinite,terminal) &&
        all(isfinite,outgoing) || throw(ArgumentError("invalid delay right limit"))
    tick = state.accepted_step_count
    state.outgoing_history[:,:,mod1(tick,prep.history_length)] .= outgoing
    next = first(_coupled_delay_waves(state,tick+1))
    state.history_current_a .= _coupled_delay_terminal_history(prep,next)
    state.previous_local_voltage_v .= local_voltage
    state.previous_series_current_a .= currents
    state.terminal_voltage_v .= voltage
    state.terminal_current_a .= terminal
    state.maximum_kcl_residual_a = max(state.maximum_kcl_residual_a,worst)
    return state
end
