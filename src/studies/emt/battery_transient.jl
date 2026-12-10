export BatteryPackEquivalent, BatteryPrechargeTrace, BatteryTransientTrace,
       precharge_battery_link, configure_battery_transient, run_battery_transient!,
       battery_transient_trace, write_battery_transient_checkpoint,
       read_battery_transient_checkpoint

"""Constant-OCV isothermal battery pack equivalent. Positive current discharges the pack."""
Base.@kwdef struct BatteryPackEquivalent
    open_circuit_voltage_v::Float64 = 800.0
    resistance_ohm::Float64 = 0.60
    capacity_ah::Float64 = 50.0
    initial_soc::Float64 = 0.60
    temperature_c::Float64 = 25.0
end

struct BatteryPrechargeTrace
    time_s::Vector{Float64}
    dc_link_voltage_v::Vector{Float64}
    pack_current_a::Vector{Float64}
    contactor_close_time_s::Float64
end

"""Advance the isolated RC link through the first accepted threshold crossing."""
function precharge_battery_link(pack::BatteryPackEquivalent, capacitance_f, step_s;
    precharge_resistance_ohm=59.4, initial_voltage_v=0.0, close_fraction=0.95,
    horizon_s=0.30)
    resistance = pack.resistance_ohm + precharge_resistance_ohm
    ocv = pack.open_circuit_voltage_v
    threshold = ocv * close_fraction
    all(isfinite, (resistance, capacitance_f, step_s, horizon_s, threshold, ocv)) &&
        pack.resistance_ohm > 0 && precharge_resistance_ohm > 0 &&
        capacitance_f > 0 && step_s > 0 && horizon_s >= step_s &&
        0 <= initial_voltage_v < threshold < ocv ||
        throw(ArgumentError("invalid battery precharge domain"))
    initial_current = (ocv - initial_voltage_v) / resistance
    capacitor = Branches.CapacitorBranch(1, 0, Float64(capacitance_f),
        initial_current, Float64(initial_voltage_v), initial_current)
    source = Branches.TheveninSource(1, inv(resistance), _ -> ocv)
    network = Nodal.NodalSystem(1, [capacitor, source])
    network.v[1] = initial_voltage_v
    time = [0.0]
    voltage = [Float64(initial_voltage_v)]
    current = [initial_current]
    for tick in 1:floor(Int, horizon_s / step_s)
        endpoint = tick * Float64(step_s)
        Nodal.solve_algebraic_state!(network, endpoint, Float64(step_s))
        Nodal.accept_algebraic_state!(network, Float64(step_s))
        push!(time, endpoint)
        push!(voltage, network.v[1])
        push!(current, (ocv - network.v[1]) / resistance)
        network.v[1] >= threshold && return BatteryPrechargeTrace(time, voltage, current, endpoint)
    end
    throw(ArgumentError("battery precharge did not reach the contactor threshold"))
end

struct BatteryTransient{I}
    pack::BatteryPackEquivalent
    precharge::BatteryPrechargeTrace
    inverter::I
    reversal_step::Int
    discharge_request::SwitchDetailedVSC.ExtendedVSCPlantRequest
    native_accepted_step::Base.RefValue{Int}

    function BatteryTransient(pack, precharge, inverter::I, reversal_step, discharge_request) where {I}
        inverter.accepted_step_index == 0 && !inverter.transaction.active && !inverter.failed ||
            throw(ArgumentError("resume an accepted battery transient from a battery checkpoint"))
        return new{I}(pack, precharge, inverter, reversal_step, discharge_request, Ref(0))
    end

    function BatteryTransient(accepted::BatteryTransient, inverter::I) where {I}
        accepted.inverter isa _ChargeFluxBatteryInverter &&
            inverter isa _AffineCollocationBatteryInverter &&
            accepted.inverter.integrator === inverter.integrator ||
            throw(ArgumentError("method import requires the accepted charge/flux study"))
        return new{I}(accepted.pack, accepted.precharge, inverter, accepted.reversal_step,
            accepted.discharge_request, Ref(accepted.native_accepted_step[]))
    end
end

struct _ChargeFluxBatteryInverter{I}
    integrator::I
    history::Base.RefValue{Union{Nothing,NamedTuple}}
end

struct _AffineCollocationBatteryInverter{I}
    integrator::I
    history::Base.RefValue{Union{Nothing,NamedTuple}}
    imported_step::Int
    certificate::NTuple{32,UInt8}
end

function Base.getproperty(route::Union{_ChargeFluxBatteryInverter,_AffineCollocationBatteryInverter}, name::Symbol)
    if hasfield(typeof(route), name)
        return getfield(route, name)
    end
    return getproperty(route.integrator, name)
end

_battery_integrator(inverter) = inverter
_battery_integrator(inverter::Union{_ChargeFluxBatteryInverter,_AffineCollocationBatteryInverter}) = inverter.integrator

function _import_affine_collocation_battery(study::BatteryTransient, certificate::NTuple{32,UInt8})
    _check_battery_network_history(study)
    prior = study.inverter
    prior isa _ChargeFluxBatteryInverter && !prior.failed && prior.accepted_step_index > 0 ||
        throw(ArgumentError("expected a healthy accepted charge/flux backward Euler checkpoint"))
    route = _AffineCollocationBatteryInverter(prior.integrator,
        Ref{Union{Nothing,NamedTuple}}(prior.history[]), prior.accepted_step_index, certificate)
    return BatteryTransient(study, route)
end

const _BATTERY_TRANSIENT_CHECKPOINT_MAGIC = "AIMORA-BATTERY-CHECKPOINT-V2"
const _BATTERY_TRANSIENT_CHECKPOINT_SCHEMA = UInt32(2)

const _BATTERY_ENGINE_SOURCE_SIGNATURE = let
    source = normpath(joinpath(@__DIR__, "..", ".."))
    stream = IOBuffer()
    for (directory, subdirectories, files) in walkdir(source)
        sort!(subdirectories)
        for file in sort!(files)
            endswith(file, ".jl") || continue
            path = joinpath(directory, file)
            println(stream, replace(relpath(path, source), '\\' => '/'), '\0', bytes2hex(open(sha256, path)))
        end
    end
    sha256(take!(stream))
end

function _battery_checkpoint_producer()
    engine = parentmodule(@__MODULE__)
    backend = engine.active_solver_backend()
    backend === nothing && throw(ArgumentError("a battery checkpoint requires an active solver"))
    solver_signature = engine._solver_checkpoint_source_signature(backend)
    return sha256(vcat(_BATTERY_ENGINE_SOURCE_SIGNATURE, solver_signature,
        codeunits(string(VERSION, '|', Sys.MACHINE, '|', Sys.WORD_SIZE))))
end

_battery_network_method(inverter) = :native_vsc_scheduled_companions
_battery_network_method(inverter::_ChargeFluxBatteryInverter) = :charge_flux_backward_euler
_battery_network_method(inverter::_AffineCollocationBatteryInverter) = :charge_flux_affine_collocation

function _check_battery_network_history(study::BatteryTransient)
    inverter = study.inverter
    !inverter.transaction.active && study.native_accepted_step[] == inverter.accepted_step_index ||
        throw(ArgumentError("battery study history must advance through the native battery caller"))
    if inverter isa _AffineCollocationBatteryInverter
        inverter.imported_step <= inverter.accepted_step_index ||
            throw(ArgumentError("affine collocation study has an incompatible tick"))
    end
    if inverter isa Union{_ChargeFluxBatteryInverter,_AffineCollocationBatteryInverter}
        history = inverter.history[]
        history !== nothing && hasproperty(history, :numerical_enclosure) &&
            (inverter.accepted_step_index == 0 || all(field -> hasproperty(history, field),
                (:base_low, :link_low, :junction_low, :filter_low, :snubber_low))) ||
            throw(ArgumentError("charge/flux checkpoint requires its complete companion history"))
    end
    return nothing
end

"""Save the method-bound battery study and its accepted inverter, controller, and energy histories."""
function write_battery_transient_checkpoint(path::AbstractString, study::BatteryTransient)
    _check_battery_network_history(study)
    route = study.inverter
    if route isa _AffineCollocationBatteryInverter
        route.accepted_step_index > route.imported_step ||
            throw(ArgumentError("affine collocation checkpoint requires the qualified tick"))
    end
    buffer = IOBuffer()
    serialize(buffer, (schema=_BATTERY_TRANSIENT_CHECKPOINT_SCHEMA, julia=VERSION,
        method=_battery_network_method(study.inverter), study=study))
    payload = take!(buffer)
    path = abspath(path)
    mkpath(dirname(path))
    temp, io = mktemp(dirname(path))
    try
        write(io, _BATTERY_TRANSIENT_CHECKPOINT_MAGIC, _battery_checkpoint_producer(), sha256(payload), payload)
        close(io)
        mv(temp, path; force=true)
    finally
        isopen(io) && close(io)
        isfile(temp) && rm(temp; force=true)
    end
    return path
end

"""Read a battery checkpoint with the same network method and complete study state."""
function read_battery_transient_checkpoint(path::AbstractString)
    return open(path, "r") do io
        magic = _BATTERY_TRANSIENT_CHECKPOINT_MAGIC
        read(io, ncodeunits(magic)) == codeunits(magic) ||
            throw(ArgumentError("incompatible battery checkpoint header; frozen archives require their original producer"))
        read(io, 32) == _battery_checkpoint_producer() ||
            throw(ArgumentError("battery checkpoint producer does not match the active Engine, Solver, or Julia build"))
        digest = read(io, 32)
        payload = read(io)
        sha256(payload) == digest || throw(ArgumentError("battery checkpoint digest mismatch"))
        record = deserialize(IOBuffer(payload))
        record isa NamedTuple{(:schema,:julia,:method,:study)} &&
            record.schema == _BATTERY_TRANSIENT_CHECKPOINT_SCHEMA &&
            record.julia == VERSION && record.study isa BatteryTransient &&
            record.method === _battery_network_method(record.study.inverter) ||
            throw(ArgumentError("incompatible battery checkpoint schema, Julia version, or network method"))
        _check_battery_network_history(record.study)
        return record.study
    end
end

struct BatteryTransientTrace
    precharge::BatteryPrechargeTrace
    inverter::ExtendedVSCTrace
    pack_current_a::Vector{Float64}
    pack_terminal_power_w::Vector{Float64}
    state_of_charge::Vector{Float64}
    stored_energy_j::Vector{Float64}
    ohmic_loss_j::Vector{Float64}
end

"""Configure the generic three-wire switching-detailed battery transient.

Use `network_method=:charge_flux_backward_euler` to select the supported charge/flux solver explicitly.
"""
function configure_battery_transient(; step_s::Float64=2e-6,
    pack::BatteryPackEquivalent=BatteryPackEquivalent(), network_method::Symbol=:native)
    network_method in (:native, :charge_flux_backward_euler) ||
        throw(ArgumentError("unknown battery network method: $network_method"))
    isfinite(pack.capacity_ah) && pack.capacity_ah > 0 && 0 < pack.initial_soc < 1 &&
        isfinite(pack.temperature_c) || throw(ArgumentError("invalid battery state or capacity"))
    scenario = SwitchDetailedVSC.ExtendedVSCScenarioParameters(
        negative_sequence_voltage_ratio=0.0, harmonic_orders=(), harmonic_voltage_ratios=(),
        fault_start_s=0.100, fault_end_s=0.120, fault_kind=:three_phase,
        faulted_phases=(1,2,3), fault_voltage_factor=0.55,
        dc_sag_start_s=Inf, dc_sag_end_s=Inf,
        island_start_s=Inf, reconnect_time_s=Inf, block_time_s=Inf, restart_time_s=Inf,
        end_time_s=0.160)
    parameters = SwitchDetailedVSC.ExtendedVSCParameters(; scenario, timestep_s=step_s,
        dc_source_voltage_v=pack.open_circuit_voltage_v,
        dc_source_resistance_ohm=pack.resistance_ohm, dc_link_capacitance_f=1e-3,
        current_limit_a=75.0)
    precharge = precharge_battery_link(pack, parameters.dc_link_capacitance_f, step_s)
    charge = SwitchDetailedVSC.ExtendedVSCPlantRequest(active_power_reference_w=-45e3)
    discharge = SwitchDetailedVSC.ExtendedVSCPlantRequest(active_power_reference_w=30e3)
    close_voltage = last(precharge.dc_link_voltage_v)
    reference_resistance = 1e3
    inverter = configure_extended_vsc(parameters; plant_request=charge,
        initial_dc_link_voltage_v=close_voltage, preserve_initial_storage=true,
        dc_reference_resistance_ohm=reference_resistance)
    reversal_step = round(Int, 0.060 / step_s)
    study = BatteryTransient(pack, precharge, inverter, reversal_step, discharge)
    network_method === :native && return study
    isdefined(NonlinearNodal, :_charge_flux_connected_seed) &&
        isdefined(NonlinearNodal, :_advance_certified_charge_flux_scheduler!) ||
        throw(ArgumentError("active solver does not support the charge/flux battery method"))
    seed = NonlinearNodal._charge_flux_connected_seed(study)
    route = _ChargeFluxBatteryInverter(inverter,
        Ref{Union{Nothing,NamedTuple}}((;numerical_enclosure=seed)))
    return BatteryTransient(pack, precharge, route, reversal_step, discharge)
end

"""Advance the pack-connected VSC, applying reversal at its scheduled accepted tick."""
function run_battery_transient!(study::BatteryTransient; stop_time_s=nothing,
    observe_interval=nothing, observe_event=nothing, resolve_gate_work=false, observe_gate_work=nothing)
    _check_battery_network_history(study)
    route = study.inverter
    inverter = _battery_integrator(route)
    if !(route isa _ChargeFluxBatteryInverter) && (observe_interval !== nothing || observe_event !== nothing || resolve_gate_work || observe_gate_work !== nothing)
        throw(ArgumentError("battery interval and event observers require the charge/flux method"))
    end
    step_s = inverter.runtime.parameters.timestep_s
    stop_step = stop_time_s === nothing ? typemax(Int) : round(Int, stop_time_s / step_s)
    while !inverter.completed && inverter.accepted_step_index < stop_step
        if !(route isa _AffineCollocationBatteryInverter) && inverter.accepted_step_index == study.reversal_step
            inverter.runtime.plant_request = study.discharge_request
        end
        if route isa _AffineCollocationBatteryInverter
            enclosure = route.history[].numerical_enclosure
            if inverter.accepted_step_index > route.imported_step
                hasproperty(enclosure, :endpoint_clock_s) &&
                    enclosure.endpoint_clock_s == Rational{BigInt}(inverter.accepted_step_index * step_s) ||
                    throw(ArgumentError("stale affine collocation endpoint enclosure"))
            end
            request = inverter.accepted_step_index == study.reversal_step ? study.discharge_request : nothing
            route.history[] = NonlinearNodal._advance_live_charge_flux_collocation!(
                inverter, route.history[]; plant_request=request)
        elseif route isa _ChargeFluxBatteryInverter
            function accept_interval(left, right, model, z, events=())
                _accumulate_battery_charge_flux_device_work!(left, right, model, z, events)
                observe_interval === nothing || observe_interval(left, right, model, z)
                return nothing
            end
            gate_options = resolve_gate_work ? (;resolve_gate_work, observe_gate_work) : (;)
            result = NonlinearNodal._advance_certified_charge_flux_scheduler!(
                inverter, route.history[], _ -> nothing;
                observe_interval=accept_interval, observe_event, gate_options...)
            route.history[] = result.history
        else
            advance_extended_vsc!(inverter; scheduled_commutation=true)
        end
        study.native_accepted_step[] = inverter.accepted_step_index
    end
    return study
end

function _accumulate_battery_charge_flux_device_work!(left, right, model, z, events=())
    duration = right.left_time_s - left.left_time_s
    for (prior, device) in zip(left.devices, right.devices)
        hi, lo = model.delta(z, device.a, device.b)
        voltage = hi + lo
        channel = if prior.closed
            device.last_forward_current_a
        elseif prior.reverse_diode_conducting
            -device.last_reverse_diode_current_a
        else
            prior.off_conductance * voltage
        end
        power = voltage * channel
        if power < 0 && prior.closed && iszero(prior.holding_current)
            # The represented crossing uses the upper clock of an adjacent
            # bracket. At the physical extinction section the channel current
            # is exactly zero. Use that incoming limit for this rounding cell.
            proven_extinction = any(events) do event
                event.name === :forward_extinction && event.valve == (prior.a, prior.b) &&
                    nextfloat(event.lo) == event.hi == right.left_time_s
            end
            if proven_extinction && prevfloat(voltage) <= prior.forward_voltage_drop_v <= nextfloat(voltage)
                power = 0.0
            end
        end
        power >= 0 || throw(ArgumentError(
            "negative charge/flux channel dissipation on $((device.a, device.b)) " *
            "at $(right.left_time_s) s: voltage=$voltage V, channel=$channel A, " *
            "power=$power W, previous mode=$((prior.closed, prior.reverse_diode_conducting))",
        ))
        device.last_semiconductor_loss_w = power
        device.previous_semiconductor_loss_w = power
        device.semiconductor_dissipated_energy_j += duration * power
        snubber = device.snubber
        snubber.last_branch_voltage_v = voltage
        snubber.last_resistor_loss_w = snubber.resistance_ohm * snubber.last_current_a^2
        snubber.dissipated_energy_j += duration * snubber.last_resistor_loss_w
    end
    return nothing
end

function battery_transient_trace(study::BatteryTransient)
    inverter = extended_vsc_trace(_battery_integrator(study.inverter))
    pack = study.pack
    current = (pack.open_circuit_voltage_v .- inverter.dc_link_voltage_v) ./ pack.resistance_ohm
    capacity_c = 3600 * pack.capacity_ah
    precharge = study.precharge
    initial_charge = _extended_vsc_integral(precharge.pack_current_a, precharge.time_s)
    charge_c = Vector{Float64}(undef, length(current))
    loss_j = similar(charge_c)
    charge_c[1] = initial_charge
    loss_j[1] = pack.resistance_ohm *
        _extended_vsc_integral(abs2.(precharge.pack_current_a), precharge.time_s)
    for i in 2:length(current)
        dt = inverter.time_s[i] - inverter.time_s[i-1]
        charge_c[i] = charge_c[i-1] + dt * (current[i-1] + current[i]) / 2
        loss_j[i] = loss_j[i-1] + dt * pack.resistance_ohm *
            (current[i-1]^2 + current[i]^2) / 2
    end
    soc = pack.initial_soc .- charge_c ./ capacity_c
    all(x -> 0 <= x <= 1, soc) || throw(ArgumentError("battery SOC left the equivalent's validity domain"))
    return BatteryTransientTrace(precharge, inverter, current,
        current .* inverter.dc_link_voltage_v, soc,
        soc .* (capacity_c * pack.open_circuit_voltage_v), loss_j)
end
