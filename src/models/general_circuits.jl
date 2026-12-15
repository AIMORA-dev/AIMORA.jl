module GeneralCircuits

using LinearAlgebra: I, eigvals, norm
using SHA: sha256
using ..StudyCore: DynamicStateInventory,
                   ModelInitializationStrategy,
                   AutomaticInitialization,
                   SteadyStateInitialization,
                   PeriodicInitialization,
                   TransientInitialization,
                   ModelInitializationPolicy,
                   ModelInitializationSelection,
                   ModelStateRoleDescriptor

export AbstractCircuitComponent,
       AbstractCircuitSensor,
       AbstractCircuitControlBlock,
       CircuitResistor,
       CircuitInductor,
       CircuitCapacitor,
       CircuitSeriesRL,
       CircuitSeriesRLC,
       CircuitMutualInductor,
       CircuitIdealTransformer,
       CircuitVoltageSource,
       CircuitCurrentSource,
       CircuitNonlinearResistor,
       CircuitSemiconductorValve,
       CircuitHalfBridgeLeg,
       NodeVoltageProbe,
       BranchCurrentProbe,
       ConstantSignalBlock,
       ReferenceSignalBlock,
       SummingJunctionBlock,
       FirstOrderFilterBlock,
       PIControllerBlock,
       SinglePhasePLLBlock,
       CarrierPWMModulatorBlock,
       ThyristorPhaseTriggerBlock,
       HysteresisComparatorBlock,
       CustomEquationControlBlock,
       CircuitBuilder,
       CircuitModel,
       CircuitStudy,
       CircuitConnectivityReport,
       CircuitDynamicalModeEstimate,
       CircuitEquationAnalysis,
       CircuitInitializationReport,
       CircuitPeriodicInitializationError,
       CircuitExecutionTrace,
       CircuitExecutionResult,
       add_component!,
       add_probe!,
       add_control!,
       add_resistor!,
       add_inductor!,
       add_capacitor!,
       add_series_rl!,
       add_series_rlc!,
       add_mutual_inductor!,
       add_ideal_transformer!,
       add_voltage_source!,
       add_current_source!,
       add_nonlinear_resistor!,
       add_diode!,
       add_thyristor!,
       add_igbt!,
       add_mosfet!,
       add_half_bridge_leg!,
       build_circuit,
       analyze_circuit_equations,
       evaluate_circuit_voltage_source,
       evaluate_circuit_current_source,
       evaluate_circuit_reference_signal

"""Abstract supertype for fundamental electrical circuit components."""
abstract type AbstractCircuitComponent end

"""Abstract supertype for circuit voltage and current measurement sensors."""
abstract type AbstractCircuitSensor end

"""Abstract supertype for continuous-time and sampled digital control blocks."""
abstract type AbstractCircuitControlBlock end

function _validate_component_name(name::Symbol)
    name == Symbol("") && throw(ArgumentError("circuit component name must not be empty"))
    return name
end

function _validate_distinct_nodes(node_a::Integer, node_b::Integer, label::AbstractString)
    a = Int(node_a)
    b = Int(node_b)
    a >= 0 && b >= 0 && a != b || throw(ArgumentError(
        "$(label) terminals must be distinct nonnegative node indices (0 is ground)",
    ))
    return a, b
end

"""Two-terminal linear resistor `v_a - v_b = R * i`."""
struct CircuitResistor <: AbstractCircuitComponent
    name::Symbol
    node_a::Int
    node_b::Int
    resistance_ohm::Float64

    function CircuitResistor(
        name::Symbol,
        node_a::Integer,
        node_b::Integer;
        resistance_ohm::Real,
    )
        cname = _validate_component_name(name)
        a, b = _validate_distinct_nodes(node_a, node_b, "resistor $(cname)")
        r = Float64(resistance_ohm)
        isfinite(r) && r > 0.0 || throw(ArgumentError("resistor $(cname) resistance_ohm must be finite and positive"))
        return new(cname, a, b, r)
    end
end

"""Two-terminal linear inductor `v_a - v_b = R_s * i + L * di/dt`."""
struct CircuitInductor <: AbstractCircuitComponent
    name::Symbol
    node_a::Int
    node_b::Int
    inductance_h::Float64
    series_resistance_ohm::Float64
    initial_current_a::Float64

    function CircuitInductor(
        name::Symbol,
        node_a::Integer,
        node_b::Integer;
        inductance_h::Real,
        series_resistance_ohm::Real=1.0e-5,
        initial_current_a::Real=0.0,
    )
        cname = _validate_component_name(name)
        a, b = _validate_distinct_nodes(node_a, node_b, "inductor $(cname)")
        l = Float64(inductance_h)
        rs = Float64(series_resistance_ohm)
        i0 = Float64(initial_current_a)
        isfinite(l) && l > 0.0 || throw(ArgumentError("inductor $(cname) inductance_h must be finite and positive"))
        isfinite(rs) && rs >= 0.0 || throw(ArgumentError("inductor $(cname) series_resistance_ohm must be finite and nonnegative"))
        isfinite(i0) || throw(ArgumentError("inductor $(cname) initial_current_a must be finite"))
        return new(cname, a, b, l, rs, i0)
    end
end

"""Two-terminal linear capacitor `i = C * d(v_a - v_b)/dt`."""
struct CircuitCapacitor <: AbstractCircuitComponent
    name::Symbol
    node_a::Int
    node_b::Int
    capacitance_f::Float64
    initial_voltage_v::Float64

    function CircuitCapacitor(
        name::Symbol,
        node_a::Integer,
        node_b::Integer;
        capacitance_f::Real,
        initial_voltage_v::Real=0.0,
    )
        cname = _validate_component_name(name)
        a, b = _validate_distinct_nodes(node_a, node_b, "capacitor $(cname)")
        c = Float64(capacitance_f)
        v0 = Float64(initial_voltage_v)
        isfinite(c) && c > 0.0 || throw(ArgumentError("capacitor $(cname) capacitance_f must be finite and positive"))
        isfinite(v0) || throw(ArgumentError("capacitor $(cname) initial_voltage_v must be finite"))
        return new(cname, a, b, c, v0)
    end
end

"""Two-terminal series R-L branch `v_a - v_b = R * i + L * di/dt`."""
struct CircuitSeriesRL <: AbstractCircuitComponent
    name::Symbol
    node_a::Int
    node_b::Int
    resistance_ohm::Float64
    inductance_h::Float64
    initial_current_a::Float64

    function CircuitSeriesRL(
        name::Symbol,
        node_a::Integer,
        node_b::Integer;
        resistance_ohm::Real,
        inductance_h::Real,
        initial_current_a::Real=0.0,
    )
        cname = _validate_component_name(name)
        a, b = _validate_distinct_nodes(node_a, node_b, "series RL $(cname)")
        r = Float64(resistance_ohm)
        l = Float64(inductance_h)
        i0 = Float64(initial_current_a)
        isfinite(r) && r >= 0.0 || throw(ArgumentError("series RL $(cname) resistance_ohm must be finite and nonnegative"))
        isfinite(l) && l > 0.0 || throw(ArgumentError("series RL $(cname) inductance_h must be finite and positive"))
        isfinite(i0) || throw(ArgumentError("series RL $(cname) initial_current_a must be finite"))
        return new(cname, a, b, r, l, i0)
    end
end

"""Two-terminal series R-L-C branch `v_a - v_b = R * i + L * di/dt + v_C`, `dv_C/dt = i / C`."""
struct CircuitSeriesRLC <: AbstractCircuitComponent
    name::Symbol
    node_a::Int
    node_b::Int
    resistance_ohm::Float64
    inductance_h::Float64
    capacitance_f::Float64
    initial_current_a::Float64
    initial_capacitor_voltage_v::Float64

    function CircuitSeriesRLC(
        name::Symbol,
        node_a::Integer,
        node_b::Integer;
        resistance_ohm::Real,
        inductance_h::Real,
        capacitance_f::Real,
        initial_current_a::Real=0.0,
        initial_capacitor_voltage_v::Real=0.0,
    )
        cname = _validate_component_name(name)
        a, b = _validate_distinct_nodes(node_a, node_b, "series RLC $(cname)")
        r = Float64(resistance_ohm)
        l = Float64(inductance_h)
        c = Float64(capacitance_f)
        i0 = Float64(initial_current_a)
        vc0 = Float64(initial_capacitor_voltage_v)
        isfinite(r) && r >= 0.0 || throw(ArgumentError("series RLC $(cname) resistance_ohm must be finite and nonnegative"))
        isfinite(l) && l >= 0.0 || throw(ArgumentError("series RLC $(cname) inductance_h must be finite and nonnegative"))
        isfinite(c) && c > 0.0 || throw(ArgumentError("series RLC $(cname) capacitance_f must be finite and positive"))
        isfinite(i0) && isfinite(vc0) || throw(ArgumentError("series RLC $(cname) initial states must be finite"))
        return new(cname, a, b, r, l, c, i0, vc0)
    end
end

"""Coupled multi-port mutual inductor `v = R * i + L * di/dt`."""
struct CircuitMutualInductor <: AbstractCircuitComponent
    name::Symbol
    ports::Vector{Tuple{Int,Int}}
    resistance_matrix_ohm::Matrix{Float64}
    inductance_matrix_h::Matrix{Float64}
    initial_currents_a::Vector{Float64}

    function CircuitMutualInductor(
        name::Symbol,
        ports::AbstractVector{<:Tuple{Integer,Integer}},
        resistance_matrix_ohm::AbstractMatrix{<:Real},
        inductance_matrix_h::AbstractMatrix{<:Real};
        initial_currents_a::AbstractVector{<:Real}=zeros(Float64, length(ports)),
    )
        cname = _validate_component_name(name)
        np = length(ports)
        np >= 2 || throw(ArgumentError("mutual inductor $(cname) requires at least two ports"))
        clean_ports = Tuple{Int,Int}[
            _validate_distinct_nodes(p[1], p[2], "mutual inductor $(cname) port") for p in ports
        ]
        size(resistance_matrix_ohm) == (np, np) && size(inductance_matrix_h) == (np, np) ||
            throw(ArgumentError("mutual inductor $(cname) matrices must match port count"))
        length(initial_currents_a) == np ||
            throw(ArgumentError("mutual inductor $(cname) initial_currents_a must match port count"))
        R = Matrix{Float64}(resistance_matrix_ohm)
        L = Matrix{Float64}(inductance_matrix_h)
        i0 = Float64.(collect(initial_currents_a))
        all(isfinite, R) && all(isfinite, L) && all(isfinite, i0) ||
            throw(ArgumentError("mutual inductor $(cname) entries must be finite"))
        return new(cname, clean_ports, R, L, i0)
    end
end

"""Four-terminal ideal transformer `(v_p+ - v_p-) - ratio * (v_s+ - v_s-) = 0`."""
struct CircuitIdealTransformer <: AbstractCircuitComponent
    name::Symbol
    primary_pos::Int
    primary_neg::Int
    secondary_pos::Int
    secondary_neg::Int
    turns_ratio::Float64

    function CircuitIdealTransformer(
        name::Symbol,
        primary_pos::Integer,
        primary_neg::Integer,
        secondary_pos::Integer,
        secondary_neg::Integer;
        turns_ratio::Real,
    )
        cname = _validate_component_name(name)
        pp, pn = _validate_distinct_nodes(primary_pos, primary_neg, "ideal transformer $(cname) primary")
        sp, sn = _validate_distinct_nodes(secondary_pos, secondary_neg, "ideal transformer $(cname) secondary")
        ratio = Float64(turns_ratio)
        isfinite(ratio) && ratio != 0.0 ||
            throw(ArgumentError("ideal transformer $(cname) turns_ratio must be finite and nonzero"))
        return new(cname, pp, pn, sp, sn, ratio)
    end
end

"""Two-terminal ideal or Thevenin voltage source `v_pos - v_neg = e(t) - R_s * i_delivered`."""
struct CircuitVoltageSource <: AbstractCircuitComponent
    name::Symbol
    node_pos::Int
    node_neg::Int
    dc_offset_v::Float64
    amplitude_v::Float64
    frequency_hz::Float64
    phase_rad::Float64
    series_resistance_ohm::Float64
    ramp_rate_v_per_s::Float64
    step_time_s::Float64
    step_delta_v::Float64

    function CircuitVoltageSource(
        name::Symbol,
        node_pos::Integer,
        node_neg::Integer;
        dc_offset_v::Real=0.0,
        amplitude_v::Real=0.0,
        frequency_hz::Real=0.0,
        phase_rad::Real=0.0,
        series_resistance_ohm::Real=1.0e-3,
        ramp_rate_v_per_s::Real=0.0,
        step_time_s::Real=Inf,
        step_delta_v::Real=0.0,
    )
        cname = _validate_component_name(name)
        pos, neg = _validate_distinct_nodes(node_pos, node_neg, "voltage source $(cname)")
        dc = Float64(dc_offset_v)
        amp = Float64(amplitude_v)
        freq = Float64(frequency_hz)
        ph = Float64(phase_rad)
        rs = Float64(series_resistance_ohm)
        ramp = Float64(ramp_rate_v_per_s)
        st = Float64(step_time_s)
        sd = Float64(step_delta_v)
        all(isfinite, (dc, amp, freq, ph, rs, ramp, sd)) ||
            throw(ArgumentError("voltage source $(cname) parameters must be finite"))
        freq >= 0.0 || throw(ArgumentError("voltage source $(cname) frequency_hz must be nonnegative"))
        rs >= 0.0 || throw(ArgumentError("voltage source $(cname) series_resistance_ohm must be nonnegative"))
        if rs == 0.0 && (amp != 0.0 || ramp != 0.0 || sd != 0.0)
            throw(ArgumentError(
                "time-varying voltage source $(cname) requires positive series_resistance_ohm; zero series resistance is reserved for stationary DC MNA voltage constraints",
            ))
        end
        return new(cname, pos, neg, dc, amp, freq, ph, rs, ramp, st, sd)
    end
end

function evaluate_circuit_voltage_source(
    src::CircuitVoltageSource,
    time_s::Real,
    origin_s::Real=0.0;
    ignore_disturbances::Bool=false,
)::Float64
    t = Float64(time_s)
    v = src.dc_offset_v
    if src.amplitude_v != 0.0 && src.frequency_hz > 0.0
        v += src.amplitude_v * sin(2.0 * pi * src.frequency_hz * t + src.phase_rad)
    elseif src.amplitude_v != 0.0
        v += src.amplitude_v * sin(src.phase_rad)
    end
    if !ignore_disturbances
        v += src.ramp_rate_v_per_s * (t - Float64(origin_s))
        if t >= src.step_time_s
            v += src.step_delta_v
        end
    end
    return v
end

"""Two-terminal independent current source delivering `i(t)` from `node_from` into `node_to`."""
struct CircuitCurrentSource <: AbstractCircuitComponent
    name::Symbol
    node_from::Int
    node_to::Int
    dc_offset_a::Float64
    amplitude_a::Float64
    frequency_hz::Float64
    phase_rad::Float64
    ramp_rate_a_per_s::Float64
    step_time_s::Float64
    step_delta_a::Float64

    function CircuitCurrentSource(
        name::Symbol,
        node_from::Integer,
        node_to::Integer;
        dc_offset_a::Real=0.0,
        amplitude_a::Real=0.0,
        frequency_hz::Real=0.0,
        phase_rad::Real=0.0,
        ramp_rate_a_per_s::Real=0.0,
        step_time_s::Real=Inf,
        step_delta_a::Real=0.0,
    )
        cname = _validate_component_name(name)
        from_n, to_n = _validate_distinct_nodes(node_from, node_to, "current source $(cname)")
        dc = Float64(dc_offset_a)
        amp = Float64(amplitude_a)
        freq = Float64(frequency_hz)
        ph = Float64(phase_rad)
        ramp = Float64(ramp_rate_a_per_s)
        st = Float64(step_time_s)
        sd = Float64(step_delta_a)
        all(isfinite, (dc, amp, freq, ph, ramp, sd)) ||
            throw(ArgumentError("current source $(cname) parameters must be finite"))
        freq >= 0.0 || throw(ArgumentError("current source $(cname) frequency_hz must be nonnegative"))
        return new(cname, from_n, to_n, dc, amp, freq, ph, ramp, st, sd)
    end
end

function evaluate_circuit_current_source(
    src::CircuitCurrentSource,
    time_s::Real,
    origin_s::Real=0.0;
    ignore_disturbances::Bool=false,
)::Float64
    t = Float64(time_s)
    i = src.dc_offset_a
    if src.amplitude_a != 0.0 && src.frequency_hz > 0.0
        i += src.amplitude_a * sin(2.0 * pi * src.frequency_hz * t + src.phase_rad)
    elseif src.amplitude_a != 0.0
        i += src.amplitude_a * sin(src.phase_rad)
    end
    if !ignore_disturbances
        i += src.ramp_rate_a_per_s * (t - Float64(origin_s))
        if t >= src.step_time_s
            i += src.step_delta_a
        end
    end
    return i
end

"""Two-terminal smooth nonlinear conductive element (`i = g*v + k*v^3` or `i = g*v + I_s*(exp(v/V_T) - 1)`)."""
struct CircuitNonlinearResistor <: AbstractCircuitComponent
    name::Symbol
    node_a::Int
    node_b::Int
    linear_conductance_s::Float64
    cubic_coefficient_a_per_v3::Float64
    saturation_current_a::Float64
    thermal_voltage_v::Float64

    function CircuitNonlinearResistor(
        name::Symbol,
        node_a::Integer,
        node_b::Integer;
        linear_conductance_s::Real=0.0,
        cubic_coefficient_a_per_v3::Real=0.0,
        saturation_current_a::Real=0.0,
        thermal_voltage_v::Real=1.0,
    )
        cname = _validate_component_name(name)
        a, b = _validate_distinct_nodes(node_a, node_b, "nonlinear resistor $(cname)")
        g = Float64(linear_conductance_s)
        k3 = Float64(cubic_coefficient_a_per_v3)
        isat = Float64(saturation_current_a)
        vt = Float64(thermal_voltage_v)
        all(isfinite, (g, k3, isat, vt)) ||
            throw(ArgumentError("nonlinear resistor $(cname) parameters must be finite"))
        g >= 0.0 && k3 >= 0.0 && isat >= 0.0 && vt > 0.0 ||
            throw(ArgumentError("nonlinear resistor $(cname) parameters must be nonnegative with positive thermal_voltage_v"))
        (k3 > 0.0 && isat > 0.0) &&
            throw(ArgumentError("nonlinear resistor $(cname) must choose either cubic or exponential constitutive law"))
        (g > 0.0 || k3 > 0.0 || isat > 0.0) ||
            throw(ArgumentError("nonlinear resistor $(cname) requires at least one positive constitutive coefficient"))
        return new(cname, a, b, g, k3, isat, vt)
    end
end

"""Discrete power semiconductor device (`:diode`, `:thyristor`, `:igbt`, `:mosfet`, `:gto`, or `:triac`)."""
struct CircuitSemiconductorValve <: AbstractCircuitComponent
    name::Symbol
    anode_node::Int
    cathode_node::Int
    kind::Symbol
    on_resistance_ohm::Float64
    off_conductance_s::Float64
    forward_voltage_drop_v::Float64
    holding_current_a::Float64
    interruptible_current_a::Float64
    antiparallel_diode::Bool
    diode_forward_voltage_v::Float64
    snubber_resistance_ohm::Union{Nothing,Float64}
    snubber_capacitance_f::Union{Nothing,Float64}
    dead_time_s::Float64
    minimum_pulse_width_s::Float64
    thermal_resistance_k_per_w::Vector{Float64}
    thermal_capacitance_j_per_k::Vector{Float64}
    ambient_temperature_k::Float64
    initially_closed::Bool

    function CircuitSemiconductorValve(
        name::Symbol,
        anode_node::Integer,
        cathode_node::Integer;
        kind::Symbol=:igbt,
        on_resistance_ohm::Real=1.0e-3,
        off_conductance_s::Real=1.0e-7,
        forward_voltage_drop_v::Real=0.0,
        holding_current_a::Real=0.0,
        interruptible_current_a::Real=1.0e4,
        antiparallel_diode::Bool=(kind in (:igbt, :mosfet)),
        diode_forward_voltage_v::Real=0.0,
        snubber_resistance_ohm::Union{Nothing,Real}=250.0,
        snubber_capacitance_f::Union{Nothing,Real}=1.0e-8,
        dead_time_s::Real=0.0,
        minimum_pulse_width_s::Real=0.0,
        thermal_resistance_k_per_w::AbstractVector{<:Real}=Float64[],
        thermal_capacitance_j_per_k::AbstractVector{<:Real}=Float64[],
        ambient_temperature_k::Real=300.0,
        initially_closed::Bool=false,
    )
        cname = _validate_component_name(name)
        a, b = _validate_distinct_nodes(anode_node, cathode_node, "semiconductor $(cname)")
        kind in (:diode, :thyristor, :igbt, :mosfet, :gto, :triac) ||
            throw(ArgumentError("unsupported semiconductor kind $(repr(kind))"))
        ron = Float64(on_resistance_ohm)
        goff = Float64(off_conductance_s)
        vf = Float64(forward_voltage_drop_v)
        ih = Float64(holding_current_a)
        ilim = Float64(interruptible_current_a)
        vdf = Float64(diode_forward_voltage_v)
        dt = Float64(dead_time_s)
        mpw = Float64(minimum_pulse_width_s)
        tamb = Float64(ambient_temperature_k)
        isfinite(ron) && ron > 0.0 || throw(ArgumentError("semiconductor $(cname) on_resistance_ohm must be positive"))
        isfinite(goff) && goff >= 0.0 || throw(ArgumentError("semiconductor $(cname) off_conductance_s must be nonnegative"))
        all(isfinite, (vf, ih, ilim, vdf, dt, mpw, tamb)) && vf >= 0.0 && ih >= 0.0 && ilim >= 0.0 && vdf >= 0.0 && dt >= 0.0 && mpw >= 0.0 && tamb > 0.0 ||
            throw(ArgumentError("semiconductor $(cname) voltage/current/time/temperature parameters must be valid"))
        (snubber_resistance_ohm === nothing) == (snubber_capacitance_f === nothing) ||
            throw(ArgumentError("semiconductor $(cname) snubber R and C must both be provided or both be nothing"))
        rs = snubber_resistance_ohm === nothing ? nothing : Float64(snubber_resistance_ohm)
        cs = snubber_capacitance_f === nothing ? nothing : Float64(snubber_capacitance_f)
        if rs !== nothing
            (isfinite(rs) && rs > 0.0 && isfinite(cs) && cs > 0.0) ||
                throw(ArgumentError("semiconductor $(cname) snubber R and C must be positive"))
        end
        rth = Float64.(collect(thermal_resistance_k_per_w))
        cth = Float64.(collect(thermal_capacitance_j_per_k))
        length(rth) == length(cth) ||
            throw(ArgumentError("semiconductor $(cname) Cauer thermal R and C vectors must have matching length"))
        all(x -> isfinite(x) && x > 0.0, rth) && all(x -> isfinite(x) && x > 0.0, cth) ||
            throw(ArgumentError("semiconductor $(cname) Cauer thermal R and C stages must be positive"))
        return new(
            cname, a, b, kind, ron, goff, vf, ih, ilim, antiparallel_diode, vdf,
            rs, cs, dt, mpw, rth, cth, tamb, initially_closed,
        )
    end
end

"""Complementary upper/lower half-bridge leg assembled from two `CircuitSemiconductorValve` devices."""
struct CircuitHalfBridgeLeg <: AbstractCircuitComponent
    name::Symbol
    dc_pos_node::Int
    ac_pole_node::Int
    dc_neg_node::Int
    upper_valve::CircuitSemiconductorValve
    lower_valve::CircuitSemiconductorValve

    function CircuitHalfBridgeLeg(
        name::Symbol,
        dc_pos_node::Integer,
        ac_pole_node::Integer,
        dc_neg_node::Integer;
        kind::Symbol=:igbt,
        on_resistance_ohm::Real=1.0e-3,
        off_conductance_s::Real=1.0e-7,
        forward_voltage_drop_v::Real=0.0,
        diode_forward_voltage_v::Real=0.0,
        snubber_resistance_ohm::Union{Nothing,Real}=250.0,
        snubber_capacitance_f::Union{Nothing,Real}=1.0e-8,
        dead_time_s::Real=0.0,
        thermal_resistance_k_per_w::AbstractVector{<:Real}=Float64[],
        thermal_capacitance_j_per_k::AbstractVector{<:Real}=Float64[],
        ambient_temperature_k::Real=300.0,
        initially_upper_on::Bool=false,
    )
        cname = _validate_component_name(name)
        kind in (:igbt, :mosfet, :gto) ||
            throw(ArgumentError("half-bridge leg $(cname) requires controlled switch kind (:igbt, :mosfet, or :gto)"))
        p_pos = Int(dc_pos_node)
        p_ac = Int(ac_pole_node)
        p_neg = Int(dc_neg_node)
        length(unique((p_pos, p_ac, p_neg))) == 3 && all(>=(0), (p_pos, p_ac, p_neg)) ||
            throw(ArgumentError("half-bridge leg $(cname) requires three distinct nonnegative terminal nodes"))
        upper = CircuitSemiconductorValve(
            Symbol(cname, :_upper),
            p_pos,
            p_ac;
            kind=kind,
            on_resistance_ohm=on_resistance_ohm,
            off_conductance_s=off_conductance_s,
            forward_voltage_drop_v=forward_voltage_drop_v,
            antiparallel_diode=true,
            diode_forward_voltage_v=diode_forward_voltage_v,
            snubber_resistance_ohm=snubber_resistance_ohm,
            snubber_capacitance_f=snubber_capacitance_f,
            dead_time_s=dead_time_s,
            thermal_resistance_k_per_w=thermal_resistance_k_per_w,
            thermal_capacitance_j_per_k=thermal_capacitance_j_per_k,
            ambient_temperature_k=ambient_temperature_k,
            initially_closed=initially_upper_on,
        )
        lower = CircuitSemiconductorValve(
            Symbol(cname, :_lower),
            p_ac,
            p_neg;
            kind=kind,
            on_resistance_ohm=on_resistance_ohm,
            off_conductance_s=off_conductance_s,
            forward_voltage_drop_v=forward_voltage_drop_v,
            antiparallel_diode=true,
            diode_forward_voltage_v=diode_forward_voltage_v,
            snubber_resistance_ohm=snubber_resistance_ohm,
            snubber_capacitance_f=snubber_capacitance_f,
            dead_time_s=dead_time_s,
            thermal_resistance_k_per_w=thermal_resistance_k_per_w,
            thermal_capacitance_j_per_k=thermal_capacitance_j_per_k,
            ambient_temperature_k=ambient_temperature_k,
            initially_closed=!initially_upper_on && dead_time_s == 0.0,
        )
        return new(cname, p_pos, p_ac, p_neg, upper, lower)
    end
end

# -----------------------------------------------------------------------------
# Measurement Sensors & Control System Blocks
# -----------------------------------------------------------------------------

"""Differential voltage sensor `y = scale * (v_pos - v_neg)` published to `output_signal`."""
struct NodeVoltageProbe <: AbstractCircuitSensor
    output_signal::Symbol
    node_pos::Int
    node_neg::Int
    scale::Float64

    function NodeVoltageProbe(
        output_signal::Symbol,
        node_pos::Integer,
        node_neg::Integer=0;
        scale::Real=1.0,
    )
        sig = _validate_component_name(output_signal)
        pos, neg = _validate_distinct_nodes(node_pos, node_neg, "voltage probe $(sig)")
        sc = Float64(scale)
        isfinite(sc) || throw(ArgumentError("voltage probe $(sig) scale must be finite"))
        return new(sig, pos, neg, sc)
    end
end

"""Component branch current sensor `y = scale * i_component` published to `output_signal`."""
struct BranchCurrentProbe <: AbstractCircuitSensor
    output_signal::Symbol
    component_name::Symbol
    port_index::Int
    scale::Float64

    function BranchCurrentProbe(
        output_signal::Symbol,
        component_name::Symbol;
        port_index::Integer=1,
        scale::Real=1.0,
    )
        sig = _validate_component_name(output_signal)
        cname = _validate_component_name(component_name)
        pidx = Int(port_index)
        pidx >= 1 || throw(ArgumentError("current probe $(sig) port_index must be >= 1"))
        sc = Float64(scale)
        isfinite(sc) || throw(ArgumentError("current probe $(sig) scale must be finite"))
        return new(sig, cname, pidx, sc)
    end
end

"""Constant scalar control signal generator."""
struct ConstantSignalBlock <: AbstractCircuitControlBlock
    name::Symbol
    output_signal::Symbol
    value::Float64

    function ConstantSignalBlock(name::Symbol, output_signal::Symbol, value::Real)
        cname = _validate_component_name(name)
        sig = _validate_component_name(output_signal)
        val = Float64(value)
        isfinite(val) || throw(ArgumentError("constant signal $(cname) value must be finite"))
        return new(cname, sig, val)
    end
end

"""DC, sinusoidal, or stepped control reference generator."""
struct ReferenceSignalBlock <: AbstractCircuitControlBlock
    name::Symbol
    output_signal::Symbol
    dc_value::Float64
    amplitude::Float64
    frequency_hz::Float64
    phase_rad::Float64
    ramp_rate_per_s::Float64
    step_time_s::Float64
    step_delta::Float64

    function ReferenceSignalBlock(
        name::Symbol,
        output_signal::Symbol;
        dc_value::Real=0.0,
        amplitude::Real=0.0,
        frequency_hz::Real=0.0,
        phase_rad::Real=0.0,
        ramp_rate_per_s::Real=0.0,
        step_time_s::Real=Inf,
        step_delta::Real=0.0,
    )
        cname = _validate_component_name(name)
        sig = _validate_component_name(output_signal)
        vals = Float64.((dc_value, amplitude, frequency_hz, phase_rad, ramp_rate_per_s, step_delta))
        all(isfinite, vals) && vals[3] >= 0.0 ||
            throw(ArgumentError("reference signal $(cname) parameters must be finite with nonnegative frequency"))
        return new(cname, sig, vals[1], vals[2], vals[3], vals[4], vals[5], Float64(step_time_s), vals[6])
    end
end

function evaluate_circuit_reference_signal(
    blk::ReferenceSignalBlock,
    time_s::Real,
    origin_s::Real=0.0;
    ignore_disturbances::Bool=false,
)::Float64
    t = Float64(time_s)
    y = blk.dc_value
    if blk.amplitude != 0.0 && blk.frequency_hz > 0.0
        y += blk.amplitude * sin(2.0 * pi * blk.frequency_hz * t + blk.phase_rad)
    elseif blk.amplitude != 0.0
        y += blk.amplitude * sin(blk.phase_rad)
    end
    if !ignore_disturbances
        y += blk.ramp_rate_per_s * (t - Float64(origin_s))
        if t >= blk.step_time_s
            y += blk.step_delta
        end
    end
    return y
end

"""Linear weighted signal combiner `y = bias + sum(gain_i * u_i)`."""
struct SummingJunctionBlock <: AbstractCircuitControlBlock
    name::Symbol
    output_signal::Symbol
    inputs::Vector{Tuple{Symbol,Float64}}
    bias::Float64

    function SummingJunctionBlock(
        name::Symbol,
        output_signal::Symbol,
        inputs::AbstractVector{<:Tuple{Symbol,Real}};
        bias::Real=0.0,
    )
        cname = _validate_component_name(name)
        sig = _validate_component_name(output_signal)
        isempty(inputs) && throw(ArgumentError("summing junction $(cname) requires at least one input"))
        clean_in = Tuple{Symbol,Float64}[(_validate_component_name(k), Float64(w)) for (k, w) in inputs]
        all(isfinite ∘ last, clean_in) && isfinite(Float64(bias)) ||
            throw(ArgumentError("summing junction $(cname) gains and bias must be finite"))
        return new(cname, sig, clean_in, Float64(bias))
    end
end

"""Continuous-time (`sample_period_s == 0`) or digital sampled (`sample_period_s > 0`) first-order low-pass filter `tau * dy/dt + y = K * u`."""
struct FirstOrderFilterBlock <: AbstractCircuitControlBlock
    name::Symbol
    input_signal::Symbol
    output_signal::Symbol
    time_constant_s::Float64
    gain::Float64
    sample_period_s::Float64
    initial_state::Float64

    function FirstOrderFilterBlock(
        name::Symbol,
        input_signal::Symbol,
        output_signal::Symbol;
        time_constant_s::Real,
        gain::Real=1.0,
        sample_period_s::Real=0.0,
        initial_state::Real=0.0,
    )
        cname = _validate_component_name(name)
        insig = _validate_component_name(input_signal)
        outsig = _validate_component_name(output_signal)
        tau = Float64(time_constant_s)
        g = Float64(gain)
        ts = Float64(sample_period_s)
        x0 = Float64(initial_state)
        isfinite(tau) && tau > 0.0 || throw(ArgumentError("filter $(cname) time_constant_s must be positive"))
        all(isfinite, (g, ts, x0)) && ts >= 0.0 ||
            throw(ArgumentError("filter $(cname) gain, sample_period_s, and initial_state must be finite"))
        return new(cname, insig, outsig, tau, g, ts, x0)
    end
end

"""Continuous-time or digital sampled proportional-integral regulator with anti-windup clamping and optional feedforward."""
struct PIControllerBlock <: AbstractCircuitControlBlock
    name::Symbol
    reference_signal::Symbol
    measurement_signal::Symbol
    output_signal::Symbol
    kp::Float64
    ki::Float64
    lower_limit::Float64
    upper_limit::Float64
    sample_period_s::Float64
    initial_integral::Float64
    feedforward_signal::Union{Nothing,Symbol}
    feedforward_gain::Float64

    function PIControllerBlock(
        name::Symbol,
        reference_signal::Symbol,
        measurement_signal::Symbol,
        output_signal::Symbol;
        kp::Real,
        ki::Real,
        output_limits::Tuple{Real,Real}=(-Inf, Inf),
        sample_period_s::Real=0.0,
        initial_integral::Real=0.0,
        feedforward_signal::Union{Nothing,Symbol}=nothing,
        feedforward_gain::Real=1.0,
    )
        cname = _validate_component_name(name)
        ref = _validate_component_name(reference_signal)
        meas = _validate_component_name(measurement_signal)
        out = _validate_component_name(output_signal)
        kp_f = Float64(kp)
        ki_f = Float64(ki)
        lo = Float64(output_limits[1])
        hi = Float64(output_limits[2])
        ts = Float64(sample_period_s)
        x0 = Float64(initial_integral)
        ffg = Float64(feedforward_gain)
        all(isfinite, (kp_f, ki_f, ts, x0, ffg)) && ts >= 0.0 && lo < hi ||
            throw(ArgumentError("PI controller $(cname) parameters and limits are invalid"))
        return new(cname, ref, meas, out, kp_f, ki_f, lo, hi, ts, x0, feedforward_signal, ffg)
    end
end

"""Single-phase quadrature-delay / SOGI synchronous phase-locked loop with circular `2*pi` phase state."""
struct SinglePhasePLLBlock <: AbstractCircuitControlBlock
    name::Symbol
    voltage_signal::Symbol
    angle_signal::Symbol
    frequency_signal::Symbol
    sin_signal::Symbol
    cos_signal::Symbol
    nominal_frequency_hz::Float64
    kp::Float64
    ki::Float64
    sogi_gain::Float64
    sample_period_s::Float64

    function SinglePhasePLLBlock(
        name::Symbol,
        voltage_signal::Symbol,
        angle_signal::Symbol;
        frequency_signal::Symbol=Symbol(name, :_freq_hz),
        sin_signal::Symbol=Symbol(name, :_sin),
        cos_signal::Symbol=Symbol(name, :_cos),
        nominal_frequency_hz::Real=50.0,
        kp::Real=40.0,
        ki::Real=800.0,
        sogi_gain::Real=1.4142135623730951,
        sample_period_s::Real=0.0,
    )
        cname = _validate_component_name(name)
        vsig = _validate_component_name(voltage_signal)
        asig = _validate_component_name(angle_signal)
        fsig = _validate_component_name(frequency_signal)
        ssig = _validate_component_name(sin_signal)
        csig = _validate_component_name(cos_signal)
        fn = Float64(nominal_frequency_hz)
        kp_f = Float64(kp)
        ki_f = Float64(ki)
        ks = Float64(sogi_gain)
        ts = Float64(sample_period_s)
        all(isfinite, (fn, kp_f, ki_f, ks, ts)) && fn > 0.0 && ks > 0.0 && ts >= 0.0 ||
            throw(ArgumentError("PLL $(cname) parameters must be finite and positive"))
        return new(cname, vsig, asig, fsig, ssig, csig, fn, kp_f, ki_f, ks, ts)
    end
end

"""PWM carrier modulator driving a single switch, complementary switch pair, or `CircuitHalfBridgeLeg` (supports both sub-tick exact switching and fixed-grid digital hardware timing)."""
struct CarrierPWMModulatorBlock <: AbstractCircuitControlBlock
    name::Symbol
    modulation_signal::Symbol
    target_name::Symbol
    complementary_target_name::Union{Nothing,Symbol}
    carrier_frequency_hz::Float64
    carrier_phase_rad::Float64
    modulation_min::Float64
    modulation_max::Float64
    hardware_fixed_grid::Bool
    sample_period_s::Float64

    function CarrierPWMModulatorBlock(
        name::Symbol,
        modulation_signal::Symbol,
        target_name::Symbol;
        complementary_target_name::Union{Nothing,Symbol}=nothing,
        carrier_frequency_hz::Real,
        carrier_phase_rad::Real=0.0,
        modulation_range::Tuple{Real,Real}=(-1.0, 1.0),
        hardware_fixed_grid::Bool=false,
        sample_period_s::Real=0.0,
    )
        cname = _validate_component_name(name)
        msig = _validate_component_name(modulation_signal)
        tgt = _validate_component_name(target_name)
        fc = Float64(carrier_frequency_hz)
        ph = Float64(carrier_phase_rad)
        mmin = Float64(modulation_range[1])
        mmax = Float64(modulation_range[2])
        ts = Float64(sample_period_s)
        isfinite(fc) && fc > 0.0 && isfinite(ph) && isfinite(mmin) && isfinite(mmax) && mmin < mmax && isfinite(ts) && ts >= 0.0 ||
            throw(ArgumentError("PWM modulator $(cname) parameters are invalid"))
        return new(cname, msig, tgt, complementary_target_name, fc, ph, mmin, mmax, hardware_fixed_grid, ts)
    end
end

"""Phase-controlled thyristor gate trigger synchronized to an AC frequency and phase offset `firing_angle_rad` (constant or signal-driven)."""
struct ThyristorPhaseTriggerBlock <: AbstractCircuitControlBlock
    name::Symbol
    target_valve_name::Symbol
    frequency_hz::Float64
    sync_phase_rad::Float64
    firing_angle_rad::Float64
    firing_angle_signal::Union{Nothing,Symbol}
    pulse_width_rad::Float64
    half_cycle_polarity::Int

    function ThyristorPhaseTriggerBlock(
        name::Symbol,
        target_valve_name::Symbol;
        frequency_hz::Real,
        firing_angle_rad::Real=0.0,
        firing_angle_signal::Union{Nothing,Symbol}=nothing,
        sync_phase_rad::Real=0.0,
        pulse_width_rad::Real=deg2rad(20.0),
        half_cycle_polarity::Integer=1,
    )
        cname = _validate_component_name(name)
        tgt = _validate_component_name(target_valve_name)
        f = Float64(frequency_hz)
        alpha = Float64(firing_angle_rad)
        sph = Float64(sync_phase_rad)
        pw = Float64(pulse_width_rad)
        pol = Int(half_cycle_polarity)
        isfinite(f) && f > 0.0 && all(isfinite, (alpha, sph, pw)) && 0.0 < pw <= pi && pol in (1, -1) ||
            throw(ArgumentError("thyristor trigger $(cname) parameters are invalid"))
        return new(cname, tgt, f, sph, alpha, firing_angle_signal, pw, pol)
    end
end

"""Hysteresis relay / comparator driving a controlled semiconductor switch."""
struct HysteresisComparatorBlock <: AbstractCircuitControlBlock
    name::Symbol
    input_signal::Symbol
    target_switch_name::Symbol
    lower_threshold::Float64
    upper_threshold::Float64
    invert::Bool
    initial_output_on::Bool

    function HysteresisComparatorBlock(
        name::Symbol,
        input_signal::Symbol,
        target_switch_name::Symbol;
        lower_threshold::Real,
        upper_threshold::Real,
        invert::Bool=false,
        initial_output_on::Bool=false,
    )
        cname = _validate_component_name(name)
        insig = _validate_component_name(input_signal)
        tgt = _validate_component_name(target_switch_name)
        lo = Float64(lower_threshold)
        hi = Float64(upper_threshold)
        isfinite(lo) && isfinite(hi) && lo <= hi ||
            throw(ArgumentError("hysteresis comparator $(cname) requires finite lower_threshold <= upper_threshold"))
        return new(cname, insig, tgt, lo, hi, invert, initial_output_on)
    end
end

"""User-defined continuous or sampled equation block `(state, inputs, t_s, dt_s) -> (next_state, outputs)`."""
struct CustomEquationControlBlock{F} <: AbstractCircuitControlBlock
    name::Symbol
    input_signals::Vector{Symbol}
    output_signals::Vector{Symbol}
    state_dimension::Int
    state_scales::Vector{Float64}
    circular_state_indices::Vector{Int}
    unbounded_drift::Bool
    sample_period_s::Float64
    initial_state::Vector{Float64}
    update_fn::F

    function CustomEquationControlBlock(
        name::Symbol,
        input_signals::AbstractVector{Symbol},
        output_signals::AbstractVector{Symbol},
        update_fn::F;
        state_dimension::Integer=0,
        state_scales::AbstractVector{<:Real}=ones(Float64, Int(state_dimension)),
        circular_state_indices::AbstractVector{<:Integer}=Int[],
        unbounded_drift::Bool=false,
        sample_period_s::Real=0.0,
        initial_state::AbstractVector{<:Real}=zeros(Float64, Int(state_dimension)),
    ) where {F}
        cname = _validate_component_name(name)
        sdim = Int(state_dimension)
        sdim >= 0 || throw(ArgumentError("custom control block $(cname) state_dimension must be nonnegative"))
        length(initial_state) == sdim && length(state_scales) == sdim ||
            throw(ArgumentError("custom control block $(cname) state_scales and initial_state must match state_dimension"))
        sc = Float64.(collect(state_scales))
        x0 = Float64.(collect(initial_state))
        cidx = Int.(collect(circular_state_indices))
        ts = Float64(sample_period_s)
        all(x -> isfinite(x) && x > 0.0, sc) && all(isfinite, x0) && all(i -> 1 <= i <= sdim, cidx) && isfinite(ts) && ts >= 0.0 ||
            throw(ArgumentError("custom control block $(cname) state parameters are invalid"))
        return new{F}(
            cname,
            Symbol.(collect(input_signals)),
            Symbol.(collect(output_signals)),
            sdim,
            sc,
            cidx,
            unbounded_drift,
            ts,
            x0,
            update_fn,
        )
    end
end

# -----------------------------------------------------------------------------
# Declarative Circuit Builder, Model & Study
# -----------------------------------------------------------------------------

mutable struct CircuitBuilder
    name::Symbol
    components::Vector{AbstractCircuitComponent}
    probes::Vector{AbstractCircuitSensor}
    controls::Vector{AbstractCircuitControlBlock}

    function CircuitBuilder(name::Symbol=:custom_circuit)
        return new(_validate_component_name(name), AbstractCircuitComponent[], AbstractCircuitSensor[], AbstractCircuitControlBlock[])
    end
end

function add_component!(builder::CircuitBuilder, component::AbstractCircuitComponent)
    existing = Set{Symbol}()
    for c in builder.components
        push!(existing, c.name)
        if c isa CircuitHalfBridgeLeg
            push!(existing, c.upper_valve.name, c.lower_valve.name)
        end
    end
    component.name in existing && throw(ArgumentError("duplicate circuit component name $(component.name)"))
    if component isa CircuitHalfBridgeLeg
        (component.upper_valve.name in existing || component.lower_valve.name in existing) &&
            throw(ArgumentError("duplicate half-bridge valve name in $(component.name)"))
    end
    push!(builder.components, component)
    return component
end

function add_probe!(builder::CircuitBuilder, probe::AbstractCircuitSensor)
    any(p -> p.output_signal == probe.output_signal, builder.probes) &&
        throw(ArgumentError("duplicate probe signal name $(probe.output_signal)"))
    push!(builder.probes, probe)
    return probe
end

function add_control!(builder::CircuitBuilder, block::AbstractCircuitControlBlock)
    any(b -> b.name == block.name, builder.controls) &&
        throw(ArgumentError("duplicate control block name $(block.name)"))
    push!(builder.controls, block)
    return block
end

add_resistor!(b::CircuitBuilder, name::Symbol, a::Integer, c::Integer; kwargs...) =
    add_component!(b, CircuitResistor(name, a, c; kwargs...))
add_inductor!(b::CircuitBuilder, name::Symbol, a::Integer, c::Integer; kwargs...) =
    add_component!(b, CircuitInductor(name, a, c; kwargs...))
add_capacitor!(b::CircuitBuilder, name::Symbol, a::Integer, c::Integer; kwargs...) =
    add_component!(b, CircuitCapacitor(name, a, c; kwargs...))
add_series_rl!(b::CircuitBuilder, name::Symbol, a::Integer, c::Integer; kwargs...) =
    add_component!(b, CircuitSeriesRL(name, a, c; kwargs...))
add_series_rlc!(b::CircuitBuilder, name::Symbol, a::Integer, c::Integer; kwargs...) =
    add_component!(b, CircuitSeriesRLC(name, a, c; kwargs...))
add_mutual_inductor!(b::CircuitBuilder, name::Symbol, ports, R, L; kwargs...) =
    add_component!(b, CircuitMutualInductor(name, ports, R, L; kwargs...))
add_ideal_transformer!(b::CircuitBuilder, name::Symbol, pp::Integer, pn::Integer, sp::Integer, sn::Integer; kwargs...) =
    add_component!(b, CircuitIdealTransformer(name, pp, pn, sp, sn; kwargs...))
add_voltage_source!(b::CircuitBuilder, name::Symbol, pos::Integer, neg::Integer; kwargs...) =
    add_component!(b, CircuitVoltageSource(name, pos, neg; kwargs...))
add_current_source!(b::CircuitBuilder, name::Symbol, from_n::Integer, to_n::Integer; kwargs...) =
    add_component!(b, CircuitCurrentSource(name, from_n, to_n; kwargs...))
add_nonlinear_resistor!(b::CircuitBuilder, name::Symbol, a::Integer, c::Integer; kwargs...) =
    add_component!(b, CircuitNonlinearResistor(name, a, c; kwargs...))
add_diode!(b::CircuitBuilder, name::Symbol, anode::Integer, cathode::Integer; kwargs...) =
    add_component!(b, CircuitSemiconductorValve(name, anode, cathode; kind=:diode, antiparallel_diode=false, kwargs...))
add_thyristor!(b::CircuitBuilder, name::Symbol, anode::Integer, cathode::Integer; kwargs...) =
    add_component!(b, CircuitSemiconductorValve(name, anode, cathode; kind=:thyristor, antiparallel_diode=false, kwargs...))
add_igbt!(b::CircuitBuilder, name::Symbol, anode::Integer, cathode::Integer; kwargs...) =
    add_component!(b, CircuitSemiconductorValve(name, anode, cathode; kind=:igbt, kwargs...))
add_mosfet!(b::CircuitBuilder, name::Symbol, anode::Integer, cathode::Integer; kwargs...) =
    add_component!(b, CircuitSemiconductorValve(name, anode, cathode; kind=:mosfet, kwargs...))
add_half_bridge_leg!(b::CircuitBuilder, name::Symbol, dc_pos::Integer, ac_pole::Integer, dc_neg::Integer; kwargs...) =
    add_component!(b, CircuitHalfBridgeLeg(name, dc_pos, ac_pole, dc_neg; kwargs...))

function _flatten_circuit_components(components::AbstractVector{<:AbstractCircuitComponent})
    flat = AbstractCircuitComponent[]
    legs = CircuitHalfBridgeLeg[]
    for c in components
        if c isa CircuitHalfBridgeLeg
            push!(legs, c)
            push!(flat, c.upper_valve, c.lower_valve)
        else
            push!(flat, c)
        end
    end
    return Tuple(flat), Tuple(legs)
end

"""Immutable assembled electrical circuit and control graph with automatic topological validation."""
struct CircuitModel{C<:Tuple,L<:Tuple,P<:Tuple,B<:Tuple}
    name::Symbol
    components::C
    bridge_legs::L
    probes::P
    controls::B
    node_count::Int
    signature_sha256::String

    function CircuitModel(
        name::Symbol,
        components::AbstractVector{<:AbstractCircuitComponent},
        probes::AbstractVector{<:AbstractCircuitSensor}=AbstractCircuitSensor[],
        controls::AbstractVector{<:AbstractCircuitControlBlock}=AbstractCircuitControlBlock[],
    )
        cname = _validate_component_name(name)
        isempty(components) && throw(ArgumentError("circuit $(cname) must contain at least one electrical component"))
        flat_comps, legs = _flatten_circuit_components(components)
        max_node = 0
        used_nodes = Set{Int}([0])
        comp_names = Set{Symbol}(c.name for c in flat_comps)
        for leg in legs
            push!(comp_names, leg.name)
        end
        for c in flat_comps
            for n in _component_nodes(c)
                push!(used_nodes, n)
                max_node = max(max_node, n)
            end
        end
        max_node > 0 || throw(ArgumentError("circuit $(cname) must include at least one non-ground node (> 0)"))
        for nid in 1:max_node
            nid in used_nodes || throw(ArgumentError(
                "circuit $(cname) node numbering has an unused node index $(nid); number circuit nodes contiguously 1..$(max_node)",
            ))
        end
        for pr in probes
            if pr isa NodeVoltageProbe
                max(pr.node_pos, pr.node_neg) <= max_node ||
                    throw(ArgumentError("voltage probe $(pr.output_signal) references undefined node > $(max_node)"))
            elseif pr isa BranchCurrentProbe
                pr.component_name in comp_names ||
                    throw(ArgumentError("current probe $(pr.output_signal) references unknown component $(pr.component_name)"))
            end
        end
        sig = bytes2hex(sha256(join((
            "aimora-general-circuit-v1",
            String(cname),
            repr(flat_comps),
            repr(probes),
            repr(controls),
        ), '\n')))
        return new{typeof(flat_comps),typeof(legs),Tuple{typeof.(probes)...},Tuple{typeof.(controls)...}}(
            cname,
            flat_comps,
            legs,
            Tuple(probes),
            Tuple(controls),
            max_node,
            sig,
        )
    end
end

build_circuit(builder::CircuitBuilder) =
    CircuitModel(builder.name, builder.components, builder.probes, builder.controls)

function _component_nodes(c::AbstractCircuitComponent)
    if c isa Union{CircuitResistor,CircuitInductor,CircuitCapacitor,CircuitSeriesRL,CircuitSeriesRLC,CircuitNonlinearResistor}
        return (c.node_a, c.node_b)
    elseif c isa CircuitVoltageSource
        return (c.node_pos, c.node_neg)
    elseif c isa CircuitCurrentSource
        return (c.node_from, c.node_to)
    elseif c isa CircuitSemiconductorValve
        return (c.anode_node, c.cathode_node)
    elseif c isa CircuitIdealTransformer
        return (c.primary_pos, c.primary_neg, c.secondary_pos, c.secondary_neg)
    elseif c isa CircuitMutualInductor
        ns = Int[]
        for (a, b) in c.ports
            push!(ns, a, b)
        end
        return Tuple(ns)
    elseif c isa CircuitHalfBridgeLeg
        return (c.dc_pos_node, c.ac_pole_node, c.dc_neg_node)
    end
    return ()
end

# -----------------------------------------------------------------------------
# Connectivity, DAE Structure, Fast/Slow Mode & Strategy/Timestep Analyzer
# -----------------------------------------------------------------------------

struct CircuitConnectivityReport
    node_count::Int
    connected_subgraphs::Vector{Vector{Int}}
    grounded_subgraphs::BitVector
    floating_nodes::Vector{Int}
    ac_nodes::Vector{Int}
    dc_nodes::Vector{Int}
    switching_bridge_nodes::Vector{Int}
    homopolar_grounded_loops::Int
    voltage_capacitor_loop_hazard::Bool
    inductor_current_cutset_hazard::Bool
end

struct CircuitDynamicalModeEstimate
    owner::Symbol
    role::Symbol
    dimension::Int
    timescale_s::Float64
    fast_mode::Bool
end

struct CircuitEquationAnalysis
    connectivity::CircuitConnectivityReport
    differential_dimension::Int
    algebraic_dimension::Int
    history_dimension::Int
    discrete_switching_count::Int
    hardware_task_count::Int
    mode_estimates::Vector{CircuitDynamicalModeEstimate}
    excitation_frequencies_hz::Vector{Float64}
    switching_frequencies_hz::Vector{Float64}
    fundamental_frequency_hz::Float64
    fundamental_period_s::Float64
    frequencies_commensurate::Bool
    aperiodic_reason::Symbol
    recommended_strategy::ModelInitializationStrategy
    recommended_integration_method::Symbol
    recommended_timestep_s::Float64
    preserve_hardware_fixed_grid::Bool
    state_roles::ModelStateRoleDescriptor
end

function _analyze_connectivity(circuit::CircuitModel)::CircuitConnectivityReport
    N = circuit.node_count
    adj = [Set{Int}() for _ in 0:N]
    add_edge!(u::Int, v::Int) = (push!(adj[u + 1], v); push!(adj[v + 1], u))

    vc_adj = [Int[] for _ in 0:N]
    vc_edges = Tuple{Int,Int}[]
    non_inductive_degree = zeros(Int, N)
    non_switch_adj = [Set{Int}() for _ in 0:N]
    switch_nodes = Set{Int}()
    ac_seed_nodes = Set{Int}()
    dc_seed_nodes = Set{Int}()
    grounded_ac_sources = 0

    for c in circuit.components
        ns = _component_nodes(c)
        for i in 1:length(ns), j in (i + 1):length(ns)
            add_edge!(ns[i], ns[j])
        end
        if c isa CircuitSemiconductorValve
            c.anode_node > 0 && push!(switch_nodes, c.anode_node)
            c.cathode_node > 0 && push!(switch_nodes, c.cathode_node)
            c.anode_node > 0 && (non_inductive_degree[c.anode_node] += 1)
            c.cathode_node > 0 && (non_inductive_degree[c.cathode_node] += 1)
        else
            for i in 1:length(ns), j in (i + 1):length(ns)
                push!(non_switch_adj[ns[i] + 1], ns[j])
                push!(non_switch_adj[ns[j] + 1], ns[i])
            end
        end
        if c isa CircuitCapacitor || (c isa CircuitVoltageSource && c.series_resistance_ohm == 0.0)
            a, b = c isa CircuitCapacitor ? (c.node_a, c.node_b) : (c.node_pos, c.node_neg)
            push!(vc_edges, (a, b))
            push!(vc_adj[a + 1], b)
            push!(vc_adj[b + 1], a)
        end
        if !(c isa Union{CircuitInductor,CircuitSeriesRL,CircuitMutualInductor,CircuitCurrentSource})
            for n in ns
                n > 0 && (non_inductive_degree[n] += 1)
            end
        elseif c isa CircuitInductor && c.series_resistance_ohm == 0.0
            # Pure inductor without parallel conductance
        elseif c isa Union{CircuitInductor,CircuitSeriesRL,CircuitMutualInductor}
            # Companion discrete conductance 1/(R + 2L/dt) connects nodes, but check pure current-source cutset separately
            for n in ns
                n > 0 && (non_inductive_degree[n] += 1)
            end
        end
        if c isa CircuitVoltageSource
            if c.amplitude_v != 0.0 && c.frequency_hz > 0.0
                c.node_pos > 0 && push!(ac_seed_nodes, c.node_pos)
                c.node_neg > 0 && push!(ac_seed_nodes, c.node_neg)
                (c.node_pos == 0 || c.node_neg == 0) && (grounded_ac_sources += 1)
            elseif c.dc_offset_v != 0.0
                c.node_pos > 0 && push!(dc_seed_nodes, c.node_pos)
                c.node_neg > 0 && push!(dc_seed_nodes, c.node_neg)
            end
        elseif c isa CircuitCurrentSource
            if c.amplitude_a != 0.0 && c.frequency_hz > 0.0
                c.node_from > 0 && push!(ac_seed_nodes, c.node_from)
                c.node_to > 0 && push!(ac_seed_nodes, c.node_to)
            elseif c.dc_offset_a != 0.0
                c.node_from > 0 && push!(dc_seed_nodes, c.node_from)
                c.node_to > 0 && push!(dc_seed_nodes, c.node_to)
            end
        end
    end

    visited = falses(N + 1)
    subgraphs = Vector{Vector{Int}}()
    grounded_flags = BitVector()
    floating = Int[]
    for start in 1:N
        visited[start + 1] && continue
        queue = Int[start]
        visited[start + 1] = true
        comp_nodes = Int[]
        has_gnd = false
        while !isempty(queue)
            u = popfirst!(queue)
            if u == 0
                has_gnd = true
            else
                push!(comp_nodes, u)
            end
            for v in adj[u + 1]
                if !visited[v + 1]
                    visited[v + 1] = true
                    push!(queue, v)
                end
            end
        end
        sort!(comp_nodes)
        push!(subgraphs, comp_nodes)
        push!(grounded_flags, has_gnd)
        !has_gnd && append!(floating, comp_nodes)
    end

    # Cycle detection in {Capacitor, IdealVoltageSource} subgraph: E >= V_active - C_components + 1
    vc_visited = falses(N + 1)
    vc_loop = false
    for u in 0:N
        (vc_visited[u + 1] || isempty(vc_adj[u + 1])) && continue
        q = Int[u]
        vc_visited[u + 1] = true
        v_cnt = 0
        deg_sum = 0
        while !isempty(q)
            x = popfirst!(q)
            v_cnt += 1
            deg_sum += length(vc_adj[x + 1])
            for y in vc_adj[x + 1]
                if !vc_visited[y + 1]
                    vc_visited[y + 1] = true
                    push!(q, y)
                end
            end
        end
        e_cnt = div(deg_sum, 2)
        if e_cnt >= v_cnt
            vc_loop = true
        end
    end

    cutset_hazard = any(==(0), non_inductive_degree)

    # Propagate AC vs DC subnetworks across non-switching branches
    ac_set = copy(ac_seed_nodes)
    changed = true
    while changed
        changed = false
        for u in collect(ac_set)
            for v in non_switch_adj[u + 1]
                if v > 0 && !(v in ac_set) && !(v in dc_seed_nodes)
                    push!(ac_set, v)
                    changed = true
                end
            end
        end
    end
    dc_set = copy(dc_seed_nodes)
    changed = true
    while changed
        changed = false
        for u in collect(dc_set)
            for v in non_switch_adj[u + 1]
                if v > 0 && !(v in dc_set) && !(v in ac_set)
                    push!(dc_set, v)
                    changed = true
                end
            end
        end
    end
    # Remaining capacitor-connected nodes behind rectifier/bridge legs default to DC bus domain
    for c in circuit.components
        if c isa CircuitCapacitor
            for n in (c.node_a, c.node_b)
                if n > 0 && !(n in ac_set) && (n in switch_nodes)
                    push!(dc_set, n)
                end
            end
        end
    end

    homopolar_loops = (grounded_ac_sources >= 2 && !isempty(switch_nodes)) ? (grounded_ac_sources - 1) : 0
    return CircuitConnectivityReport(
        N,
        subgraphs,
        grounded_flags,
        sort!(floating),
        sort!(collect(ac_set)),
        sort!(collect(dc_set)),
        sort!(collect(switch_nodes)),
        homopolar_loops,
        vc_loop,
        cutset_hazard,
    )
end

function _commensurate_fundamental_frequency(freqs::Vector{Float64})::Tuple{Bool,Float64}
    pos = sort!(unique([f for f in freqs if f > 0.0]))
    isempty(pos) && return (true, 0.0)
    length(pos) == 1 && return (true, pos[1])
    f_min = pos[1]
    # Search for a greatest common fundamental f0 = f_min / q with integer q in 1..4
    # (keeps periodic fundamental horizon within <= 4 cycles of the slowest AC excitation;
    # multi-grid beats like 50 Hz + 60 Hz have 100 ms beat period and are classified incommensurate
    # for single-frequency periodic steady-state unless commensurate harmonics)
    for q in 1:4
        f0 = f_min / q
        ok = all(pos) do fk
            ratio = fk / f0
            r_int = round(Int, ratio)
            r_int >= 1 && isapprox(ratio, r_int; atol=1.0e-7, rtol=1.0e-7)
        end
        ok && return (true, f0)
    end
    return (false, f_min)
end

function _snap_commensurate_timestep(
    raw_dt::Float64,
    period_s::Float64,
    sample_periods::Vector{Float64},
)::Float64
    dt = clamp(raw_dt, 2.0e-7, 1.0e-3)
    base_intervals = Float64[]
    period_s > 0.0 && push!(base_intervals, period_s)
    for ts in sample_periods
        ts > 0.0 && push!(base_intervals, ts)
    end
    if isempty(base_intervals)
        # Snap to clean 1-2-5 engineering grid
        exp10 = 10.0^floor(log10(dt))
        for m in (1.0, 2.0, 2.5, 5.0, 10.0)
            cand = m * exp10
            cand >= 0.8 * dt && return cand
        end
        return dt
    end
    t_min = minimum(base_intervals)
    n_sub = max(1, ceil(Int, t_min / dt))
    for mult in n_sub:(n_sub + 2000)
        cand = t_min / mult
        ok = all(base_intervals) do tint
            r = tint / cand
            isapprox(r, round(r); atol=1.0e-8, rtol=1.0e-8)
        end
        ok && return cand
    end
    return t_min / n_sub
end

"""Study container coupling a `CircuitModel` with horizon, automatic/fixed timestep, and automatic/overridden integration method."""
struct CircuitStudy{M<:CircuitModel}
    circuit::M
    start_time_s::Float64
    stop_time_s::Float64
    requested_timestep::Union{Symbol,Float64}
    timestep_s::Float64
    requested_integration_method::Symbol
    integration_method::Symbol
    preserve_hardware_fixed_grid::Bool
    analysis::CircuitEquationAnalysis

    function CircuitStudy(
        circuit::M;
        start_time_s::Real=0.0,
        stop_time_s::Real=0.04,
        timestep_s::Union{Symbol,Real}=:automatic,
        integration_method::Symbol=:automatic,
        preserve_hardware_fixed_grid::Bool=true,
        fast_mode_decay_threshold::Real=0.10,
    ) where {M<:CircuitModel}
        t0 = Float64(start_time_s)
        tf = Float64(stop_time_s)
        isfinite(t0) && isfinite(tf) && tf > t0 ||
            throw(ArgumentError("CircuitStudy requires finite stop_time_s > start_time_s"))
        req_dt = timestep_s isa Symbol ? timestep_s : Float64(timestep_s)
        if req_dt isa Symbol
            req_dt === :automatic || throw(ArgumentError("timestep_s symbol must be :automatic"))
        else
            isfinite(req_dt) && req_dt > 0.0 || throw(ArgumentError("timestep_s must be finite and positive"))
        end
        integration_method in (:automatic, :trapezoidal, :event_localized_trapezoidal_with_bdf1_damping, :backward_euler) ||
            throw(ArgumentError("unsupported integration_method $(repr(integration_method))"))
        analysis = _compute_circuit_equation_analysis(
            circuit,
            t0,
            tf,
            req_dt,
            integration_method,
            preserve_hardware_fixed_grid,
            Float64(fast_mode_decay_threshold),
        )
        eff_dt = req_dt isa Symbol ? analysis.recommended_timestep_s : req_dt
        # Ensure stop_time_s - start_time_s has an integer step count when automatic timestep is selected
        if req_dt isa Symbol
            horizon = tf - t0
            steps = max(2, round(Int, horizon / eff_dt))
            if !isapprox(steps * eff_dt, horizon; atol=1.0e-10, rtol=1.0e-10)
                eff_dt = horizon / steps
            end
        end
        eff_method = integration_method === :automatic ? analysis.recommended_integration_method : integration_method
        return new{M}(
            circuit,
            t0,
            tf,
            req_dt,
            eff_dt,
            integration_method,
            eff_method,
            preserve_hardware_fixed_grid,
            analysis,
        )
    end
end

function _compute_circuit_equation_analysis(
    circuit::CircuitModel,
    start_time_s::Float64,
    stop_time_s::Float64,
    req_dt::Union{Symbol,Float64},
    req_method::Symbol,
    preserve_hw_grid::Bool,
    fast_mode_decay_threshold::Float64,
)::CircuitEquationAnalysis
    conn = _analyze_connectivity(circuit)

    ex_freqs = Float64[]
    sw_freqs = Float64[]
    sample_periods = Float64[]
    has_ramp = false
    has_initial_step = false
    has_nonzero_excitation = false
    has_unbounded_integrator = false
    min_dead_or_pulse_s = Inf

    cap_count = 0
    ind_count = 0
    rlc_count = 0
    mutual_port_count = 0
    ideal_v_constraints = 0
    valve_count = 0
    snubber_count = 0
    thermal_stages = 0
    thermal_devices = 0

    # Assemble nominal nodal conductance and capacitance for electrical RC/RL timescale spectrum
    N = circuit.node_count
    G_nom = zeros(Float64, N, N)
    C_node = zeros(Float64, N)
    rl_taus = Float64[]

    stamp_g!(a::Int, b::Int, g::Float64) = begin
        a > 0 && (G_nom[a, a] += g)
        b > 0 && (G_nom[b, b] += g)
        (a > 0 && b > 0) && (G_nom[a, b] -= g; G_nom[b, a] -= g)
    end

    for c in circuit.components
        if c isa CircuitResistor
            stamp_g!(c.node_a, c.node_b, inv(c.resistance_ohm))
        elseif c isa CircuitCapacitor
            cap_count += 1
            c.node_a > 0 && (C_node[c.node_a] += c.capacitance_f)
            c.node_b > 0 && (C_node[c.node_b] += c.capacitance_f)
        elseif c isa CircuitInductor
            ind_count += 1
            r_eff = max(c.series_resistance_ohm, 1.0e-3)
            push!(rl_taus, c.inductance_h / r_eff)
            stamp_g!(c.node_a, c.node_b, inv(max(r_eff, 1.0)))
        elseif c isa CircuitSeriesRL
            ind_count += 1
            r_eff = max(c.resistance_ohm, 1.0e-3)
            push!(rl_taus, c.inductance_h / r_eff)
            stamp_g!(c.node_a, c.node_b, inv(max(r_eff, 1.0)))
        elseif c isa CircuitSeriesRLC
            rlc_count += 1
            if c.inductance_h > 0.0
                push!(rl_taus, c.inductance_h / max(c.resistance_ohm, 1.0e-2))
                push!(rl_taus, 2.0 * pi * sqrt(c.inductance_h * c.capacitance_f))
            else
                push!(rl_taus, max(c.resistance_ohm, 1.0) * c.capacitance_f)
            end
        elseif c isa CircuitMutualInductor
            np = length(c.ports)
            mutual_port_count += np
            R_reg = c.resistance_matrix_ohm + 1.0e-3 * Matrix{Float64}(I, np, np)
            vals = real.(eigvals(R_reg \ c.inductance_matrix_h))
            for v in vals
                v > 0.0 && isfinite(v) && push!(rl_taus, v)
            end
        elseif c isa CircuitIdealTransformer
            ideal_v_constraints += 1
        elseif c isa CircuitVoltageSource
            if c.series_resistance_ohm == 0.0
                ideal_v_constraints += 1
                stamp_g!(c.node_pos, c.node_neg, 1.0e3)
            else
                stamp_g!(c.node_pos, c.node_neg, inv(c.series_resistance_ohm))
            end
            (c.dc_offset_v != 0.0 || c.amplitude_v != 0.0) && (has_nonzero_excitation = true)
            (c.amplitude_v != 0.0 && c.frequency_hz > 0.0) && push!(ex_freqs, c.frequency_hz)
            c.ramp_rate_v_per_s != 0.0 && (has_ramp = true)
            (isapprox(c.step_time_s, start_time_s; atol=1.0e-12) && c.step_delta_v != 0.0) && (has_initial_step = true)
        elseif c isa CircuitCurrentSource
            (c.dc_offset_a != 0.0 || c.amplitude_a != 0.0) && (has_nonzero_excitation = true)
            (c.amplitude_a != 0.0 && c.frequency_hz > 0.0) && push!(ex_freqs, c.frequency_hz)
            c.ramp_rate_a_per_s != 0.0 && (has_ramp = true)
            (isapprox(c.step_time_s, start_time_s; atol=1.0e-12) && c.step_delta_a != 0.0) && (has_initial_step = true)
        elseif c isa CircuitNonlinearResistor
            g_lin = max(c.linear_conductance_s, 1.0e-4)
            stamp_g!(c.node_a, c.node_b, g_lin)
        elseif c isa CircuitSemiconductorValve
            valve_count += 1
            # Geometric-mean nominal conductance for linear mode scale estimation
            g_mid = sqrt(inv(c.on_resistance_ohm) * max(c.off_conductance_s, 1.0e-4))
            stamp_g!(c.anode_node, c.cathode_node, g_mid)
            c.snubber_resistance_ohm !== nothing && (snubber_count += 1)
            if !isempty(c.thermal_capacitance_j_per_k)
                thermal_devices += 1
                thermal_stages += length(c.thermal_capacitance_j_per_k)
            end
            c.dead_time_s > 0.0 && (min_dead_or_pulse_s = min(min_dead_or_pulse_s, c.dead_time_s))
            c.minimum_pulse_width_s > 0.0 && (min_dead_or_pulse_s = min(min_dead_or_pulse_s, c.minimum_pulse_width_s))
        end
    end

    filter_count = 0
    pi_count = 0
    pll_count = 0
    custom_state_dim = 0
    pwm_count = 0
    thyristor_trig_count = 0
    hyst_count = 0
    hw_task_count = 0
    ctrl_taus = Float64[]

    for blk in circuit.controls
        if blk isa ReferenceSignalBlock
            (blk.dc_value != 0.0 || blk.amplitude != 0.0) && (has_nonzero_excitation = true)
            (blk.amplitude != 0.0 && blk.frequency_hz > 0.0) && push!(ex_freqs, blk.frequency_hz)
            blk.ramp_rate_per_s != 0.0 && (has_ramp = true)
            (isapprox(blk.step_time_s, start_time_s; atol=1.0e-12) && blk.step_delta != 0.0) && (has_initial_step = true)
        elseif blk isa FirstOrderFilterBlock
            filter_count += 1
            push!(ctrl_taus, blk.time_constant_s)
            if blk.sample_period_s > 0.0
                push!(sample_periods, blk.sample_period_s)
                hw_task_count += 1
            end
        elseif blk isa PIControllerBlock
            pi_count += 1
            blk.ki != 0.0 && push!(ctrl_taus, max(abs(blk.kp / blk.ki), 1.0e-3))
            if blk.sample_period_s > 0.0
                push!(sample_periods, blk.sample_period_s)
                hw_task_count += 1
            end
        elseif blk isa SinglePhasePLLBlock
            pll_count += 1
            push!(ex_freqs, blk.nominal_frequency_hz)
            blk.ki != 0.0 && push!(ctrl_taus, max(abs(blk.kp / blk.ki), 1.0e-3))
            if blk.sample_period_s > 0.0
                push!(sample_periods, blk.sample_period_s)
                hw_task_count += 1
            end
        elseif blk isa CarrierPWMModulatorBlock
            pwm_count += 1
            push!(sw_freqs, blk.carrier_frequency_hz)
            if blk.hardware_fixed_grid
                hw_task_count += 1
                blk.sample_period_s > 0.0 && push!(sample_periods, blk.sample_period_s)
            elseif blk.sample_period_s > 0.0
                push!(sample_periods, blk.sample_period_s)
            end
        elseif blk isa ThyristorPhaseTriggerBlock
            thyristor_trig_count += 1
            push!(ex_freqs, blk.frequency_hz)
        elseif blk isa HysteresisComparatorBlock
            hyst_count += 1
        elseif blk isa CustomEquationControlBlock
            custom_state_dim += blk.state_dimension
            blk.unbounded_drift && (has_unbounded_integrator = true)
            if blk.sample_period_s > 0.0
                push!(sample_periods, blk.sample_period_s)
                hw_task_count += 1
            end
        end
    end

    all_periodic_freqs = !isempty(ex_freqs) ? ex_freqs : sw_freqs
    commensurate, f_fund = _commensurate_fundamental_frequency(all_periodic_freqs)
    # If both AC excitation and PWM carrier exist, also verify carrier is commensurate or handled via sub-tick/periodic window
    if commensurate && !isempty(ex_freqs) && !isempty(sw_freqs)
        for fsw in sw_freqs
            ratio = fsw / f_fund
            if !isapprox(ratio, round(ratio); atol=1.0e-6, rtol=1.0e-6)
                commensurate = false
            end
        end
    end
    period_s = (commensurate && f_fund > 0.0) ? inv(f_fund) : 0.0
    eff_period = period_s > 0.0 ? period_s : 0.02

    # Compute RC timescales from diagonal/nodal effective resistance
    rc_taus = Float64[]
    for i in 1:N
        if C_node[i] > 0.0
            g_ii = max(G_nom[i, i], 1.0e-3)
            push!(rc_taus, C_node[i] / g_ii)
        end
    end

    modes = CircuitDynamicalModeEstimate[]
    diff_groups = NamedTuple{(:owner, :role, :dimension, :coordinate_basis, :symmetry, :timescale_s, :fast_mode, :circular_period),Tuple{Symbol,Symbol,Int,Symbol,Symbol,Float64,Bool,Float64}}[]
    alg_groups = NamedTuple{(:owner, :role, :dimension),Tuple{Symbol,Symbol,Int}}[]
    hist_groups = NamedTuple{(:owner, :kind, :dimension),Tuple{Symbol,Symbol,Int}}[]
    prop_blocks = NamedTuple{(:owner, :kind, :stage_count, :group_count),Tuple{Symbol,Symbol,Int,Int}}[]
    delay_rings = NamedTuple{(:owner, :sample_count, :sample_period_s, :channels),Tuple{Symbol,Int,Float64,Int}}[]
    sw_owners = NamedTuple{(:owner, :device_count, :subtick_capable),Tuple{Symbol,Int,Bool}}[]
    hw_tasks = NamedTuple{(:owner, :kind, :period_ticks),Tuple{Symbol,Symbol,Int}}[]

    diff_syms = Symbol[]
    alg_syms = Symbol[:nodal_voltages]
    disc_syms = Symbol[]
    hist_syms = Symbol[]
    sched_syms = Symbol[]

    push!(alg_groups, (owner=:nodal_network, role=:nodal_voltage_v, dimension=N))
    if ideal_v_constraints > 0
        push!(alg_syms, :ideal_voltage_constraint_currents)
        push!(alg_groups, (owner=:ideal_voltage_constraints, role=:constraint_current_a, dimension=ideal_v_constraints))
    end
    if !isempty(circuit.probes) || !isempty(circuit.controls)
        sig_dim = length(circuit.probes) + length(circuit.controls)
        push!(alg_syms, :control_signal_bus)
        push!(alg_groups, (owner=:control_signal_graph, role=:signal_values, dimension=sig_dim))
    end

    if cap_count > 0
        tau_c = isempty(rc_taus) ? 1.0e-3 : maximum(rc_taus)
        fast_c = exp(-eff_period / max(tau_c, 1.0e-12)) < fast_mode_decay_threshold
        push!(modes, CircuitDynamicalModeEstimate(:capacitor_branches, :capacitor_voltage_v, cap_count, tau_c, fast_c))
        push!(diff_syms, :capacitor_voltages)
        push!(hist_syms, :capacitor_companion_histories)
        push!(diff_groups, (
            owner=:capacitor_branches, role=:capacitor_voltage_v, dimension=cap_count,
            coordinate_basis=:branch_physical, symmetry=:none, timescale_s=tau_c, fast_mode=fast_c, circular_period=0.0,
        ))
        push!(hist_groups, (owner=:capacitor_branches, kind=:trapezoidal_companion, dimension=3 * cap_count))
    end
    if ind_count + mutual_port_count > 0
        dim_l = ind_count + mutual_port_count
        tau_l = isempty(rl_taus) ? 1.0e-2 : maximum(rl_taus)
        fast_l = exp(-eff_period / max(tau_l, 1.0e-12)) < fast_mode_decay_threshold
        push!(modes, CircuitDynamicalModeEstimate(:inductive_branches, :inductor_current_a, dim_l, tau_l, fast_l))
        push!(diff_syms, :inductor_currents)
        push!(hist_syms, :inductor_companion_histories)
        push!(diff_groups, (
            owner=:inductive_branches, role=:inductor_current_a, dimension=dim_l,
            coordinate_basis=(dim_l % 3 == 0 ? :clarke_alpha_beta : :branch_physical),
            symmetry=(dim_l % 3 == 0 ? :so2_complex_pair : :none),
            timescale_s=tau_l, fast_mode=fast_l, circular_period=0.0,
        ))
        push!(hist_groups, (owner=:inductive_branches, kind=:trapezoidal_companion, dimension=3 * dim_l))
    end
    if rlc_count > 0
        tau_rlc = isempty(rl_taus) ? eff_period : maximum(rl_taus)
        fast_rlc = exp(-eff_period / max(tau_rlc, 1.0e-12)) < fast_mode_decay_threshold
        push!(modes, CircuitDynamicalModeEstimate(:series_rlc_branches, :inductor_current_and_capacitor_voltage, 2 * rlc_count, tau_rlc, fast_rlc))
        push!(diff_syms, :series_rlc_states)
        push!(hist_syms, :series_rlc_companion_histories)
        push!(diff_groups, (
            owner=:series_rlc_branches, role=:inductor_current_and_capacitor_voltage, dimension=2 * rlc_count,
            coordinate_basis=:branch_physical, symmetry=:none, timescale_s=tau_rlc, fast_mode=fast_rlc, circular_period=0.0,
        ))
        push!(hist_groups, (owner=:series_rlc_branches, kind=:trapezoidal_companion, dimension=5 * rlc_count))
    end
    if snubber_count > 0
        push!(modes, CircuitDynamicalModeEstimate(:semiconductor_snubbers, :snubber_voltage_v, snubber_count, 2.5e-6, true))
        push!(diff_syms, :snubber_capacitor_voltages)
        push!(hist_syms, :snubber_companion_histories)
        push!(diff_groups, (
            owner=:semiconductor_snubbers, role=:snubber_voltage_v, dimension=snubber_count,
            coordinate_basis=:device_branch, symmetry=:none, timescale_s=2.5e-6, fast_mode=true, circular_period=0.0,
        ))
        push!(hist_groups, (owner=:semiconductor_snubbers, kind=:rc_snubber_history, dimension=4 * snubber_count))
    end
    if thermal_stages > 0
        tau_th = 0.25
        for c in circuit.components
            if c isa CircuitSemiconductorValve && !isempty(c.thermal_capacitance_j_per_k)
                tau_th = max(tau_th, sum(c.thermal_resistance_k_per_w) * sum(c.thermal_capacitance_j_per_k))
            end
        end
        push!(modes, CircuitDynamicalModeEstimate(:semiconductor_cauer_thermal, :junction_and_stage_temperature_k, thermal_stages, tau_th, false))
        push!(diff_syms, :semiconductor_thermal_temperatures)
        push!(diff_groups, (
            owner=:semiconductor_cauer_thermal, role=:junction_and_stage_temperature_k, dimension=thermal_stages,
            coordinate_basis=:cauer_ladder, symmetry=:linear_lti_propagator, timescale_s=tau_th, fast_mode=false, circular_period=0.0,
        ))
        push!(prop_blocks, (owner=:semiconductor_cauer_thermal, kind=:cauer_thermal_ladder, stage_count=thermal_stages, group_count=thermal_devices))
    end

    ctrl_diff_dim = filter_count + pi_count + 4 * pll_count + custom_state_dim
    if ctrl_diff_dim > 0
        tau_ctrl = isempty(ctrl_taus) ? eff_period : maximum(ctrl_taus)
        fast_ctrl = exp(-eff_period / max(tau_ctrl, 1.0e-12)) < fast_mode_decay_threshold
        push!(modes, CircuitDynamicalModeEstimate(:control_system_blocks, :filter_pi_pll_and_custom_states, ctrl_diff_dim, tau_ctrl, fast_ctrl))
        push!(diff_syms, :control_block_states)
        push!(diff_groups, (
            owner=:control_system_blocks, role=:filter_pi_pll_and_custom_states, dimension=ctrl_diff_dim,
            coordinate_basis=:control_coordinates, symmetry=(pll_count > 0 ? :s1_phase_angle : :none),
            timescale_s=tau_ctrl, fast_mode=fast_ctrl, circular_period=(pll_count > 0 ? 2.0 * pi : 0.0),
        ))
        if filter_count > 0
            push!(prop_blocks, (owner=:first_order_control_filters, kind=:lti_low_pass_filter, stage_count=filter_count, group_count=filter_count))
        end
    end

    total_sw = valve_count + pwm_count + thyristor_trig_count + hyst_count
    if valve_count > 0
        push!(disc_syms, :semiconductor_conduction_modes)
        push!(sw_owners, (owner=:power_semiconductors, device_count=valve_count, subtick_capable=true))
    end
    if pwm_count + thyristor_trig_count + hyst_count > 0
        push!(disc_syms, :modulator_and_comparator_events)
        subtick_mod = any(b -> (b isa CarrierPWMModulatorBlock && !b.hardware_fixed_grid) || b isa ThyristorPhaseTriggerBlock || b isa HysteresisComparatorBlock, circuit.controls)
        push!(sw_owners, (owner=:control_switching_surfaces, device_count=(pwm_count + thyristor_trig_count + hyst_count), subtick_capable=subtick_mod))
    end

    # Automatic integration method & timestep selection
    has_switching = total_sw > 0
    rec_method = has_switching ? :event_localized_trapezoidal_with_bdf1_damping : :trapezoidal

    f_max_sw = isempty(sw_freqs) ? 0.0 : maximum(sw_freqs)
    f_max_ex = isempty(ex_freqs) ? 0.0 : maximum(ex_freqs)
    elec_taus = [t for t in vcat(rc_taus, rl_taus) if t > 1.0e-7]
    tau_elec_fast = isempty(elec_taus) ? Inf : minimum(elec_taus)

    dt_candidates = Float64[1.0e-4]
    f_max_ex > 0.0 && push!(dt_candidates, inv(400.0 * f_max_ex))
    f_max_sw > 0.0 && push!(dt_candidates, inv(40.0 * f_max_sw))
    isfinite(tau_elec_fast) && push!(dt_candidates, max(2.0e-6, 0.25 * tau_elec_fast))
    isfinite(min_dead_or_pulse_s) && push!(dt_candidates, max(1.0e-6, 0.5 * min_dead_or_pulse_s))
    for ts in sample_periods
        ts > 0.0 && push!(dt_candidates, ts)
    end
    push!(dt_candidates, (stop_time_s - start_time_s) / 20.0)
    raw_dt = minimum(dt_candidates)
    rec_dt = _snap_commensurate_timestep(raw_dt, period_s, sample_periods)
    eff_dt_for_check = req_dt isa Symbol ? rec_dt : req_dt

    if hw_task_count > 0
        push!(sched_syms, :digital_control_and_hardware_pwm_tasks)
        for blk in circuit.controls
            if (blk isa Union{FirstOrderFilterBlock,PIControllerBlock,SinglePhasePLLBlock,CustomEquationControlBlock} && blk.sample_period_s > 0.0)
                pticks = max(1, round(Int, blk.sample_period_s / eff_dt_for_check))
                push!(hw_tasks, (owner=blk.name, kind=:sampled_control_task, period_ticks=pticks))
            elseif blk isa CarrierPWMModulatorBlock && blk.hardware_fixed_grid
                pticks = max(1, round(Int, inv(blk.carrier_frequency_hz) / eff_dt_for_check))
                push!(hw_tasks, (owner=blk.name, kind=:fixed_grid_hardware_pwm, period_ticks=pticks))
            end
        end
    end

    # Determine excitation periodicity & recommended initialization strategy
    step_commensurate = if period_s > 0.0
        steps = period_s / eff_dt_for_check
        isapprox(steps, round(steps); atol=1.0e-8, rtol=1.0e-8)
    else
        true
    end

    aperiodic_reason = if !isempty(conn.floating_nodes)
        :floating_ungrounded_subgraph
    elseif conn.voltage_capacitor_loop_hazard
        :voltage_capacitor_loop_hazard
    elseif has_ramp
        :active_ramp_excitation
    elseif has_initial_step
        :initial_step_disturbance
    elseif has_unbounded_integrator
        :open_loop_unbounded_integrator
    elseif !has_nonzero_excitation
        :deenergized_circuit
    elseif !commensurate
        :incommensurate_frequencies
    elseif period_s > 0.0 && !step_commensurate
        :non_integer_steps_per_period
    else
        :none
    end

    rec_strategy = if aperiodic_reason in (
        :active_ramp_excitation,
        :initial_step_disturbance,
        :open_loop_unbounded_integrator,
        :incommensurate_frequencies,
        :non_integer_steps_per_period,
    )
        TransientInitialization
    elseif isempty(ex_freqs) && isempty(sw_freqs)
        SteadyStateInitialization
    elseif period_s > 0.0
        PeriodicInitialization
    else
        SteadyStateInitialization
    end

    inv_obj = DynamicStateInventory(
        differential=Tuple(diff_syms),
        algebraic=Tuple(alg_syms),
        discrete=Tuple(disc_syms),
        delayed_history=Tuple(hist_syms),
        scheduler=Tuple(sched_syms),
    )
    roles = ModelStateRoleDescriptor(
        inv_obj,
        diff_groups,
        alg_groups,
        hist_groups,
        prop_blocks,
        delay_rings,
        sw_owners,
        hw_tasks,
    )

    diff_dim = sum((g.dimension for g in diff_groups); init=0)
    alg_dim = sum((g.dimension for g in alg_groups); init=0)
    hist_dim = sum((g.dimension for g in hist_groups); init=0)

    return CircuitEquationAnalysis(
        conn,
        diff_dim,
        alg_dim,
        hist_dim,
        total_sw,
        hw_task_count,
        modes,
        sort!(unique(ex_freqs)),
        sort!(unique(sw_freqs)),
        commensurate ? f_fund : 0.0,
        period_s,
        commensurate,
        aperiodic_reason,
        rec_strategy,
        rec_method,
        rec_dt,
        preserve_hw_grid && hw_task_count > 0,
        roles,
    )
end

"""Analyze governing circuit equations, connectivity, differential/algebraic state roles, fast/slow modes, strategy, integration method, and timestep."""
analyze_circuit_equations(study::CircuitStudy) = study.analysis

function analyze_circuit_equations(
    circuit::CircuitModel;
    start_time_s::Real=0.0,
    stop_time_s::Real=0.04,
    timestep_s::Union{Symbol,Real}=:automatic,
    integration_method::Symbol=:automatic,
    preserve_hardware_fixed_grid::Bool=true,
    fast_mode_decay_threshold::Real=0.10,
)
    return CircuitStudy(
        circuit;
        start_time_s=start_time_s,
        stop_time_s=stop_time_s,
        timestep_s=timestep_s,
        integration_method=integration_method,
        preserve_hardware_fixed_grid=preserve_hardware_fixed_grid,
        fast_mode_decay_threshold=fast_mode_decay_threshold,
    ).analysis
end

# -----------------------------------------------------------------------------
# Initialization Diagnostics, Execution Traces & Typed Results
# -----------------------------------------------------------------------------

struct CircuitInitializationReport
    schema::Symbol
    strategy::ModelInitializationStrategy
    status::Symbol
    solver_method::Symbol
    integration_method::Symbol
    timestep_s::Float64
    period_s::Float64
    iteration_count::Int
    state_dimension::Int
    maximum_absolute_residual::Float64
    maximum_scaled_residual::Float64
    first_step_maximum_scaled_discontinuity::Float64
    maximum_kcl_residual_a::Float64
    diagnostic_code::Symbol
    dominant_state_owner::Symbol
    diagnostics::Vector{String}
    state_signature_sha256::String
end

struct CircuitPeriodicInitializationError <: Exception
    diagnostic_code::Symbol
    dominant_state_owner::Symbol
    message::String
    report::CircuitInitializationReport
end

function Base.showerror(io::IO, err::CircuitPeriodicInitializationError)
    print(
        io,
        "CircuitPeriodicInitializationError(",
        err.diagnostic_code,
        ", owner=",
        err.dominant_state_owner,
        "): ",
        err.message,
    )
end

struct CircuitExecutionTrace
    time_s::Vector{Float64}
    node_voltage_v::Matrix{Float64}
    component_names::Vector{Symbol}
    component_current_a::Matrix{Float64}
    signal_names::Vector{Symbol}
    signal_values::Matrix{Float64}
    switch_names::Vector{Symbol}
    switch_conducting::BitMatrix
    stored_energy_j::Vector{Float64}
    source_power_w::Vector{Float64}
    dissipated_power_w::Vector{Float64}
    kcl_residual_a::Vector{Float64}
    energy_balance_residual_j::Vector{Float64}
end

struct CircuitExecutionResult
    circuit_name::Symbol
    analysis::CircuitEquationAnalysis
    initialization::Union{Nothing,CircuitInitializationReport}
    trace::CircuitExecutionTrace
    maximum_kcl_residual_a::Float64
    maximum_energy_balance_residual_j::Float64
    switching_event_count::Int
    deterministic_signature_sha256::String
end

end
