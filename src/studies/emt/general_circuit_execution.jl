# Unified circuit-, component-, and equation-level EMT execution, DC steady-state
# equilibrium solver, sub-tick PWM/thyristor event localization, conservation
# accounting, and common circuit-level periodic initialization adapter.

mutable struct CircuitControlBlockState
    block_name::Symbol
    kind::Symbol
    continuous_state::Vector{Float64}
    held_outputs::Vector{Float64}
    circular_mask::BitVector
    state_scales::Vector{Float64}
    sample_period_s::Float64
    next_sample_tick::Int
    hysteresis_on::Bool
end

mutable struct GeneralCircuitRuntime{S<:GeneralCircuits.CircuitStudy,N}
    study::S
    network::N
    component_elements::Vector{Any}
    component_kinds::Vector{Symbol}
    valves::Tuple{Vararg{Nonlinear.PowerSemiconductorSwitch}}
    valve_lookup::Dict{Symbol,Int}
    bridge_leg_lookup::Dict{Symbol,Tuple{Int,Int}}
    ideal_constraint_map::Vector{Int}
    control_states::Vector{CircuitControlBlockState}
    signal_bus::Dict{Symbol,Float64}
    signal_names::Vector{Symbol}
    subtick_switching_enabled::Bool
    ignore_disturbances::Bool
    time_s::Float64
    source_energy_j::Float64
    dissipated_energy_j::Float64
    initial_stored_energy_j::Float64
    previous_source_power_w::Float64
    previous_dissipated_power_w::Float64
    linear_companion_energy_residual_j::Float64
    last_kcl_residual_a::Float64
    switching_event_count::Int
    post_event_damping_pending::Bool
end

mutable struct GeneralCircuitRecorder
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
    write_index::Int
end

mutable struct GeneralCircuitIntegrator{R<:GeneralCircuitRuntime,T}
    runtime::R
    transaction::T
    recorder::GeneralCircuitRecorder
    accepted_step_index::Int
    completed::Bool
    failed::Bool
    last_failure::Union{Nothing,String}
    initialization_report::Union{Nothing,GeneralCircuits.CircuitInitializationReport}
end

function _build_circuit_semiconductor_valve(
    spec::GeneralCircuits.CircuitSemiconductorValve;
    include_snubber::Bool=true,
)
    snubber = (!include_snubber || spec.snubber_resistance_ohm === nothing) ? nothing :
        Nonlinear.SeriesRCSnubber(spec.snubber_resistance_ohm, spec.snubber_capacitance_f)
    gate_driver = spec.kind === :diode ? nothing :
        Nonlinear.PowerSemiconductorGateDriver(
            dead_time_s=spec.dead_time_s,
            minimum_pulse_width_s=spec.minimum_pulse_width_s,
            initially_on=spec.initially_closed,
        )
    ap_diode = spec.antiparallel_diode ?
        Nonlinear.AntiparallelDiodeParameters(
            forward_voltage_v=spec.diode_forward_voltage_v,
            on_conductance_s=inv(spec.on_resistance_ohm),
        ) : nothing
    ext_fid = if !isempty(spec.thermal_capacitance_j_per_k)
        prov = StudyCore.ParameterProvenance(
            "caller-declared semiconductor Cauer thermal ladder",
            "kelvin per watt, joule per kelvin, and kelvin",
            "direct Float64 SI values",
            "deterministic circuit specification",
            "passive Cauer thermal network",
            StudyCore.PhysicalModelParameter,
        )
        th = Nonlinear.CauerThermalFidelity(
            spec.thermal_capacitance_j_per_k,
            spec.thermal_resistance_k_per_w;
            ambient_temperature_k=spec.ambient_temperature_k,
            initial_temperature_k=fill(spec.ambient_temperature_k, length(spec.thermal_capacitance_j_per_k)),
            provenance=prov,
        )
        Nonlinear.PowerSemiconductorExtendedFidelity(thermal=th, provenance=prov)
    else
        prov = StudyCore.ParameterProvenance(
            "caller-declared circuit power semiconductor parameters",
            "ohm, siemens, volt, ampere, and second",
            "direct Float64 SI values",
            "deterministic circuit specification",
            "piecewise-linear semiconductor with localized switching surfaces",
            StudyCore.PhysicalModelParameter,
        )
        content_hash = bytes2hex(sha256(join((
            string(spec.name),
            string(spec.kind),
            repr(spec.on_resistance_ohm),
            repr(spec.off_conductance_s),
            repr(spec.forward_voltage_drop_v),
            repr(spec.holding_current_a),
        ), ':')))
        decl = Nonlinear.DeclaredSemiconductorModelIdentity(
            :aimora_generic_semiconductor_v1,
            v"1.0.0",
            "AIMORA.GeneralCircuits.CircuitSemiconductorValve",
            content_hash,
            "MIT",
            :public,
            prov,
        )
        Nonlinear.PowerSemiconductorExtendedFidelity(declared_model=decl, provenance=prov)
    end
    on_g = inv(spec.on_resistance_ohm)
    valve = if spec.kind === :diode
        Nonlinear.DiodeValveSwitch(
            spec.anode_node, spec.cathode_node;
            on_conductance=on_g,
            off_conductance=spec.off_conductance_s,
            forward_voltage_drop_v=spec.forward_voltage_drop_v,
            snubber=snubber,
            extended_fidelity=ext_fid,
            initially_closed=spec.initially_closed,
        )
    elseif spec.kind === :thyristor
        Nonlinear.ThyristorValveSwitch(
            spec.anode_node, spec.cathode_node;
            gate_driver=gate_driver,
            holding_current=spec.holding_current_a,
            on_conductance=on_g,
            off_conductance=spec.off_conductance_s,
            forward_voltage_drop_v=spec.forward_voltage_drop_v,
            snubber=snubber,
            extended_fidelity=ext_fid,
            initially_closed=spec.initially_closed,
        )
    elseif spec.kind === :igbt
        Nonlinear.IGBTSwitch(
            spec.anode_node, spec.cathode_node;
            gate_driver=gate_driver,
            antiparallel_diode=ap_diode,
            on_conductance=on_g,
            off_conductance=spec.off_conductance_s,
            forward_voltage_drop_v=spec.forward_voltage_drop_v,
            snubber=snubber,
            extended_fidelity=ext_fid,
            initially_closed=spec.initially_closed,
        )
    elseif spec.kind === :mosfet
        Nonlinear.MOSFETSwitch(
            spec.anode_node, spec.cathode_node;
            gate_driver=gate_driver,
            antiparallel_diode=ap_diode,
            on_conductance=on_g,
            off_conductance=spec.off_conductance_s,
            forward_voltage_drop_v=spec.forward_voltage_drop_v,
            snubber=snubber,
            extended_fidelity=ext_fid,
            initially_closed=spec.initially_closed,
        )
    elseif spec.kind === :gto
        Nonlinear.GateTurnOffThyristorSwitch(
            spec.anode_node, spec.cathode_node;
            gate_driver=gate_driver,
            holding_current=spec.holding_current_a,
            interruptible_current_a=spec.interruptible_current_a,
            antiparallel_diode=ap_diode,
            on_conductance=on_g,
            off_conductance=spec.off_conductance_s,
            forward_voltage_drop_v=spec.forward_voltage_drop_v,
            snubber=snubber,
            extended_fidelity=ext_fid,
            initially_closed=spec.initially_closed,
        )
    else
        Nonlinear.TriacSwitch(
            spec.anode_node, spec.cathode_node;
            gate_driver=gate_driver,
            holding_current=spec.holding_current_a,
            on_conductance=on_g,
            off_conductance=spec.off_conductance_s,
            forward_voltage_drop_v=spec.forward_voltage_drop_v,
            snubber=snubber,
            extended_fidelity=ext_fid,
            initially_closed=spec.initially_closed,
        )
    end
    Nonlinear.power_semiconductor_event_localization!(valve)
    return valve
end

function _instantiate_control_block_state(blk::GeneralCircuits.AbstractCircuitControlBlock)
    if blk isa GeneralCircuits.ConstantSignalBlock
        return CircuitControlBlockState(blk.name, :constant, Float64[], Float64[blk.value], falses(0), Float64[], 0.0, 0, false)
    elseif blk isa GeneralCircuits.ReferenceSignalBlock
        return CircuitControlBlockState(blk.name, :reference, Float64[], Float64[blk.dc_value], falses(0), Float64[], 0.0, 0, false)
    elseif blk isa GeneralCircuits.SummingJunctionBlock
        return CircuitControlBlockState(blk.name, :sum, Float64[], Float64[blk.bias], falses(0), Float64[], 0.0, 0, false)
    elseif blk isa GeneralCircuits.FirstOrderFilterBlock
        sc = max(1.0, abs(blk.initial_state))
        return CircuitControlBlockState(blk.name, :lpf, Float64[blk.initial_state], Float64[blk.initial_state], falses(1), Float64[sc], blk.sample_period_s, 0, false)
    elseif blk isa GeneralCircuits.PIControllerBlock
        sc = max(1.0, abs(blk.initial_integral), isfinite(blk.upper_limit) ? 0.25 * abs(blk.upper_limit) : 1.0)
        return CircuitControlBlockState(blk.name, :pi, Float64[blk.initial_integral], Float64[blk.initial_integral], falses(1), Float64[sc], blk.sample_period_s, 0, false)
    elseif blk isa GeneralCircuits.SinglePhasePLLBlock
        w0 = 2.0 * pi * blk.nominal_frequency_hz
        # States: [theta_rad, omega_int_rad_s, sogi_v_alpha, sogi_qv_beta]
        cmask = BitVector((true, false, false, false))
        scales = Float64[1.0, max(10.0, 0.05 * w0), 50.0, 50.0]
        return CircuitControlBlockState(blk.name, :pll1ph, Float64[0.0, 0.0, 0.0, 0.0], Float64[0.0, blk.nominal_frequency_hz, 0.0, 1.0], cmask, scales, blk.sample_period_s, 0, false)
    elseif blk isa GeneralCircuits.CarrierPWMModulatorBlock
        return CircuitControlBlockState(blk.name, :pwm, Float64[], Float64[0.5], falses(0), Float64[], blk.sample_period_s, 0, false)
    elseif blk isa GeneralCircuits.ThyristorPhaseTriggerBlock
        return CircuitControlBlockState(blk.name, :thyristor_trigger, Float64[], Float64[blk.firing_angle_rad], falses(0), Float64[], 0.0, 0, false)
    elseif blk isa GeneralCircuits.HysteresisComparatorBlock
        return CircuitControlBlockState(blk.name, :hysteresis, Float64[], Float64[blk.initial_output_on ? 1.0 : 0.0], falses(0), Float64[], 0.0, 0, blk.initial_output_on)
    elseif blk isa GeneralCircuits.CustomEquationControlBlock
        cmask = falses(blk.state_dimension)
        for idx in blk.circular_state_indices
            cmask[idx] = true
        end
        return CircuitControlBlockState(
            blk.name,
            :custom,
            copy(blk.initial_state),
            zeros(Float64, length(blk.output_signals)),
            cmask,
            copy(blk.state_scales),
            blk.sample_period_s,
            0,
            false,
        )
    end
    throw(ArgumentError("unsupported control block $(typeof(blk))"))
end

function _seed_general_circuit_runtime(
    study::GeneralCircuits.CircuitStudy;
    subtick_switching_enabled::Bool=true,
    ignore_disturbances::Bool=false,
)
    circuit = study.circuit
    t0 = study.start_time_s
    linear_elements = Any[]
    nonlinear_devices = Any[]
    valve_list = Nonlinear.PowerSemiconductorSwitch[]
    valve_lookup = Dict{Symbol,Int}()
    ideal_constraints = NonlinearNetwork.IdealVoltageConstraint[]
    comp_elements = Vector{Any}(undef, length(circuit.components))
    comp_kinds = Vector{Symbol}(undef, length(circuit.components))
    ideal_constraint_map = zeros(Int, length(circuit.components))

    nom_v = 100.0
    nom_r = 10.0

    for (idx, c) in enumerate(circuit.components)
        if c isa GeneralCircuits.CircuitResistor
            el = Branches.ConductanceBranch(c.node_a, c.node_b, inv(c.resistance_ohm))
            push!(linear_elements, el)
            comp_elements[idx] = el
            comp_kinds[idx] = :resistor
            nom_r = min(nom_r, max(c.resistance_ohm, 1.0e-2))
        elseif c isa GeneralCircuits.CircuitInductor
            r_eff = c.series_resistance_ohm
            if r_eff > 0.0
                el = Branches.SeriesRLBranch(
                    c.node_a, c.node_b, r_eff, c.inductance_h,
                    c.initial_current_a, r_eff * c.initial_current_a, c.initial_current_a,
                )
            else
                el = Branches.SeriesRLBranch(
                    c.node_a, c.node_b, 0.0, c.inductance_h,
                    c.initial_current_a, 0.0, c.initial_current_a,
                )
            end
            push!(linear_elements, el)
            comp_elements[idx] = el
            comp_kinds[idx] = :inductor
        elseif c isa GeneralCircuits.CircuitSeriesRL
            el = Branches.SeriesRLBranch(
                c.node_a, c.node_b, c.resistance_ohm, c.inductance_h,
                c.initial_current_a, c.resistance_ohm * c.initial_current_a, c.initial_current_a,
            )
            push!(linear_elements, el)
            comp_elements[idx] = el
            comp_kinds[idx] = :series_rl
        elseif c isa GeneralCircuits.CircuitCapacitor
            el = Branches.CapacitorBranch(
                c.node_a, c.node_b, c.capacitance_f,
                0.0, c.initial_voltage_v, 0.0,
            )
            push!(linear_elements, el)
            comp_elements[idx] = el
            comp_kinds[idx] = :capacitor
            nom_v = max(nom_v, abs(c.initial_voltage_v))
        elseif c isa GeneralCircuits.CircuitSeriesRLC
            el = Branches.SeriesRLCBranch(
                c.node_a, c.node_b, c.resistance_ohm, c.inductance_h, c.capacitance_f,
                c.initial_current_a, 0.0, c.initial_capacitor_voltage_v,
                c.resistance_ohm * c.initial_current_a + c.initial_capacitor_voltage_v,
                c.initial_current_a,
            )
            push!(linear_elements, el)
            comp_elements[idx] = el
            comp_kinds[idx] = :series_rlc
            nom_v = max(nom_v, abs(c.initial_capacitor_voltage_v))
        elseif c isa GeneralCircuits.CircuitMutualInductor
            a_vec = [p[1] for p in c.ports]
            b_vec = [p[2] for p in c.ports]
            el = Branches.CoupledSeriesRLBranch(a_vec, b_vec, c.resistance_matrix_ohm, c.inductance_matrix_h)
            copyto!(el.previous_current, c.initial_currents_a)
            copyto!(el.last_current, c.initial_currents_a)
            el.previous_voltage .= c.resistance_matrix_ohm * c.initial_currents_a
            push!(linear_elements, el)
            comp_elements[idx] = el
            comp_kinds[idx] = :mutual_inductor
        elseif c isa GeneralCircuits.CircuitIdealTransformer
            nodes_vec = Int[]
            coeffs_vec = Float64[]
            for (nd, cf) in (
                (c.primary_pos, 1.0),
                (c.primary_neg, -1.0),
                (c.secondary_pos, -c.turns_ratio),
                (c.secondary_neg, c.turns_ratio),
            )
                if nd > 0
                    pos_existing = findfirst(==(nd), nodes_vec)
                    if pos_existing === nothing
                        push!(nodes_vec, nd)
                        push!(coeffs_vec, cf)
                    else
                        coeffs_vec[pos_existing] += cf
                    end
                end
            end
            ic = NonlinearNetwork.IdealVoltageConstraint(
                Tuple(nodes_vec),
                Tuple(coeffs_vec),
                0.0,
            )
            push!(ideal_constraints, ic)
            ideal_constraint_map[idx] = length(ideal_constraints)
            comp_elements[idx] = ic
            comp_kinds[idx] = :ideal_transformer
        elseif c isa GeneralCircuits.CircuitVoltageSource
            nom_v = max(nom_v, abs(c.dc_offset_v) + abs(c.amplitude_v))
            if c.series_resistance_ohm == 0.0
                if c.node_pos > 0 && c.node_neg > 0
                    ic = NonlinearNetwork.IdealVoltageConstraint((c.node_pos, c.node_neg), (1.0, -1.0), c.dc_offset_v)
                elseif c.node_pos > 0
                    ic = NonlinearNetwork.IdealVoltageConstraint((c.node_pos,), (1.0,), c.dc_offset_v)
                else
                    ic = NonlinearNetwork.IdealVoltageConstraint((c.node_neg,), (-1.0,), c.dc_offset_v)
                end
                push!(ideal_constraints, ic)
                ideal_constraint_map[idx] = length(ideal_constraints)
                comp_elements[idx] = ic
                comp_kinds[idx] = :ideal_voltage_source
            else
                ign = ignore_disturbances
                el = Branches.TwoTerminalTheveninSource(
                    c.node_pos,
                    c.node_neg,
                    inv(c.series_resistance_ohm),
                    time_s -> GeneralCircuits.evaluate_circuit_voltage_source(
                        c, time_s, t0; ignore_disturbances=ign,
                    ),
                )
                push!(linear_elements, el)
                comp_elements[idx] = el
                comp_kinds[idx] = :thevenin_voltage_source
            end
        elseif c isa GeneralCircuits.CircuitCurrentSource
            ign = ignore_disturbances
            injs = Any[]
            if c.node_to > 0
                inj_to = Branches.CurrentInjection(
                    c.node_to,
                    time_s -> GeneralCircuits.evaluate_circuit_current_source(c, time_s, t0; ignore_disturbances=ign),
                )
                push!(linear_elements, inj_to)
                push!(injs, inj_to)
            end
            if c.node_from > 0
                inj_from = Branches.CurrentInjection(
                    c.node_from,
                    time_s -> -GeneralCircuits.evaluate_circuit_current_source(c, time_s, t0; ignore_disturbances=ign),
                )
                push!(linear_elements, inj_from)
                push!(injs, inj_from)
            end
            comp_elements[idx] = Tuple(injs)
            comp_kinds[idx] = :current_source
        elseif c isa GeneralCircuits.CircuitNonlinearResistor
            dev = if c.saturation_current_a > 0.0
                NonlinearNetwork.ExponentialCurrentBranch(
                    c.node_a, c.node_b;
                    saturation_current_a=c.saturation_current_a,
                    voltage_scale_v=c.thermal_voltage_v,
                    parallel_conductance_s=c.linear_conductance_s,
                )
            else
                NonlinearNetwork.CubicCurrentBranch(
                    c.node_a, c.node_b;
                    linear_conductance_s=c.linear_conductance_s,
                    cubic_coefficient_a_per_v3=c.cubic_coefficient_a_per_v3,
                )
            end
            push!(nonlinear_devices, dev)
            comp_elements[idx] = dev
            comp_kinds[idx] = :nonlinear_resistor
        elseif c isa GeneralCircuits.CircuitSemiconductorValve
            valve = _build_circuit_semiconductor_valve(c)
            push!(nonlinear_devices, valve)
            push!(valve_list, valve)
            valve_lookup[c.name] = length(valve_list)
            comp_elements[idx] = valve
            comp_kinds[idx] = :semiconductor_valve
        else
            throw(ArgumentError("unsupported circuit component $(typeof(c))"))
        end
    end

    bridge_leg_lookup = Dict{Symbol,Tuple{Int,Int}}()
    for leg in circuit.bridge_legs
        bridge_leg_lookup[leg.name] = (valve_lookup[leg.upper_valve.name], valve_lookup[leg.lower_valve.name])
    end

    linear_network = Nodal.NodalSystem(circuit.node_count, linear_elements)
    # Seed initial capacitor & voltage source potentials consistently
    for c in circuit.components
        if c isa GeneralCircuits.CircuitCapacitor
            if c.node_b == 0 && c.node_a > 0
                linear_network.v[c.node_a] = c.initial_voltage_v
            elseif c.node_a == 0 && c.node_b > 0
                linear_network.v[c.node_b] = -c.initial_voltage_v
            end
        elseif c isa GeneralCircuits.CircuitVoltageSource
            v0 = GeneralCircuits.evaluate_circuit_voltage_source(c, t0, t0; ignore_disturbances=ignore_disturbances)
            if c.node_neg == 0 && c.node_pos > 0
                linear_network.v[c.node_pos] = v0
            elseif c.node_pos == 0 && c.node_neg > 0
                linear_network.v[c.node_neg] = -v0
            end
        end
    end
    for valve in valve_list
        v_ab = Branches.branch_voltage(linear_network.v, valve.a, valve.b)
        if valve.snubber !== nothing
            valve.snubber.capacitor_voltage_v = v_ab
            valve.snubber.last_branch_voltage_v = v_ab
        end
        if valve.extended_fidelity !== nothing && valve.extended_fidelity.junction_charge !== nothing
            Nonlinear.initialize_power_semiconductor_junction_state!(valve, v_ab)
        elseif valve.extended_fidelity !== nothing
            valve.extended_fidelity.previous_terminal_voltage_v = v_ab
        end
    end

    nom_i = max(nom_v / max(nom_r, 1.0), 1.0)
    nl_opts = NonlinearNetwork.NonlinearSolveOptions(
        maximum_iterations=50,
        current_absolute_tolerance_a=1.0e-10,
        current_relative_tolerance=1.8e-10,
        voltage_absolute_tolerance_v=1.0e-10,
        voltage_relative_tolerance=1.8e-10,
        scaled_step_tolerance=1.0e-13,
        maximum_condition_estimate=2.0e13,
    )
    network = NonlinearNodalSystem(
        linear_network,
        Tuple(nonlinear_devices);
        ideal_constraints=Tuple(ideal_constraints),
        scales=NonlinearNetwork.NonlinearNetworkScales(
            circuit.node_count,
            length(ideal_constraints);
            nominal_voltage_v=max(nom_v, 10.0),
            nominal_current_a=nom_i,
        ),
        options=nl_opts,
    )

    ctrl_states = CircuitControlBlockState[_instantiate_control_block_state(blk) for blk in circuit.controls]
    signal_bus = Dict{Symbol,Float64}()
    sig_names = Symbol[]
    for pr in circuit.probes
        signal_bus[pr.output_signal] = 0.0
        push!(sig_names, pr.output_signal)
    end
    for blk in circuit.controls
        if blk isa Union{
            GeneralCircuits.ConstantSignalBlock,
            GeneralCircuits.ReferenceSignalBlock,
            GeneralCircuits.SummingJunctionBlock,
            GeneralCircuits.FirstOrderFilterBlock,
            GeneralCircuits.PIControllerBlock,
        }
            signal_bus[blk.output_signal] = 0.0
            blk.output_signal in sig_names || push!(sig_names, blk.output_signal)
        elseif blk isa GeneralCircuits.SinglePhasePLLBlock
            for s in (blk.angle_signal, blk.frequency_signal, blk.sin_signal, blk.cos_signal)
                signal_bus[s] = 0.0
                s in sig_names || push!(sig_names, s)
            end
        elseif blk isa GeneralCircuits.CustomEquationControlBlock
            for s in blk.output_signals
                signal_bus[s] = 0.0
                s in sig_names || push!(sig_names, s)
            end
        end
    end

    rt = GeneralCircuitRuntime(
        study,
        network,
        comp_elements,
        comp_kinds,
        Tuple(valve_list),
        valve_lookup,
        bridge_leg_lookup,
        ideal_constraint_map,
        ctrl_states,
        signal_bus,
        sig_names,
        subtick_switching_enabled,
        ignore_disturbances,
        t0,
        0.0,
        0.0,
        0.0,
        0.0,
        0.0,
        0.0,
        0.0,
        0,
        false,
    )
    _refresh_circuit_probes!(rt, t0)
    _evaluate_circuit_controls!(rt, t0, 0.0; initialize_only=true)
    _apply_circuit_modulator_gates!(rt, t0, t0)
    rt.initial_stored_energy_j = _circuit_stored_energy_j(rt)
    rt.previous_source_power_w = _circuit_source_power_w(rt, t0)
    rt.previous_dissipated_power_w = _circuit_dissipated_power_w(rt)
    return rt
end

function _circuit_component_current_a(
    rt::GeneralCircuitRuntime,
    comp_index::Int,
    time_s::Float64=rt.time_s;
    port_index::Int=1,
)::Float64
    c = rt.study.circuit.components[comp_index]
    el = rt.component_elements[comp_index]
    kind = rt.component_kinds[comp_index]
    lin = nonlinear_linear_system(rt.network)
    if kind === :resistor
        return el.g * Branches.branch_voltage(lin.v, el.a, el.b)
    elseif kind in (:inductor, :series_rl, :capacitor, :series_rlc)
        return el.i_last
    elseif kind === :mutual_inductor
        return el.last_current[clamp(port_index, 1, length(el.last_current))]
    elseif kind === :ideal_transformer
        cidx = rt.ideal_constraint_map[comp_index]
        i_pri = rt.network.accepted_state.constraint_current_a[cidx]
        return port_index == 1 ? i_pri : -c.turns_ratio * i_pri
    elseif kind === :ideal_voltage_source
        cidx = rt.ideal_constraint_map[comp_index]
        # MNA constraint multiplier is current entering positive terminal; delivered current is -multiplier
        return -rt.network.accepted_state.constraint_current_a[cidx]
    elseif kind === :thevenin_voltage_source
        e_v = GeneralCircuits.evaluate_circuit_voltage_source(
            c, time_s, rt.study.start_time_s; ignore_disturbances=rt.ignore_disturbances,
        )
        v_ab = Branches.branch_voltage(lin.v, c.node_pos, c.node_neg)
        return (e_v - v_ab) / c.series_resistance_ohm
    elseif kind === :current_source
        return GeneralCircuits.evaluate_circuit_current_source(
            c, time_s, rt.study.start_time_s; ignore_disturbances=rt.ignore_disturbances,
        )
    elseif kind === :nonlinear_resistor
        v_ab = Branches.branch_voltage(lin.v, c.node_a, c.node_b)
        if c.saturation_current_a > 0.0
            return c.linear_conductance_s * v_ab + c.saturation_current_a * (exp(v_ab / c.thermal_voltage_v) - 1.0)
        else
            return c.linear_conductance_s * v_ab + c.cubic_coefficient_a_per_v3 * v_ab^3
        end
    elseif kind === :semiconductor_valve
        return el.last_current + el.last_snubber_current_a
    end
    return 0.0
end

function _refresh_circuit_probes!(rt::GeneralCircuitRuntime, time_s::Float64)
    lin = nonlinear_linear_system(rt.network)
    comps = rt.study.circuit.components
    for pr in rt.study.circuit.probes
        if pr isa GeneralCircuits.NodeVoltageProbe
            vp = pr.node_pos == 0 ? 0.0 : lin.v[pr.node_pos]
            vn = pr.node_neg == 0 ? 0.0 : lin.v[pr.node_neg]
            rt.signal_bus[pr.output_signal] = pr.scale * (vp - vn)
        elseif pr isa GeneralCircuits.BranchCurrentProbe
            cidx = findfirst(c -> c.name == pr.component_name, comps)
            if cidx !== nothing
                rt.signal_bus[pr.output_signal] =
                    pr.scale * _circuit_component_current_a(rt, cidx, time_s; port_index=pr.port_index)
            elseif haskey(rt.bridge_leg_lookup, pr.component_name)
                u_idx, l_idx = rt.bridge_leg_lookup[pr.component_name]
                uv = rt.valves[u_idx]
                lv = rt.valves[l_idx]
                # Pole output current leaving ac_pole_node = i_upper - i_lower
                rt.signal_bus[pr.output_signal] =
                    pr.scale * ((uv.last_current + uv.last_snubber_current_a) - (lv.last_current + lv.last_snubber_current_a))
            end
        end
    end
    return nothing
end

function _evaluate_circuit_controls!(
    rt::GeneralCircuitRuntime,
    time_s::Float64,
    dt_s::Float64;
    initialize_only::Bool=false,
    step_index::Int=0,
)
    t0 = rt.study.start_time_s
    for (bidx, blk) in enumerate(rt.study.circuit.controls)
        st = rt.control_states[bidx]
        if blk isa GeneralCircuits.ConstantSignalBlock
            st.held_outputs[1] = blk.value
            rt.signal_bus[blk.output_signal] = blk.value
        elseif blk isa GeneralCircuits.ReferenceSignalBlock
            val = GeneralCircuits.evaluate_circuit_reference_signal(
                blk, time_s, t0; ignore_disturbances=rt.ignore_disturbances,
            )
            st.held_outputs[1] = val
            rt.signal_bus[blk.output_signal] = val
        elseif blk isa GeneralCircuits.SummingJunctionBlock
            acc = blk.bias
            for (ksig, gain) in blk.inputs
                acc += gain * get(rt.signal_bus, ksig, 0.0)
            end
            st.held_outputs[1] = acc
            rt.signal_bus[blk.output_signal] = acc
        elseif blk isa GeneralCircuits.FirstOrderFilterBlock
            u = get(rt.signal_bus, blk.input_signal, 0.0)
            if initialize_only
                rt.signal_bus[blk.output_signal] = st.continuous_state[1]
            elseif blk.sample_period_s > 0.0
                sample_ticks = max(1, round(Int, blk.sample_period_s / rt.study.timestep_s))
                if step_index >= st.next_sample_tick
                    alpha = exp(-blk.sample_period_s / blk.time_constant_s)
                    y_new = alpha * st.continuous_state[1] + (1.0 - alpha) * blk.gain * u
                    st.continuous_state[1] = y_new
                    st.held_outputs[1] = y_new
                    st.next_sample_tick += sample_ticks
                end
                rt.signal_bus[blk.output_signal] = st.held_outputs[1]
            elseif dt_s > 0.0
                alpha = exp(-dt_s / blk.time_constant_s)
                y_new = alpha * st.continuous_state[1] + (1.0 - alpha) * blk.gain * u
                st.continuous_state[1] = y_new
                st.held_outputs[1] = y_new
                rt.signal_bus[blk.output_signal] = y_new
            end
        elseif blk isa GeneralCircuits.PIControllerBlock
            ref = get(rt.signal_bus, blk.reference_signal, 0.0)
            meas = get(rt.signal_bus, blk.measurement_signal, 0.0)
            ff = blk.feedforward_signal === nothing ? 0.0 :
                blk.feedforward_gain * get(rt.signal_bus, blk.feedforward_signal, 0.0)
            err = ref - meas
            if initialize_only
                y0 = clamp(blk.kp * err + st.continuous_state[1] + ff, blk.lower_limit, blk.upper_limit)
                st.held_outputs[1] = y0
                rt.signal_bus[blk.output_signal] = y0
            elseif blk.sample_period_s > 0.0
                sample_ticks = max(1, round(Int, blk.sample_period_s / rt.study.timestep_s))
                if step_index >= st.next_sample_tick
                    cand_int = st.continuous_state[1] + blk.ki * blk.sample_period_s * err
                    raw_out = blk.kp * err + cand_int + ff
                    clamped_out = clamp(raw_out, blk.lower_limit, blk.upper_limit)
                    if (raw_out == clamped_out) ||
                       (raw_out > blk.upper_limit && err < 0.0) ||
                       (raw_out < blk.lower_limit && err > 0.0)
                        st.continuous_state[1] = clamp(cand_int, blk.lower_limit - ff, blk.upper_limit - ff)
                    end
                    st.held_outputs[1] = clamped_out
                    st.next_sample_tick += sample_ticks
                end
                rt.signal_bus[blk.output_signal] = st.held_outputs[1]
            elseif dt_s > 0.0
                cand_int = st.continuous_state[1] + blk.ki * dt_s * err
                raw_out = blk.kp * err + cand_int + ff
                clamped_out = clamp(raw_out, blk.lower_limit, blk.upper_limit)
                if (raw_out == clamped_out) ||
                   (raw_out > blk.upper_limit && err < 0.0) ||
                   (raw_out < blk.lower_limit && err > 0.0)
                    st.continuous_state[1] = clamp(cand_int, blk.lower_limit - ff, blk.upper_limit - ff)
                end
                st.held_outputs[1] = clamped_out
                rt.signal_bus[blk.output_signal] = clamped_out
            end
        elseif blk isa GeneralCircuits.SinglePhasePLLBlock
            v_in = get(rt.signal_bus, blk.voltage_signal, 0.0)
            w_nom = 2.0 * pi * blk.nominal_frequency_hz
            eff_dt = blk.sample_period_s > 0.0 ? blk.sample_period_s : dt_s
            do_update = !initialize_only && (
                blk.sample_period_s == 0.0 ? (dt_s > 0.0) :
                (step_index >= st.next_sample_tick)
            )
            if do_update
                theta, w_int, v_alpha, qv_beta = st.continuous_state
                w_est = clamp(w_nom + w_int, 0.5 * w_nom, 1.5 * w_nom)
                err_sogi = v_in - v_alpha
                dv_alpha = w_est * (blk.sogi_gain * err_sogi - qv_beta)
                dqv_beta = w_est * v_alpha
                v_alpha_n = v_alpha + eff_dt * dv_alpha
                qv_beta_n = qv_beta + eff_dt * dqv_beta
                mag = max(hypot(v_alpha_n, qv_beta_n), 1.0)
                # Synchronous q-axis phase error (locks theta to sin(theta) aligned with v_in = V*sin(wt+phi))
                v_q = (-cos(theta) * v_alpha_n + sin(theta) * qv_beta_n) / mag
                # Note: for v_in = V sin(psi), SOGI steady-state is v_alpha = V sin(psi), qv_beta = -V cos(psi),
                # so cos(theta)*v_alpha + sin(theta)*qv_beta = V sin(psi - theta)!
                phase_err = (cos(theta) * v_alpha_n + sin(theta) * qv_beta_n) / mag
                w_int_n = clamp(w_int + blk.ki * eff_dt * phase_err, -0.4 * w_nom, 0.4 * w_nom)
                w_total = w_nom + w_int_n + blk.kp * phase_err
                theta_n = mod(theta + eff_dt * w_total, 2.0 * pi)
                st.continuous_state[1] = theta_n
                st.continuous_state[2] = w_int_n
                st.continuous_state[3] = v_alpha_n
                st.continuous_state[4] = qv_beta_n
                st.held_outputs[1] = theta_n
                st.held_outputs[2] = w_total / (2.0 * pi)
                st.held_outputs[3] = sin(theta_n)
                st.held_outputs[4] = cos(theta_n)
                if blk.sample_period_s > 0.0
                    st.next_sample_tick += max(1, round(Int, blk.sample_period_s / rt.study.timestep_s))
                end
            elseif initialize_only
                theta, w_int, _, _ = st.continuous_state
                st.held_outputs[1] = theta
                st.held_outputs[2] = (w_nom + w_int) / (2.0 * pi)
                st.held_outputs[3] = sin(theta)
                st.held_outputs[4] = cos(theta)
            end
            rt.signal_bus[blk.angle_signal] = st.held_outputs[1]
            rt.signal_bus[blk.frequency_signal] = st.held_outputs[2]
            rt.signal_bus[blk.sin_signal] = st.held_outputs[3]
            rt.signal_bus[blk.cos_signal] = st.held_outputs[4]
        elseif blk isa GeneralCircuits.CarrierPWMModulatorBlock
            if initialize_only || blk.sample_period_s == 0.0 || step_index >= st.next_sample_tick
                m = get(rt.signal_bus, blk.modulation_signal, 0.0)
                duty = clamp((m - blk.modulation_min) / (blk.modulation_max - blk.modulation_min), 0.0, 1.0)
                st.held_outputs[1] = duty
                if !initialize_only && blk.sample_period_s > 0.0
                    st.next_sample_tick += max(1, round(Int, blk.sample_period_s / rt.study.timestep_s))
                end
            end
        elseif blk isa GeneralCircuits.ThyristorPhaseTriggerBlock
            alpha = blk.firing_angle_signal === nothing ? blk.firing_angle_rad :
                get(rt.signal_bus, blk.firing_angle_signal, blk.firing_angle_rad)
            st.held_outputs[1] = clamp(alpha, 0.0, pi - 1.0e-3)
        elseif blk isa GeneralCircuits.HysteresisComparatorBlock
            u = get(rt.signal_bus, blk.input_signal, 0.0)
            if u >= blk.upper_threshold
                st.hysteresis_on = !blk.invert
            elseif u <= blk.lower_threshold
                st.hysteresis_on = blk.invert
            end
            st.held_outputs[1] = st.hysteresis_on ? 1.0 : 0.0
        elseif blk isa GeneralCircuits.CustomEquationControlBlock
            u_vec = Float64[get(rt.signal_bus, s, 0.0) for s in blk.input_signals]
            eff_dt = blk.sample_period_s > 0.0 ? blk.sample_period_s : dt_s
            do_update = initialize_only || (
                blk.sample_period_s == 0.0 ? (dt_s > 0.0) :
                (step_index >= st.next_sample_tick)
            )
            if do_update
                next_x, y_out = blk.update_fn(st.continuous_state, u_vec, time_s, initialize_only ? 0.0 : eff_dt)
                if !initialize_only && !isempty(st.continuous_state)
                    copyto!(st.continuous_state, next_x)
                    for cidx in blk.circular_state_indices
                        st.continuous_state[cidx] = mod(st.continuous_state[cidx], 2.0 * pi)
                    end
                end
                copyto!(st.held_outputs, y_out)
                if !initialize_only && blk.sample_period_s > 0.0
                    st.next_sample_tick += max(1, round(Int, blk.sample_period_s / rt.study.timestep_s))
                end
            end
            for (oi, osig) in enumerate(blk.output_signals)
                rt.signal_bus[osig] = st.held_outputs[oi]
            end
        end
    end
    return nothing
end

function _pwm_triangle_carrier_high(duty::Float64, fc::Float64, phase_rad::Float64, time_s::Float64)::Bool
    duty >= 1.0 - 1.0e-12 && return true
    duty <= 1.0e-12 && return false
    tc = inv(fc)
    t_shift = time_s + (phase_rad / (2.0 * pi)) * tc
    u = mod(t_shift, tc) / tc  # u in [0, 1)
    # Center-aligned symmetric pulse: ON for u in [0, duty/2) U (1 - duty/2, 1)
    half_d = 0.5 * duty
    return (u < half_d) || (u > 1.0 - half_d)
end

function _collect_subtick_switching_times!(
    edges::Vector{Float64},
    rt::GeneralCircuitRuntime,
    t_start::Float64,
    t_end::Float64,
)
    empty!(edges)
    rt.subtick_switching_enabled || return edges
    eps_t = max(5.0e-9, 1.0e-3 * (t_end - t_start))
    for (bidx, blk) in enumerate(rt.study.circuit.controls)
        st = rt.control_states[bidx]
        if blk isa GeneralCircuits.CarrierPWMModulatorBlock && !blk.hardware_fixed_grid
            duty = st.held_outputs[1]
            (duty <= 1.0e-9 || duty >= 1.0 - 1.0e-9) && continue
            tc = inv(blk.carrier_frequency_hz)
            offset_s = -(blk.carrier_phase_rad / (2.0 * pi)) * tc
            k_min = floor(Int, (t_start - offset_s) / tc) - 1
            k_max = ceil(Int, (t_end - offset_s) / tc) + 1
            half_d = 0.5 * duty * tc
            for k in k_min:k_max
                t_base = offset_s + k * tc
                for t_cand in (t_base + half_d, t_base + tc - half_d)
                    if t_start + eps_t < t_cand < t_end - eps_t
                        push!(edges, t_cand)
                    end
                end
            end
        elseif blk isa GeneralCircuits.ThyristorPhaseTriggerBlock
            alpha = st.held_outputs[1]
            tc = inv(blk.frequency_hz)
            pol_shift = blk.half_cycle_polarity == 1 ? 0.0 : pi
            phi_on = alpha + pol_shift - blk.sync_phase_rad
            phi_off = phi_on + blk.pulse_width_rad
            k_min = floor(Int, (2.0 * pi * blk.frequency_hz * t_start - phi_off) / (2.0 * pi)) - 1
            k_max = ceil(Int, (2.0 * pi * blk.frequency_hz * t_end - phi_on) / (2.0 * pi)) + 1
            for k in k_min:k_max
                t_on = (phi_on + 2.0 * pi * k) / (2.0 * pi * blk.frequency_hz)
                t_off = (phi_off + 2.0 * pi * k) / (2.0 * pi * blk.frequency_hz)
                (t_start + eps_t < t_on < t_end - eps_t) && push!(edges, t_on)
                (t_start + eps_t < t_off < t_end - eps_t) && push!(edges, t_off)
            end
        end
    end
    isempty(edges) && return edges
    sort!(edges)
    w = 1
    for r in 2:length(edges)
        if edges[r] - edges[w] > eps_t
            w += 1
            edges[w] = edges[r]
        end
    end
    resize!(edges, w)
    return edges
end

function _set_target_valve_gate!(
    rt::GeneralCircuitRuntime,
    target_name::Symbol,
    command_on::Bool,
    time_s::Float64,
)::Bool
    changed = false
    if haskey(rt.bridge_leg_lookup, target_name)
        u_idx, l_idx = rt.bridge_leg_lookup[target_name]
        uv = rt.valves[u_idx]
        lv = rt.valves[l_idx]
        prev_u = uv.gate_driver.commanded_on
        prev_l = lv.gate_driver.commanded_on
        # Turn OFF outgoing switch before turning ON incoming switch to respect dead-time interlock
        if command_on
            prev_l && Nonlinear.request_power_semiconductor_gate!(lv, false, time_s)
            !prev_u && Nonlinear.request_power_semiconductor_gate!(uv, true, time_s)
        else
            prev_u && Nonlinear.request_power_semiconductor_gate!(uv, false, time_s)
            !prev_l && Nonlinear.request_power_semiconductor_gate!(lv, true, time_s)
        end
        changed = (uv.gate_driver.applied_on != prev_u) || (lv.gate_driver.applied_on != prev_l) ||
                  (uv.gate_driver.commanded_on != prev_u) || (lv.gate_driver.commanded_on != prev_l)
    elseif haskey(rt.valve_lookup, target_name)
        v = rt.valves[rt.valve_lookup[target_name]]
        v.gate_driver === nothing && return false
        prev = v.gate_driver.commanded_on
        if prev != command_on
            Nonlinear.request_power_semiconductor_gate!(v, command_on, time_s)
            changed = true
        end
    end
    return changed
end

function _synchronize_circuit_valve_conduction!(
    rt::GeneralCircuitRuntime,
    time_s::Float64,
)::Bool
    lin = nonlinear_linear_system(rt.network)
    changed = false
    leg_member = falses(length(rt.valves))
    for (_, (u_idx, l_idx)) in rt.bridge_leg_lookup
        leg_member[u_idx] = true
        leg_member[l_idx] = true
        uv = rt.valves[u_idx]
        lv = rt.valves[l_idx]
        v_u = Branches.branch_voltage(lin.v, uv.a, uv.b)
        v_l = Branches.branch_voltage(lin.v, lv.a, lv.b)
        uv.last_voltage = v_u
        lv.last_voltage = v_l
        # Net channel current leaving the AC pole node into the external inductive load
        i_pole_out = uv.last_current - lv.last_current
        tol_i = max(uv.holding_current, lv.holding_current, 1.0e-3)
        prev_u_closed = uv.closed
        prev_l_closed = lv.closed
        u_fwd = v_u >= Nonlinear.power_semiconductor_forward_turn_on_voltage(uv)
        l_fwd = v_l >= Nonlinear.power_semiconductor_forward_turn_on_voltage(lv)
        if !prev_u_closed && uv.gate_driver !== nothing && uv.gate_driver.applied_on &&
           !uv.reverse_diode_conducting && u_fwd && (i_pole_out >= -tol_i)
            Nonlinear.apply_power_semiconductor_forward_turn_on!(uv, time_s)
        end
        if !prev_l_closed && lv.gate_driver !== nothing && lv.gate_driver.applied_on &&
           !lv.reverse_diode_conducting && l_fwd && (i_pole_out <= tol_i)
            Nonlinear.apply_power_semiconductor_forward_turn_on!(lv, time_s)
        end
        changed |= (prev_u_closed != uv.closed) || (prev_l_closed != lv.closed)
    end
    for (vidx, valve) in enumerate(rt.valves)
        leg_member[vidx] && continue
        v_ab = Branches.branch_voltage(lin.v, valve.a, valve.b)
        valve.last_voltage = v_ab
        valve.gate_driver === nothing && continue
        prev_closed = valve.closed
        fwd_biased = v_ab >= Nonlinear.power_semiconductor_forward_turn_on_voltage(valve)
        if !prev_closed && valve.gate_driver.applied_on && !valve.reverse_diode_conducting && fwd_biased
            Nonlinear.apply_power_semiconductor_forward_turn_on!(valve, time_s)
        end
        changed |= (prev_closed != valve.closed)
    end
    return changed
end

function _apply_circuit_modulator_gates!(
    rt::GeneralCircuitRuntime,
    eval_time_s::Float64,
    cmd_time_s::Float64,
)::Bool
    any_changed = false
    lin = nonlinear_linear_system(rt.network)
    for valve in rt.valves
        valve.last_voltage = Branches.branch_voltage(lin.v, valve.a, valve.b)
    end
    for (bidx, blk) in enumerate(rt.study.circuit.controls)
        st = rt.control_states[bidx]
        if blk isa GeneralCircuits.CarrierPWMModulatorBlock
            duty = st.held_outputs[1]
            on_hi = _pwm_triangle_carrier_high(duty, blk.carrier_frequency_hz, blk.carrier_phase_rad, eval_time_s)
            any_changed |= _set_target_valve_gate!(rt, blk.target_name, on_hi, cmd_time_s)
            if blk.complementary_target_name !== nothing
                any_changed |= _set_target_valve_gate!(rt, blk.complementary_target_name, !on_hi, cmd_time_s)
            end
        elseif blk isa GeneralCircuits.ThyristorPhaseTriggerBlock
            alpha = st.held_outputs[1]
            pol_shift = blk.half_cycle_polarity == 1 ? 0.0 : pi
            theta = mod(2.0 * pi * blk.frequency_hz * eval_time_s + blk.sync_phase_rad - pol_shift, 2.0 * pi)
            gate_on = (alpha <= theta <= alpha + blk.pulse_width_rad)
            any_changed |= _set_target_valve_gate!(rt, blk.target_valve_name, gate_on, cmd_time_s)
        elseif blk isa GeneralCircuits.HysteresisComparatorBlock
            any_changed |= _set_target_valve_gate!(rt, blk.target_switch_name, st.hysteresis_on, cmd_time_s)
        end
    end
    any_changed |= _synchronize_circuit_valve_conduction!(rt, cmd_time_s)
    return any_changed
end

function _circuit_stored_energy_j(rt::GeneralCircuitRuntime)::Float64
    lin = nonlinear_linear_system(rt.network)
    e_total = 0.0
    for (idx, c) in enumerate(rt.study.circuit.components)
        el = rt.component_elements[idx]
        kind = rt.component_kinds[idx]
        if kind === :capacitor
            vc = Branches.branch_voltage(lin.v, el.a, el.b)
            e_total += 0.5 * el.c * vc^2
        elseif kind in (:inductor, :series_rl)
            e_total += 0.5 * el.l * el.i_last^2
        elseif kind === :series_rlc
            e_total += 0.5 * el.l * el.i_last^2 + 0.5 * el.c * el.capacitor_voltage_prev^2
        elseif kind === :mutual_inductor
            i_vec = el.last_current
            e_total += 0.5 * dot(i_vec, el.inductance_matrix * i_vec)
        elseif kind === :semiconductor_valve
            if el.snubber !== nothing
                e_total += 0.5 * el.snubber.capacitance_f * el.snubber.capacitor_voltage_v^2
            end
        end
    end
    return e_total
end

function _circuit_source_power_w(rt::GeneralCircuitRuntime, time_s::Float64)::Float64
    lin = nonlinear_linear_system(rt.network)
    p_src = 0.0
    for (idx, c) in enumerate(rt.study.circuit.components)
        kind = rt.component_kinds[idx]
        if kind === :thevenin_voltage_source
            # Delivered terminal power into node_pos - node_neg OR ideal internal EMF power (counted consistently with R_s loss):
            e_v = GeneralCircuits.evaluate_circuit_voltage_source(
                c, time_s, rt.study.start_time_s; ignore_disturbances=rt.ignore_disturbances,
            )
            i_deliv = _circuit_component_current_a(rt, idx, time_s)
            p_src += e_v * i_deliv
        elseif kind === :ideal_voltage_source
            i_deliv = _circuit_component_current_a(rt, idx, time_s)
            p_src += c.dc_offset_v * i_deliv
        elseif kind === :current_source
            i_deliv = _circuit_component_current_a(rt, idx, time_s)
            v_to_from = Branches.branch_voltage(lin.v, c.node_to, c.node_from)
            p_src += v_to_from * i_deliv
        end
    end
    return p_src
end

function _circuit_dissipated_power_w(rt::GeneralCircuitRuntime, time_s::Float64=rt.time_s)::Float64
    lin = nonlinear_linear_system(rt.network)
    p_diss = 0.0
    for (idx, c) in enumerate(rt.study.circuit.components)
        el = rt.component_elements[idx]
        kind = rt.component_kinds[idx]
        if kind === :resistor
            v_ab = Branches.branch_voltage(lin.v, el.a, el.b)
            p_diss += el.g * v_ab^2
        elseif kind in (:inductor, :series_rl, :series_rlc)
            p_diss += el.r * el.i_last^2
        elseif kind === :mutual_inductor
            i_vec = el.last_current
            p_diss += dot(i_vec, el.resistance_matrix * i_vec)
        elseif kind === :thevenin_voltage_source
            i_deliv = _circuit_component_current_a(rt, idx, time_s)
            p_diss += c.series_resistance_ohm * i_deliv^2
        elseif kind === :nonlinear_resistor
            v_ab = Branches.branch_voltage(lin.v, c.node_a, c.node_b)
            i_nl = _circuit_component_current_a(rt, idx, time_s)
            p_diss += v_ab * i_nl
        elseif kind === :semiconductor_valve
            p_diss += el.last_semiconductor_loss_w +
                (el.snubber === nothing ? 0.0 : el.snubber.last_resistor_loss_w)
        end
    end
    return p_diss
end

function _record_general_circuit_sample!(
    rec::GeneralCircuitRecorder,
    rt::GeneralCircuitRuntime,
    index::Int,
)
    lin = nonlinear_linear_system(rt.network)
    t = rt.time_s
    rec.time_s[index] = t
    rec.node_voltage_v[:, index] .= lin.v
    for cidx in eachindex(rt.study.circuit.components)
        rec.component_current_a[cidx, index] = _circuit_component_current_a(rt, cidx, t)
    end
    for (sidx, sname) in enumerate(rt.signal_names)
        rec.signal_values[sidx, index] = get(rt.signal_bus, sname, 0.0)
    end
    for (vidx, valve) in enumerate(rt.valves)
        rec.switch_conducting[vidx, index] = valve.closed || valve.reverse_diode_conducting
    end
    e_stored = _circuit_stored_energy_j(rt)
    p_src = _circuit_source_power_w(rt, t)
    p_diss = _circuit_dissipated_power_w(rt, t)
    rec.stored_energy_j[index] = e_stored
    rec.source_power_w[index] = p_src
    rec.dissipated_power_w[index] = p_diss
    rec.kcl_residual_a[index] = rt.last_kcl_residual_a
    rec.energy_balance_residual_j[index] =
        rt.source_energy_j - rt.dissipated_energy_j - (e_stored - rt.initial_stored_energy_j)
    rec.write_index = index
    return rec
end

function _make_general_circuit_recorder(rt::GeneralCircuitRuntime, sample_count::Int)
    circuit = rt.study.circuit
    comp_names = Symbol[c.name for c in circuit.components]
    sw_names = Symbol[c.name for c in circuit.components if c isa GeneralCircuits.CircuitSemiconductorValve]
    return GeneralCircuitRecorder(
        zeros(Float64, sample_count),
        zeros(Float64, circuit.node_count, sample_count),
        comp_names,
        zeros(Float64, length(comp_names), sample_count),
        copy(rt.signal_names),
        zeros(Float64, length(rt.signal_names), sample_count),
        sw_names,
        falses(length(sw_names), sample_count),
        zeros(Float64, sample_count),
        zeros(Float64, sample_count),
        zeros(Float64, sample_count),
        zeros(Float64, sample_count),
        zeros(Float64, sample_count),
        0,
    )
end

function prepare_general_circuit(
    study::GeneralCircuits.CircuitStudy;
    subtick_switching_enabled::Bool=true,
    ignore_disturbances::Bool=false,
)
    !isempty(study.analysis.connectivity.floating_nodes) && throw(ArgumentError(
        "circuit $(study.circuit.name) contains floating ungrounded nodes $(study.analysis.connectivity.floating_nodes); connect a ground reference path to node 0",
    ))
    study.analysis.connectivity.voltage_capacitor_loop_hazard && throw(ArgumentError(
        "circuit $(study.circuit.name) contains a degenerate ideal-voltage-source / pure-capacitor loop (DAE index > 1 hazard)",
    ))
    rt = _seed_general_circuit_runtime(
        study;
        subtick_switching_enabled=subtick_switching_enabled,
        ignore_disturbances=ignore_disturbances,
    )
    if subtick_switching_enabled && !isempty(rt.valves) &&
       !_nonlinear_step_supports_event_localized_trapezoidal(rt.network)
        return _event_localized_trapezoidal_unavailable(
            :prepare_circuit_study,
            :general_circuit_simulation,
        )
    end
    # Solve consistent initial algebraic nodal state at t = start_time_s
    alg_res = solve_nonlinear_algebraic_state!(rt.network, study.start_time_s, study.timestep_s)
    if alg_res.accepted
        rt.last_kcl_residual_a = alg_res.diagnostics.maximum_kcl_residual_a
    end
    _refresh_circuit_probes!(rt, study.start_time_s)
    _evaluate_circuit_controls!(rt, study.start_time_s, 0.0; initialize_only=true)
    rt.initial_stored_energy_j = _circuit_stored_energy_j(rt)
    rt.previous_source_power_w = _circuit_source_power_w(rt, study.start_time_s)
    rt.previous_dissipated_power_w = _circuit_dissipated_power_w(rt, study.start_time_s)

    sample_count = max(2, round(Int, (study.stop_time_s - study.start_time_s) / study.timestep_s) + 1)
    rec = _make_general_circuit_recorder(rt, sample_count)
    integ = GeneralCircuitIntegrator(
        rt,
        TimestepTransaction(rt),
        rec,
        0,
        false,
        false,
        nothing,
        nothing,
    )
    _record_general_circuit_sample!(integ.recorder, rt, 1)
    return integ
end

"""Solve exact DC equilibrium (dx/dt = 0: inductors as DC R/short constraints, capacitors as open-circuit potentials) for SteadyStateInitialization."""
function _solve_general_circuit_dc_steady_state!(
    integ::GeneralCircuitIntegrator,
    policy::StudyCore.ModelInitializationPolicy,
)
    rt = integ.runtime
    study = rt.study
    circuit = study.circuit
    t0 = study.start_time_s

    dc_linear_elements = Any[]
    dc_nonlinear_devices = Any[]
    dc_ideal_constraints = NonlinearNetwork.IdealVoltageConstraint[]
    inductor_zero_r_constraint_idx = Dict{Int,Int}()

    for (idx, c) in enumerate(circuit.components)
        if c isa GeneralCircuits.CircuitResistor
            push!(dc_linear_elements, Branches.ConductanceBranch(c.node_a, c.node_b, inv(c.resistance_ohm)))
        elseif c isa GeneralCircuits.CircuitInductor
            if c.series_resistance_ohm > 0.0
                push!(dc_linear_elements, Branches.ConductanceBranch(c.node_a, c.node_b, inv(c.series_resistance_ohm)))
            else
                nodes_t = (c.node_a > 0 && c.node_b > 0) ? (c.node_a, c.node_b) :
                          (c.node_a > 0 ? (c.node_a,) : (c.node_b,))
                coeffs_t = (c.node_a > 0 && c.node_b > 0) ? (1.0, -1.0) :
                           (c.node_a > 0 ? (1.0,) : (-1.0,))
                push!(dc_ideal_constraints, NonlinearNetwork.IdealVoltageConstraint(nodes_t, coeffs_t, 0.0))
                inductor_zero_r_constraint_idx[idx] = length(dc_ideal_constraints)
            end
        elseif c isa GeneralCircuits.CircuitSeriesRL
            if c.resistance_ohm > 0.0
                push!(dc_linear_elements, Branches.ConductanceBranch(c.node_a, c.node_b, inv(c.resistance_ohm)))
            else
                nodes_t = (c.node_a > 0 && c.node_b > 0) ? (c.node_a, c.node_b) :
                          (c.node_a > 0 ? (c.node_a,) : (c.node_b,))
                coeffs_t = (c.node_a > 0 && c.node_b > 0) ? (1.0, -1.0) :
                           (c.node_a > 0 ? (1.0,) : (-1.0,))
                push!(dc_ideal_constraints, NonlinearNetwork.IdealVoltageConstraint(nodes_t, coeffs_t, 0.0))
                inductor_zero_r_constraint_idx[idx] = length(dc_ideal_constraints)
            end
        elseif c isa Union{GeneralCircuits.CircuitCapacitor,GeneralCircuits.CircuitSeriesRLC}
            # Open circuit at DC steady state; add tiny numerical bleed only if node would otherwise float
            push!(dc_linear_elements, Branches.ConductanceBranch(c.node_a, c.node_b, 1.0e-15))
        elseif c isa GeneralCircuits.CircuitIdealTransformer
            push!(dc_ideal_constraints, rt.component_elements[idx])
        elseif c isa GeneralCircuits.CircuitVoltageSource
            v_dc = GeneralCircuits.evaluate_circuit_voltage_source(c, t0, t0; ignore_disturbances=true)
            if c.series_resistance_ohm == 0.0
                nodes_t = (c.node_pos > 0 && c.node_neg > 0) ? (c.node_pos, c.node_neg) :
                          (c.node_pos > 0 ? (c.node_pos,) : (c.node_neg,))
                coeffs_t = (c.node_pos > 0 && c.node_neg > 0) ? (1.0, -1.0) :
                           (c.node_pos > 0 ? (1.0,) : (-1.0,))
                push!(dc_ideal_constraints, NonlinearNetwork.IdealVoltageConstraint(nodes_t, coeffs_t, v_dc))
            else
                push!(dc_linear_elements, Branches.TwoTerminalTheveninSource(
                    c.node_pos, c.node_neg, inv(c.series_resistance_ohm), _t -> v_dc,
                ))
            end
        elseif c isa GeneralCircuits.CircuitCurrentSource
            i_dc = GeneralCircuits.evaluate_circuit_current_source(c, t0, t0; ignore_disturbances=true)
            c.node_to > 0 && push!(dc_linear_elements, Branches.CurrentInjection(c.node_to, _t -> i_dc))
            c.node_from > 0 && push!(dc_linear_elements, Branches.CurrentInjection(c.node_from, _t -> -i_dc))
        elseif c isa GeneralCircuits.CircuitNonlinearResistor
            push!(dc_nonlinear_devices, rt.component_elements[idx])
        elseif c isa GeneralCircuits.CircuitSemiconductorValve
            push!(dc_nonlinear_devices, _build_circuit_semiconductor_valve(c; include_snubber=false))
        end
    end

    dc_lin = Nodal.NodalSystem(circuit.node_count, dc_linear_elements)
    copyto!(dc_lin.v, nonlinear_linear_system(rt.network).v)
    dc_net = NonlinearNodalSystem(
        dc_lin,
        Tuple(dc_nonlinear_devices);
        ideal_constraints=Tuple(dc_ideal_constraints),
        scales=NonlinearNetwork.NonlinearNetworkScales(
            circuit.node_count,
            length(dc_ideal_constraints);
            nominal_voltage_v=rt.network.scales.node_voltage_v[1],
            nominal_current_a=rt.network.scales.node_current_a[1],
        ),
        options=rt.network.options,
    )
    dc_res = solve_nonlinear_algebraic_state!(dc_net, t0, study.timestep_s)
    dc_res.accepted || throw(something(dc_res.failure))

    # Transfer DC equilibrium voltages, inductor currents, capacitor voltages, and companion histories
    lin_live = nonlinear_linear_system(rt.network)
    copyto!(lin_live.v, dc_res.voltage_v)
    for (idx, c) in enumerate(circuit.components)
        el = rt.component_elements[idx]
        kind = rt.component_kinds[idx]
        if kind === :capacitor
            vc = Branches.branch_voltage(lin_live.v, el.a, el.b)
            el.v_prev = vc
            el.i_prev = 0.0
            el.i_last = 0.0
        elseif kind in (:inductor, :series_rl)
            v_ab = Branches.branch_voltage(lin_live.v, el.a, el.b)
            i_dc = if el.r > 0.0
                v_ab / el.r
            else
                dc_res.constraint_current_a[inductor_zero_r_constraint_idx[idx]]
            end
            el.i_prev = i_dc
            el.i_last = i_dc
            el.v_prev = v_ab
        elseif kind === :series_rlc
            vc = Branches.branch_voltage(lin_live.v, el.a, el.b)
            el.i_prev = 0.0
            el.i_last = 0.0
            el.inductor_voltage_prev = 0.0
            el.capacitor_voltage_prev = vc
            el.v_prev = vc
        elseif kind === :mutual_inductor
            v_ports = [Branches.branch_voltage(lin_live.v, el.a[p], el.b[p]) for p in eachindex(el.a)]
            i_dc = el.resistance_matrix \ v_ports
            copyto!(el.previous_current, i_dc)
            copyto!(el.last_current, i_dc)
            copyto!(el.previous_voltage, v_ports)
        elseif kind === :semiconductor_valve
            v_ab = Branches.branch_voltage(lin_live.v, el.a, el.b)
            el.last_voltage = v_ab
            if el.snubber !== nothing
                el.snubber.capacitor_voltage_v = v_ab
                el.snubber.last_branch_voltage_v = v_ab
                el.snubber.previous_current_a = 0.0
                el.snubber.last_current_a = 0.0
            end
        end
    end

    live_res = solve_nonlinear_algebraic_state!(rt.network, t0, study.timestep_s)
    max_kcl = live_res.accepted ? live_res.diagnostics.maximum_kcl_residual_a : dc_res.diagnostics.maximum_kcl_residual_a
    rt.last_kcl_residual_a = max_kcl

    _refresh_circuit_probes!(rt, t0)
    for (bidx, blk) in enumerate(circuit.controls)
        st = rt.control_states[bidx]
        if blk isa GeneralCircuits.FirstOrderFilterBlock
            u = get(rt.signal_bus, blk.input_signal, 0.0)
            st.continuous_state[1] = blk.gain * u
            st.held_outputs[1] = blk.gain * u
            rt.signal_bus[blk.output_signal] = st.held_outputs[1]
        end
    end
    _evaluate_circuit_controls!(rt, t0, 0.0; initialize_only=true)
    rt.initial_stored_energy_j = _circuit_stored_energy_j(rt)
    rt.previous_source_power_w = _circuit_source_power_w(rt, t0)
    rt.previous_dissipated_power_w = _circuit_dissipated_power_w(rt, t0)

    integ.transaction = TimestepTransaction(rt)
    rt.network.transaction = TimestepTransaction(rt.network.accepted_state)
    _record_general_circuit_sample!(integ.recorder, rt, 1)

    probe = deepcopy(integ)
    advance_general_circuit!(probe, 1)
    x0 = _general_runtime_pack_state_vector(integ)
    x1 = _general_runtime_pack_state_vector(probe)
    first_step_disc = maximum(abs.((x1 .- x0) ./ (1.0 .+ max.(abs.(x0), abs.(x1)))); init=0.0)
    sig = bytes2hex(sha256(join((
        circuit.signature_sha256,
        "steady_state",
        repr(x0),
    ), '\n')))
    rep = GeneralCircuits.CircuitInitializationReport(
        :aimora_general_circuit_initialization_report_v1,
        StudyCore.SteadyStateInitialization,
        :converged,
        :dc_equilibrium_newton_solve,
        study.integration_method,
        study.timestep_s,
        0.0,
        dc_res.diagnostics.iteration_count,
        length(x0),
        max_kcl,
        max_kcl / max(rt.network.scales.node_current_a[1], 1.0),
        first_step_disc,
        max_kcl,
        :ok,
        :nodal_network,
        String[],
        sig,
    )
    integ.initialization_report = rep
    return integ
end

function _advance_single_general_circuit_step!(integ::GeneralCircuitIntegrator)
    integ.failed && throw(ArgumentError(
        "general circuit integrator is terminally failed: $(integ.last_failure)",
    ))
    integ.completed && return false
    rt = integ.runtime
    study = rt.study
    dt = study.timestep_s
    final_step = length(integ.recorder.time_s) - 1
    next_step = integ.accepted_step_index + 1
    if next_step > final_step
        integ.completed = true
        return false
    end
    t_start = rt.time_s
    t_end = study.start_time_s + next_step * dt

    begin_timestep_transaction!(integ.transaction)
    try
        eval_eps = 1.1 * max(5.0e-9, 1.0e-3 * dt)
        # 1. Sample digital control blocks due at step start (tick = next_step - 1)
        _refresh_circuit_probes!(rt, t_start)
        _evaluate_circuit_controls!(rt, t_start, 0.0; initialize_only=false, step_index=(next_step - 1))
        gate_changed_start = _apply_circuit_modulator_gates!(rt, t_start + eval_eps, t_start)

        # 2. Collect sub-tick PWM / thyristor firing edges inside (t_start, t_end)
        sub_edges = Float64[]
        _collect_subtick_switching_times!(sub_edges, rt, t_start, t_end)
        push!(sub_edges, t_end)

        t_cur = t_start
        max_kcl_step = 0.0
        sw_events_step = gate_changed_start ? 1 : 0
        force_damping = gate_changed_start || rt.post_event_damping_pending

        for (sidx, t_sub_end) in enumerate(sub_edges)
            h_sub = t_sub_end - t_cur
            h_sub <= 1.0e-14 && continue
            prev_closed = isempty(rt.valves) ? BitVector() : BitVector(getfield.(rt.valves, :closed))
            use_bdf1 = (study.integration_method === :backward_euler) ||
                (study.integration_method === :event_localized_trapezoidal_with_bdf1_damping && force_damping)
            subtick_split = rt.subtick_switching_enabled && (h_sub < dt - 1.0e-12)
            use_directed_conduction = any(
                v -> (v isa Nonlinear.DiodeValveSwitch ||
                      v isa Nonlinear.ThyristorValveSwitch ||
                      (v isa Nonlinear.IGBTSwitch && v.antiparallel_diode === nothing)),
                rt.valves,
            )
            nl_res = if subtick_split
                advance_nonlinear_step!(
                    rt.network,
                    t_sub_end,
                    h_sub;
                    require_event_root_value=use_directed_conduction,
                    directed_conduction_events=use_directed_conduction,
                    discontinuity_treatment=use_bdf1 ? :two_backward_euler_half_steps : :none,
                    discontinuity_reason=use_bdf1 ? :topology_change : :none,
                    event_localized_trapezoidal=true,
                    defer_endpoint_gate_events=true,
                )
            else
                advance_nonlinear_step!(
                    rt.network,
                    t_sub_end,
                    h_sub;
                    require_event_root_value=use_directed_conduction,
                    directed_conduction_events=use_directed_conduction,
                    discontinuity_treatment=use_bdf1 ? :two_backward_euler_half_steps : :none,
                    discontinuity_reason=use_bdf1 ? :topology_change : :none,
                    defer_endpoint_gate_events=true,
                )
            end
            nl_res.accepted || throw(something(nl_res.failure))
            max_kcl_step = max(max_kcl_step, nl_res.diagnostics.maximum_kcl_residual_a)
            if !isempty(rt.valves)
                cur_closed = BitVector(getfield.(rt.valves, :closed))
                sw_events_step += count(prev_closed .!= cur_closed)
            end
            p_src_sub = _circuit_source_power_w(rt, t_sub_end)
            p_diss_sub = _circuit_dissipated_power_w(rt, t_sub_end)
            rt.source_energy_j += 0.5 * (rt.previous_source_power_w + p_src_sub) * h_sub
            rt.dissipated_energy_j += 0.5 * (rt.previous_dissipated_power_w + p_diss_sub) * h_sub
            rt.previous_source_power_w = p_src_sub
            rt.previous_dissipated_power_w = p_diss_sub
            rt.time_s = t_sub_end

            # Advance continuous-time control blocks across h_sub
            _refresh_circuit_probes!(rt, t_sub_end)
            _evaluate_circuit_controls!(rt, t_sub_end, h_sub; initialize_only=false, step_index=typemax(Int))

            if sidx < length(sub_edges)
                # Fire due sub-tick PWM / thyristor gate transition at t_sub_end
                g_sub = _apply_circuit_modulator_gates!(rt, t_sub_end + eval_eps, t_sub_end)
                force_damping = g_sub
                g_sub && (sw_events_step += 1)
            else
                force_damping = nl_res.diagnostics.discontinuity_reason === :localized_event ||
                    nl_res.diagnostics.companion_method === :trapezoidal_boundary_event
            end
            t_cur = t_sub_end
        end

        rt.last_kcl_residual_a = max_kcl_step
        rt.switching_event_count += sw_events_step
        rt.post_event_damping_pending = force_damping
        commit_timestep_transaction!(integ.transaction)
    catch err
        restore_timestep_transaction!(integ.transaction)
        integ.failed = true
        integ.last_failure = sprint(showerror, err)
        rethrow()
    end

    integ.accepted_step_index = next_step
    integ.completed = (next_step == final_step)
    _record_general_circuit_sample!(integ.recorder, rt, next_step + 1)
    return true
end

function advance_general_circuit!(
    integ::GeneralCircuitIntegrator,
    accepted_step_count::Integer=1,
)
    nsteps = Int(accepted_step_count)
    nsteps >= 0 || throw(ArgumentError("accepted_step_count must be nonnegative"))
    if nsteps > 0 && integ.runtime.subtick_switching_enabled &&
       !isempty(integ.runtime.valves) &&
       !_nonlinear_step_supports_event_localized_trapezoidal(integ.runtime.network)
        return _event_localized_trapezoidal_unavailable(
            :advance_circuit_study,
            :general_circuit_simulation,
        )
    end
    for _ in 1:nsteps
        _advance_single_general_circuit_step!(integ) || break
    end
    return integ
end

function execute_general_circuit!(integ::GeneralCircuitIntegrator)
    if !integ.completed && integ.runtime.subtick_switching_enabled &&
       !isempty(integ.runtime.valves) &&
       !_nonlinear_step_supports_event_localized_trapezoidal(integ.runtime.network)
        return _event_localized_trapezoidal_unavailable(
            :execute_circuit_study,
            :general_circuit_simulation,
        )
    end
    while !integ.completed
        _advance_single_general_circuit_step!(integ) || break
    end
    rec = integ.recorder
    n = rec.write_index
    trace = GeneralCircuits.CircuitExecutionTrace(
        rec.time_s[1:n],
        rec.node_voltage_v[:, 1:n],
        copy(rec.component_names),
        rec.component_current_a[:, 1:n],
        copy(rec.signal_names),
        rec.signal_values[:, 1:n],
        copy(rec.switch_names),
        rec.switch_conducting[:, 1:n],
        rec.stored_energy_j[1:n],
        rec.source_power_w[1:n],
        rec.dissipated_power_w[1:n],
        rec.kcl_residual_a[1:n],
        rec.energy_balance_residual_j[1:n],
    )
    max_kcl = maximum(trace.kcl_residual_a; init=0.0)
    max_ebal = maximum(abs, trace.energy_balance_residual_j; init=0.0)
    ctx = SHA.SHA2_256_CTX()
    SHA.update!(ctx, codeunits("aimora-general-circuit-result-v1\n"))
    SHA.update!(ctx, codeunits(integ.runtime.study.circuit.signature_sha256))
    SHA.update!(ctx, reinterpret(UInt8, vec(trace.node_voltage_v)))
    SHA.update!(ctx, reinterpret(UInt8, vec(trace.component_current_a)))
    !isempty(trace.signal_values) && SHA.update!(ctx, reinterpret(UInt8, vec(trace.signal_values)))
    sig = bytes2hex(SHA.digest!(ctx))
    return GeneralCircuits.CircuitExecutionResult(
        integ.runtime.study.circuit.name,
        integ.runtime.study.analysis,
        integ.initialization_report,
        trace,
        max_kcl,
        max_ebal,
        integ.runtime.switching_event_count,
        sig,
    )
end
