_vsc_absmax(a) = max(abs(a.lo),abs(a.hi))

function _extended_vsc_island_edges(parameters)
    tick=parameters.scheduler_tick_s
    function represented_edge(configured)
        scheduled=round(Int,configured/tick)*tick
        # Preserve genuinely off-grid events. Resolve only neighboring
        # binary representations of the same declared scheduler edge.
        return prevfloat(scheduled)<=configured<=nextfloat(scheduled) ? scheduled : configured
    end
    scenario=parameters.scenario
    return represented_edge(scenario.island_start_s),represented_edge(scenario.reconnect_time_s)
end

function _vsc_grid_span_multiplier(source,t,h;connected=true)
    right=t+h
    scenario=source.parameters.scenario
    # The calendar supplies the left limit for a span ending at an edge
    # and the right-side inlet for the following span.
    (t<scenario.fault_start_s<=right || t<scenario.fault_end_s<=right) && return nothing
    island,reconnect=_extended_vsc_island_edges(source.parameters)
    (t<island<=right || t<reconnect<=right) && return nothing
    _extended_vsc_grid_source_connected(source,t)==connected || return nothing
    connected || return 0.
    faulted=scenario.fault_kind===:three_phase || source.phase in scenario.faulted_phases
    return faulted && scenario.fault_start_s<=t<scenario.fault_end_s ?
        scenario.fault_voltage_factor : 1.
end

function _extended_vsc_capacitive_components(branches, node_count)
    component = collect(0:node_count)
    for branch in branches
        a, b = component[branch.a + 1], component[branch.b + 1]
        a == b && continue
        keep, merge = minmax(a, b)
        replace!(component, merge => keep)
    end
    floating = filter(!=(0), unique(component))
    common = Float64[component[i + 1] == root for i in 1:node_count, root in floating]
    return common
end

function _resolve_extended_vsc_boundary!(runtime, time_s)
    sys = _extended_vsc_linear_system(runtime)
    v = sys.v
    n = length(v)
    capacitors = filter(e -> e isa Branches.CapacitorBranch, sys.elements)
    inductors = filter(e -> e isa Branches.SeriesRLBranch, sys.elements)
    valves = runtime.bridge_topology.valves
    common = _extended_vsc_capacitive_components((capacitors..., valves...), n)
    y, rhs = zeros(n, n), zeros(n)
    for element in sys.elements
        if element isa Branches.SeriesRLBranch
            Branches.stamp_history_current!(rhs, element.a, element.b, element.i_prev)
        elseif !(element isa Branches.CapacitorBranch || element === runtime.bridge_topology)
            Branches.stamp!(y, rhs, element, time_s, 0.0)
        end
    end
    for valve in valves
        channel, slope = Nonlinear._power_semiconductor_channel_current_jacobian(valve, 0.0)
        snubber = valve.snubber
        g = inv(snubber.resistance_ohm)
        Branches.stamp_conductance!(y, valve.a, valve.b, slope + g)
        Branches.stamp_history_current!(rhs, valve.a, valve.b,
            channel - g * snubber.capacitor_voltage_v)
    end

    # Sum the algebraic KCL rows for each capacitive component. The
    # converter rails and poles have no conductive path to ground at
    # fixed inductor current, so differentiate their summed KCL instead.
    reduced = transpose(common) * y * common
    reduced_rhs = transpose(common) * (rhs - y * v)
    converter = only(findall(isone, @view(common[runtime.layout.dc_positive, :])))
    common_mode_row = @view common[:, converter]
    row = zeros(n)
    target = 0.0
    for branch in inductors
        a = branch.a == 0 ? 0.0 : common_mode_row[branch.a]
        b = branch.b == 0 ? 0.0 : common_mode_row[branch.b]
        weight = (a - b) / branch.l
        branch.a == 0 || (row[branch.a] += weight)
        branch.b == 0 || (row[branch.b] -= weight)
        target += weight * branch.r * branch.i_prev
    end
    reduced[converter, :] = transpose(common) * row
    reduced_rhs[converter] = target - sum(row .* v)
    v .+= common * (reduced \ reduced_rhs)

    # Use the differential capacitance of each junction in the right
    # limit. A node mass matrix retains dependent capacitor incidences
    # and recovers each physical displacement current from one voltage rate.
    mass = zeros(n, n)
    for branch in capacitors
        Branches.stamp_conductance!(mass, branch.a, branch.b, branch.c)
    end
    for valve in valves
        junction = valve.extended_fidelity.junction_charge
        _, capacitance = Nonlinear._power_semiconductor_junction_charge_capacitance(
            junction, Branches.branch_voltage(v, valve.a, valve.b))
        Branches.stamp_conductance!(mass, valve.a, valve.b, capacitance)
    end
    static_residual = rhs - y * v
    references = [findfirst(isone, column) for column in eachcol(common)]
    references[converter] = runtime.layout.dc_negative
    active = setdiff(1:n, references)
    rate = zeros(n)
    rate[active] = mass[active, active] \ static_residual[active]
    residual = mass * rate - static_residual
    nonlinear = runtime.nonlinear_system
    tolerance = nonlinear.options.current_absolute_tolerance_a .+
        nonlinear.options.current_relative_tolerance .* nonlinear.scales.node_current_a
    all(abs.(residual) .<= tolerance) || throw(ArgumentError(
        "extended VSC right-limit KCL residual $(maximum(abs, residual)) A"))
    runtime.last_nonlinear_kcl_residual_a = maximum(abs, residual)
    runtime.maximum_nonlinear_kcl_residual_a = max(runtime.maximum_nonlinear_kcl_residual_a,
        runtime.last_nonlinear_kcl_residual_a)

    for branch in capacitors
        branch.i_prev = branch.i_last =
            branch.c * Branches.branch_voltage(rate, branch.a, branch.b)
    end
    for branch in inductors
        branch.v_prev = Branches.branch_voltage(v, branch.a, branch.b)
    end
    for valve in valves
        voltage = Branches.branch_voltage(v, valve.a, valve.b)
        fidelity = valve.extended_fidelity
        junction = fidelity.junction_charge
        _, capacitance = Nonlinear._power_semiconductor_junction_charge_capacitance(junction, voltage)
        channel, conductance = Nonlinear._power_semiconductor_channel_current_jacobian(valve, voltage)
        displacement = capacitance * Branches.branch_voltage(rate, valve.a, valve.b)
        snubber = valve.snubber
        snubber_current = (voltage - snubber.capacitor_voltage_v) / snubber.resistance_ohm
        snubber.previous_current_a = snubber.last_current_a = snubber_current
        snubber.last_branch_voltage_v = voltage
        snubber.last_resistor_loss_w = snubber.resistance_ohm * snubber_current^2
        junction.last_displacement_current_a = displacement
        junction.last_capacitance_f = capacitance
        fidelity.previous_terminal_voltage_v = voltage
        valve.last_voltage = voltage
        valve.last_evaluation_time_s = time_s
        valve.last_conductance = conductance
        valve.last_forward_current_a = valve.closed ? channel : 0.0
        valve.last_reverse_diode_current_a = valve.reverse_diode_conducting ? -channel : 0.0
        valve.last_snubber_current_a = snubber_current
        valve.last_current = channel + displacement + snubber_current
        fidelity.previous_terminal_current_a = valve.last_current
        valve.previous_semiconductor_loss_w = valve.last_semiconductor_loss_w =
            max(0.0, voltage * channel)
    end
    return nothing
end

function _require_extended_vsc_channel_mode!(runtime, time_s)
    tolerance = HybridEventPolicy().root_value_tolerance
    for (index, valve) in pairs(runtime.bridge_topology.valves)
        for (sense, guard) in (
            (-1, Nonlinear.power_semiconductor_forward_extinction_residual(valve)),
            (-1, Nonlinear.power_semiconductor_reverse_extinction_residual(valve)),
            (1, Nonlinear.power_semiconductor_forward_turn_on_residual(valve)),
            (1, Nonlinear.power_semiconductor_reverse_turn_on_residual(valve)),
        )
            guard === nothing && continue
            sense * guard <= tolerance || throw(ArgumentError(
                "extended VSC valve $index unresolved channel guard at $time_s s: $guard",
            ))
        end
    end
    return nothing
end

include("extended_vsc_affine_projection.jl")
include("extended_vsc_filter_graded_flow.jl")
include("extended_vsc_filter_affine_flow.jl")
