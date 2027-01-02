include("signal_interpolation.jl")

struct SourceSignalStageSample
    step_index::Int
    time_s::Float64
    card_input_values::Vector{Float64}
    interpolation_output_values::Vector{Float64}
    tacs_output_values::Vector{Float64}
    analytic_output_values::Vector{Float64}
    accepted_values::Vector{Float64}
    card_read::Bool
    interpolation_applied::Bool
    tacs_override_count::Int
    analytic_assignment_indices::Vector{Int}
end

function _source_signal_slot_units(runtime)
    units = fill(:unused, 10)
    previous_type = 0
    for index in eachindex(runtime.plan.source_iform_values)
        source_type = abs(runtime.plan.source_iform_values[index])
        controlled_successor = previous_type in (16, 17)
        previous_type = runtime.plan.source_iform_values[index]
        (1 <= source_type <= 10 && !controlled_successor) || continue
        units[source_type] =
            runtime.plan.source_node_values[index] < 0 ? :A : :V
    end
    return units
end

function _source_signal_csv_text(value::AbstractString)
    return "\"" * replace(String(value), "\"" => "\"\"") * "\""
end

"""
    write_source_signal_stage_report(path, context)

Write the accepted reader/interpolation/TACS/analytic source stages in physical
slot order. The report is sourced only from Julia-owned accepted runtime state.
"""
function write_source_signal_stage_report(
    path::AbstractString,
    context,
)
    runtime = context.source_function_runtime
    runtime === nothing &&
        throw(ArgumentError("EMT context has no source-function runtime"))
    mkpath(dirname(abspath(String(path))))
    units = _source_signal_slot_units(runtime)
    provenance = source_signal_provenance(runtime.signal_provider)
    provenance_text = provenance === nothing ? "" : String(provenance)
    open(path, "w") do io
        println(
            io,
            "step_index,time_s,slot,unit,card_input,interpolated,post_tacs," *
            "post_analytic,accepted,card_read,interpolation_applied," *
            "tacs_override_count,analytic_assigned,source_path",
        )
        for sample in runtime.stage_samples
            assignments = Set(sample.analytic_assignment_indices)
            for slot in 1:10
                @printf(
                    io,
                    "%d,%.17g,%d,%s,%.17g,%.17g,%.17g,%.17g,%.17g,%s,%s,%d,%s,%s\n",
                    sample.step_index,
                    sample.time_s,
                    slot,
                    String(units[slot]),
                    sample.card_input_values[slot],
                    sample.interpolation_output_values[slot],
                    sample.tacs_output_values[slot],
                    sample.analytic_output_values[slot],
                    sample.accepted_values[slot],
                    sample.card_read,
                    sample.interpolation_applied,
                    sample.tacs_override_count,
                    slot in assignments,
                    _source_signal_csv_text(provenance_text),
                )
            end
        end
    end
    return String(path)
end
