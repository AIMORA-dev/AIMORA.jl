export FaultSequenceBranch,
       FaultGeneratorEquivalentFitResult,
       fault_sequence_admittance_matrix,
       fit_fault_generator_equivalent,
       fitted_generator_equivalent_history_injection

include("fault_fitting.jl")

function fitted_generator_equivalent_history_injection(
    from_nodes::AbstractVector{<:Integer},
    to_nodes::AbstractVector{<:Integer},
    zero_sequence_fit::FaultGeneratorEquivalentFitResult,
    positive_sequence_fit::FaultGeneratorEquivalentFitResult;
    generator_index::Integer = 1,
    initial_phase_voltage::AbstractVector{<:Real} =
        zeros(Float64, length(from_nodes)),
)
    zero_sequence_fit.sequence_kind == :zero ||
        throw(ArgumentError("zero_sequence_fit must own the zero-sequence fit"))
    positive_sequence_fit.sequence_kind in (:positive, :negative) ||
        throw(ArgumentError("positive_sequence_fit must own a nonzero-sequence fit"))
    zero_sequence_fit.physical_checks_passed &&
        positive_sequence_fit.physical_checks_passed ||
        throw(ArgumentError("generator-equivalent fits must pass physical checks"))
    index = Int(generator_index)
    1 <= index <= length(zero_sequence_fit.fitted_modal_branches) &&
        index <= length(positive_sequence_fit.fitted_modal_branches) ||
        throw(ArgumentError("generator_index is outside the fitted modal branches"))
    return generator_equivalent_history_injection(
        from_nodes,
        to_nodes,
        [zero_sequence_fit.fitted_modal_branches[index]],
        [positive_sequence_fit.fitted_modal_branches[index]];
        initial_phase_voltage,
    )
end
