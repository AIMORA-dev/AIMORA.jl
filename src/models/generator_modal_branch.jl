struct GeneratorEquivalentModalBranch
    resistance_ohm::Float64
    inductance_h::Float64
    capacitance_f::Float64
    damping_resistance_ohm::Float64

    function GeneratorEquivalentModalBranch(
        resistance_ohm::Real,
        inductance_h::Real,
        capacitance_f::Real,
        damping_resistance_ohm::Real,
    )
        values = Float64[
            value for value in (
                resistance_ohm,
                inductance_h,
                capacitance_f,
                damping_resistance_ohm,
            )
        ]
        all(isfinite, values) ||
            throw(ArgumentError("generator-equivalent modal branch values must be finite"))
        all(>=(0.0), values) ||
            throw(ArgumentError("generator-equivalent modal branch values must be nonnegative"))
        any(>(0.0), values) ||
            throw(ArgumentError("generator-equivalent modal branch must contain a positive component"))
        return new(values...)
    end
end
