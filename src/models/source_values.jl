mutable struct AnalyticSourceSignal
    source_type::Int
    crest::Float64
    time1_s::Float64
    angular_frequency_or_rate::Float64
    start_time_s::Float64
    stop_time_s::Float64

    function AnalyticSourceSignal(
        source_type::Integer,
        crest::Real,
        time1_s::Real,
        angular_frequency_or_rate::Real,
        start_time_s::Real,
        stop_time_s::Real,
    )
        source_crest = Float64(crest)
        source_time1 = Float64(time1_s)
        source_rate = Float64(angular_frequency_or_rate)
        source_start = Float64(start_time_s)
        source_stop = Float64(stop_time_s)
        return new(
            Int(source_type),
            source_crest,
            source_time1,
            source_rate,
            source_start,
            source_stop,
        )
    end
end

"""Typed sinusoidal waveform whose peak phasor and time-domain value share one convention."""
mutable struct SinusoidalSourceSignal
    amplitude::Float64
    frequency::Float64
    phase::Float64
    offset::Float64

    function SinusoidalSourceSignal(
        amplitude::Real,
        frequency::Real,
        phase::Real,
        offset::Real,
    )
        values = Float64.((amplitude, frequency, phase, offset))
        all(isfinite, values) || throw(ArgumentError(
            "sinusoidal source parameters must be finite",
        ))
        values[2] >= 0.0 || throw(ArgumentError(
            "sinusoidal source frequency must be nonnegative",
        ))
        return new(values...)
    end
end

(signal::SinusoidalSourceSignal)(time_s::Real) = sinusoidal_value(
    time_s,
    signal.amplitude,
    signal.frequency;
    phase_rad=signal.phase,
    offset_pu=signal.offset,
)

"""Return the real-cosine peak phasor represented by a typed sinusoidal source at one harmonic frequency."""
function sinusoidal_source_peak_phasor(
    signal::SinusoidalSourceSignal,
    physical_frequency_hz::Real,
)
    frequency = Float64(physical_frequency_hz)
    isfinite(frequency) && frequency >= 0.0 || throw(ArgumentError(
        "harmonic source frequency must be finite and nonnegative",
    ))
    if signal.frequency == 0.0
        frequency == 0.0 || return 0.0 + 0.0im
        return complex(
            signal.offset + signal.amplitude * sin(signal.phase),
            0.0,
        )
    end
    isapprox(
        frequency,
        signal.frequency;
        atol=1.0e-12,
        rtol=1.0e-12,
    ) || return 0.0 + 0.0im
    abs(signal.offset) <= 64.0 * eps(Float64) *
        max(abs(signal.amplitude), 1.0) || throw(ArgumentError(
        "a nonzero-offset sinusoidal source requires separate DC and AC harmonic owners",
    ))
    return signal.amplitude * cis(signal.phase - 0.5 * pi)
end

function (signal::AnalyticSourceSignal)(time_s::Real)
    return analytic_source_value(
        signal.source_type,
        signal.crest,
        signal.time1_s,
        signal.angular_frequency_or_rate,
        signal.start_time_s,
        signal.stop_time_s,
        time_s,
    )
end

"""
    sinusoidal_value(t, amplitude_pu, frequency_hz; phase_rad=0.0, offset_pu=0.0)

Return a scalar per-unit sinusoid used by the small EMT source builders.
"""
function sinusoidal_value(t::Real, amplitude_pu::Real, frequency_hz::Real;
                          phase_rad::Real=0.0, offset_pu::Real=0.0)::Float64
    return Float64(offset_pu) +
           Float64(amplitude_pu) *
           sin(2.0 * pi * Float64(frequency_hz) * Float64(t) + Float64(phase_rad))
end
