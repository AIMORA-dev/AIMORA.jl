module Sources

using ..Branches: CurrentInjection, TheveninSource

export constant_current_injection,
       constant_thevenin_source,
       AnalyticSourceSignal,
       SinusoidalSourceSignal,
       analytic_current_injection_source,
       analytic_source_value,
       analytic_thevenin_source,
       sinusoidal_source_peak_phasor,
       sinusoidal_thevenin_source,
       sinusoidal_value

include("source_values.jl")

function constant_thevenin_source(node::Int, conductance::Real, voltage_pu::Real)
    value = Float64(voltage_pu)
    return TheveninSource(node, Float64(conductance), _t -> value)
end

function sinusoidal_thevenin_source(node::Int, conductance::Real, amplitude_pu::Real,
                                    frequency_hz::Real; phase_rad::Real=0.0,
                                    offset_pu::Real=0.0)
    return TheveninSource(
        node,
        Float64(conductance),
        SinusoidalSourceSignal(
            amplitude_pu,
            frequency_hz,
            phase_rad,
            offset_pu,
        ),
    )
end

include("analytic_source_value.jl")

function analytic_thevenin_source(node::Int, conductance::Real, source_type::Integer,
                                  crest::Real, time1::Real, sfreq::Real,
                                  tstart::Real, tstop::Real)
    signal = AnalyticSourceSignal(
        source_type,
        crest,
        time1,
        sfreq,
        tstart,
        tstop,
    )
    return TheveninSource(
        node,
        Float64(conductance),
        signal,
    )
end

function analytic_current_injection_source(node::Int, source_type::Integer, crest::Real,
                                           time1::Real, sfreq::Real,
                                           tstart::Real, tstop::Real)
    signal = AnalyticSourceSignal(
        source_type,
        crest,
        time1,
        sfreq,
        tstart,
        tstop,
    )
    return CurrentInjection(
        node,
        signal,
    )
end

function constant_current_injection(node::Int, current_pu::Real)
    value = Float64(current_pu)
    return CurrentInjection(node, _t -> value)
end

end
