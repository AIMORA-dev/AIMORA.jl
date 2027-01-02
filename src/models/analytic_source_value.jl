function analytic_source_value(source_type::Integer, crest::Real, time1::Real,
                               sfreq::Real, tstart::Real, tstop::Real,
                               t::Real)::Float64
    row_type = Int(source_type)
    start_time = Float64(tstart)
    # OVER15 resets the transient cosine origin after phasor initialization.
    row_type == 14 && (start_time = max(start_time, 0.0))
    stop_time = Float64(tstop)
    current_time = Float64(t)
    if current_time < start_time || current_time >= stop_time
        return 0.0
    end

    ts = current_time - start_time
    source_crest = Float64(crest)
    source_time1 = Float64(time1)
    source_sfreq = Float64(sfreq)
    if row_type == 11
        return source_crest
    elseif row_type == 12
        source_time1 <= 0.0 && return source_crest
        return ts < source_time1 ? ts / source_time1 * source_crest : source_crest
    elseif row_type == 13
        if source_time1 > 0.0 && ts < source_time1
            return ts / source_time1 * source_crest
        end
        return source_crest + source_sfreq * (ts - source_time1)
    elseif row_type == 14
        return source_crest * cos(source_sfreq * ts + source_time1)
    elseif row_type == 15
        slower_rate = max(source_sfreq, source_time1)
        rate_difference = source_sfreq - source_time1
        if slower_rate <= 0.0 && isfinite(rate_difference) && isfinite(ts)
            # Subtract the rates before multiplying by time. Close decays
            # otherwise subtract two rounded, nearly equal exponentials.
            scaled_difference = -expm1(-abs(rate_difference) * ts)
            return source_crest * exp(slower_rate * ts) *
                   copysign(scaled_difference, rate_difference)
        end
        return source_crest * (exp(source_sfreq * ts) - exp(source_time1 * ts))
    end
    throw(ArgumentError("unsupported OVER5A source type $row_type"))
end
