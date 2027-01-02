function _over16_zno_current_and_derivative(
    voltage::Float64,
    reference_voltage::Float64,
    last_segment::Int,
    table_start::Int,
    table_end::Int,
    cchar::Vector{Float64},
    gslope::Vector{Float64},
    vchar::Vector{Float64},
)
    reference_voltage != 0.0 ||
        throw(ArgumentError("simultaneous ZNO ANONL reference voltage must not be zero"))
    1 <= table_start <= table_end <= length(cchar) ||
        throw(ArgumentError("simultaneous ZNO table range must address cchar"))
    table_end <= length(vchar) ||
        throw(ArgumentError("simultaneous ZNO table range must address vchar"))
    table_end <= length(gslope) ||
        throw(ArgumentError("simultaneous ZNO table range must address gslope"))
    abs(last_segment) >= table_start ||
        throw(ArgumentError("simultaneous ZNO ilast must be inside or beyond table range"))

    scaled_voltage = abs(voltage / reference_voltage)
    if last_segment < 0
        scan_start = -last_segment + 1
        scan_end = table_end
    else
        scan_start = table_start
        scan_end = last_segment
    end
    scan_start += 1
    scan_start <= scan_end + 1 ||
        throw(ArgumentError("simultaneous ZNO segment scan range is invalid"))

    search_steps = 0
    segment = scan_end
    for candidate in scan_start:scan_end
        search_steps += 1
        if vchar[candidate] >= scaled_voltage
            segment = candidate - 1
            break
        end
    end
    segment = clamp(segment, table_start, table_end)
    coefficient = cchar[segment]
    if segment < scan_start
        current = coefficient * voltage
        derivative = coefficient
    else
        exponent = gslope[segment]
        magnitude = coefficient * scaled_voltage^exponent
        current = voltage < 0.0 ? -magnitude : magnitude
        derivative = voltage == 0.0 ? coefficient : exponent * current / voltage
    end
    return current, derivative, search_steps
end
