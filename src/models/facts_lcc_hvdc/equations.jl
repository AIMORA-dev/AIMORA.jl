export tcr_fundamental_susceptance_s,
       lcc_six_pulse_no_load_voltage_v,
       lcc_six_pulse_average_voltage_v,
       lcc_extinction_angle_rad,
       shared_dc_energy_residual_w

function tcr_fundamental_susceptance_s(
    inductance_h::Real,
    frequency_hz::Real,
    firing_angle_rad::Real,
)
    inductance = Float64(inductance_h)
    frequency = Float64(frequency_hz)
    angle = Float64(firing_angle_rad)
    isfinite(inductance) && inductance > 0.0 || throw(ArgumentError(
        "TCR inductance must be finite and positive",
    ))
    isfinite(frequency) && frequency > 0.0 || throw(ArgumentError(
        "TCR frequency must be finite and positive",
    ))
    half_pi = 0.5 * Float64(pi)
    full_pi = Float64(pi)
    isfinite(angle) && half_pi <= angle <= full_pi || throw(ArgumentError(
        "TCR firing angle must lie from pi/2 through pi",
    ))
    base_susceptance = inv(2pi * frequency * inductance)
    angle == full_pi && return 0.0
    angle == half_pi && return -base_susceptance
    return -(2.0 * base_susceptance / pi) *
        (pi - angle + 0.5 * sin(2.0 * angle))
end

function lcc_six_pulse_no_load_voltage_v(ac_line_line_rms_voltage_v::Real)
    voltage = Float64(ac_line_line_rms_voltage_v)
    isfinite(voltage) && voltage > 0.0 || throw(ArgumentError(
        "LCC line-line RMS voltage must be finite and positive",
    ))
    return 3.0 * sqrt(2.0) * voltage / pi
end

function lcc_six_pulse_average_voltage_v(
    ac_line_line_rms_voltage_v::Real,
    firing_angle_rad::Real,
    commutating_inductance_h::Real,
    dc_current_a::Real,
    frequency_hz::Real,
)
    angle = Float64(firing_angle_rad)
    inductance = Float64(commutating_inductance_h)
    current = Float64(dc_current_a)
    frequency = Float64(frequency_hz)
    isfinite(angle) && 0.0 <= angle <= pi || throw(ArgumentError(
        "LCC firing angle must lie from zero through pi",
    ))
    isfinite(inductance) && inductance >= 0.0 || throw(ArgumentError(
        "LCC commutating inductance must be finite and nonnegative",
    ))
    isfinite(current) && current >= 0.0 || throw(ArgumentError(
        "LCC direct current must be finite and nonnegative",
    ))
    isfinite(frequency) && frequency > 0.0 || throw(ArgumentError(
        "LCC frequency must be finite and positive",
    ))
    return lcc_six_pulse_no_load_voltage_v(ac_line_line_rms_voltage_v) * cos(angle) -
        3.0 * 2pi * frequency * inductance * current / pi
end

function lcc_extinction_angle_rad(firing_angle_rad::Real, overlap_angle_rad::Real)
    firing = Float64(firing_angle_rad)
    overlap = Float64(overlap_angle_rad)
    isfinite(firing) && isfinite(overlap) && firing >= 0.0 && overlap >= 0.0 ||
        throw(ArgumentError("LCC firing and overlap angles must be finite and nonnegative"))
    extinction = pi - firing - overlap
    extinction >= 0.0 || throw(ArgumentError(
        "LCC firing plus overlap exceeds pi and leaves no extinction interval",
    ))
    return extinction
end

function shared_dc_energy_residual_w(
    converter_ac_power_w,
    converter_loss_w,
    dc_source_power_w::Real,
    stored_energy_rate_w::Real,
)
    ac_power = Float64.(collect(converter_ac_power_w))
    losses = Float64.(collect(converter_loss_w))
    length(ac_power) == length(losses) && !isempty(ac_power) || throw(ArgumentError(
        "shared-DC power and loss vectors must have equal nonzero length",
    ))
    values = (ac_power..., losses..., Float64(dc_source_power_w),
        Float64(stored_energy_rate_w))
    all(isfinite, values) || throw(ArgumentError(
        "shared-DC energy terms must be finite",
    ))
    all(>=(0.0), losses) || throw(ArgumentError(
        "shared-DC converter losses must be nonnegative",
    ))
    return sum(ac_power) + sum(losses) - Float64(dc_source_power_w) +
        Float64(stored_energy_rate_w)
end
