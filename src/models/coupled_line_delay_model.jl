export CoupledLineDelayModel, coupled_line_delay_model

"""
    CoupledLineDelayModel

A reciprocal, uniform coupled line represented by symmetric cascaded sections.
Each section has two lossless half-lines surrounding a dense series impedance
and equal shunt conductances. The per-metre series impedance is a positive-real
sum of a resistance and relaxation terms. Each stored factor `F` represents
the coefficient `F * F'` in physical phase coordinates.
"""
struct CoupledLineDelayModel
    length_m::Float64
    section_count::Int
    phase_order::Vector{Symbol}
    reference_impedance_ohm::Vector{Float64}
    modal_voltage_per_sqrt_w::Matrix{Float64}
    modal_current_per_sqrt_w::Matrix{Float64}
    modal_half_section_delay_s::Vector{Float64}
    resistance_factor_ohm_per_m::Matrix{Float64}
    shunt_factor_s_per_m::Matrix{Float64}
    rates_per_s::Vector{Float64}
    residue_factors_ohm_per_m::Vector{Matrix{Float64}}
end

function _coupled_line_delay_factor(matrix, phase_count; positive_definite, label)
    value = Matrix{Float64}(matrix)
    size(value) == (phase_count, phase_count) ||
        throw(DimensionMismatch("$label must match the phase count"))
    all(isfinite, value) || throw(ArgumentError("$label must be finite"))
    tolerance = 64eps(opnorm(value))
    opnorm(value - transpose(value)) <= tolerance ||
        throw(ArgumentError("$label must be symmetric"))
    spectrum = eigen(Symmetric((value + transpose(value))/2))
    if positive_definite
        minimum(spectrum.values) > tolerance ||
            throw(ArgumentError("$label must be positive definite"))
    else
        minimum(spectrum.values) >= -tolerance ||
            throw(ArgumentError("$label must be positive semidefinite"))
    end
    return spectrum.vectors * Diagonal(sqrt.(max.(spectrum.values, 0.0)))
end

"""
    coupled_line_delay_model(; length_m, section_count, phase_order,
        reference_impedance_ohm, inductance_h_per_m, capacitance_f_per_m,
        resistance_ohm_per_m, shunt_conductance_s_per_m, rates_per_s,
        residues_ohm_per_m)

Construct a coupled delay model with real positive-definite core inductance,
capacitance, resistance and shunt conductance and real positive-semidefinite
relaxation coefficients. The lossless modal coordinates have inward power
`v'i = ||a||² - ||b||²`. A section contributes
`Δx * (R + sum(A_k * s / (s + p_k)))` in series, with
`Δx * G / 2` shunt conductance at each series terminal.
"""
function coupled_line_delay_model(;
    length_m,
    section_count::Integer,
    phase_order,
    reference_impedance_ohm,
    inductance_h_per_m,
    capacitance_f_per_m,
    resistance_ohm_per_m,
    shunt_conductance_s_per_m,
    rates_per_s,
    residues_ohm_per_m,
)
    phases = Symbol.(collect(phase_order))
    n = length(phases)
    1 <= n <= COUPLED_LINE_MAXIMUM_PHASE_COUNT && length(unique(phases)) == n ||
        throw(ArgumentError("coupled delay model needs distinct supported phase identities"))
    length_value = Float64(length_m)
    0 < length_value <= COUPLED_LINE_MAXIMUM_LENGTH_M ||
        throw(ArgumentError("coupled delay model length is outside the supported range"))
    section_count > 0 || throw(ArgumentError("coupled delay model needs positive section count"))
    reference = _checked_reference_impedance(reference_impedance_ohm, 2n)
    rates = Float64.(collect(rates_per_s))
    length(rates) == length(residues_ohm_per_m) && all(p -> isfinite(p) && p > 0, rates) ||
        throw(ArgumentError("coupled delay model relaxation rates must be finite, positive and paired"))

    inductance = _coupled_line_delay_factor(inductance_h_per_m, n;
        positive_definite=true, label="core inductance")
    capacitance = _coupled_line_delay_factor(capacitance_f_per_m, n;
        positive_definite=true, label="core capacitance")
    resistance = _coupled_line_delay_factor(resistance_ohm_per_m, n;
        positive_definite=true, label="series resistance")
    shunt = _coupled_line_delay_factor(shunt_conductance_s_per_m, n;
        positive_definite=true, label="shunt conductance")
    residues = Matrix{Float64}[
        _coupled_line_delay_factor(coefficient, n; positive_definite=false,
            label="series relaxation coefficient") for coefficient in residues_ohm_per_m
    ]

    # C = U*U'. Diagonalizing U'*L*U supplies the reciprocal voltage/current
    # bases without a frequency-dependent transformation.
    modal = eigen(Symmetric(transpose(capacitance)*inductance*transpose(inductance)*capacitance))
    delay_per_m = sqrt.(modal.values)
    voltage = transpose(capacitance) \ (modal.vectors * Diagonal(sqrt.(delay_per_m)))
    current = capacitance * modal.vectors * Diagonal(inv.(sqrt.(delay_per_m)))
    delays = (length_value/(2section_count)) .* delay_per_m
    return CoupledLineDelayModel(length_value, Int(section_count), phases, reference,
        voltage, current, delays, resistance, shunt, rates, residues)
end

function _coupled_line_delay_series_impedance(model::CoupledLineDelayModel, s::ComplexF64)
    factor = model.resistance_factor_ohm_per_m
    impedance = ComplexF64.(factor * transpose(factor))
    for (rate, residue) in zip(model.rates_per_s, model.residue_factors_ohm_per_m)
        impedance .+= (s/(s+rate)) .* (residue * transpose(residue))
    end
    return impedance * (model.length_m/model.section_count)
end

function _coupled_line_half_transfer(model, attenuation)
    voltage = model.modal_voltage_per_sqrt_w
    current = model.modal_current_per_sqrt_w
    reverse = inv.(attenuation)
    even = Diagonal((reverse+attenuation)/2)
    odd = Diagonal((reverse-attenuation)/2)
    return [
        voltage * even * transpose(current) -voltage * odd * transpose(voltage)
        -current * odd * transpose(current) current * even * transpose(voltage)
    ]
end

function _coupled_line_delay_scattering(model::CoupledLineDelayModel, propagation, series)
    n = length(model.phase_order)
    unit = Matrix{ComplexF64}(I,n,n)
    zeros_phase = zeros(ComplexF64,n,n)
    factor = model.shunt_factor_s_per_m
    shunt = (model.length_m/(2model.section_count)) .* (factor * transpose(factor))
    shunt_chain = [unit zeros_phase; -shunt unit]
    correction = shunt_chain * [unit -series; zeros_phase unit] * shunt_chain
    transition = if propagation isa AbstractVector{<:Complex}
        half = _coupled_line_half_transfer(model,propagation)
        (half * correction * half)^model.section_count
    else
        composed = Matrix{ComplexF64}(I,2n,2n)
        for cell in 1:model.section_count
            left = _coupled_line_half_transfer(model,propagation[2cell-1])
            right = _coupled_line_half_transfer(model,propagation[2cell])
            composed = right * correction * left * composed
        end
        composed
    end
    left = transition[1:n,n+1:2n] \ hcat(-transition[1:n,1:n],unit)
    right = -transition[n+1:2n,:] * vcat(hcat(unit,zeros_phase),left)
    return coupled_line_admittance_to_scattering(vcat(left,right), model.reference_impedance_ohm)
end

function coupled_line_model_value(model::CoupledLineDelayModel, s::Number)
    frequency = ComplexF64(s)
    propagation = exp.(-frequency .* model.modal_half_section_delay_s)
    series = _coupled_line_delay_series_impedance(model,frequency)
    return _coupled_line_delay_scattering(model,propagation,series)
end

export CoupledLineDelayPassivityCertificate

struct CoupledLineDelayPassivityCertificate
    minimum_section_resistance_ohm::Float64
    minimum_section_shunt_conductance_s::Float64
    squared_section_contraction_deficit::Float64
    maximum_delay_s::Float64
end

"""
    coupled_line_passivity_certificate(model::CoupledLineDelayModel)

Certify continuous passivity by physical interconnection. A relaxation state
obeys `ẋ=p(i-x)` and contributes `A(i-x)` to voltage. Its stored energy
`x'Ax/(2p)` leaves the nonnegative dissipation `(i-x)'A(i-x)`. Series
resistance and the two shunts are strictly positive. Lossless modal waves
store the integral of the two launched squared wave amplitudes over their
positive delay intervals.

In the internal power coordinates, the section shunts bound the real part
of the normalized local admittance from below by `g`. If its norm is at
most `m`, the section scattering loses at least
`4g/(1+m)^2` times the incident squared norm at every real frequency,
including DC and infinity. The proper rational section is stable by its
strict dissipation and positive relaxation rates. Positive delay paths
have unit gain on the imaginary axis and no same-time algebraic feedback.
The strict uniform section bound and finite delays give a stable feedback
interconnection by small gain.
"""
function coupled_line_passivity_certificate(model::CoupledLineDelayModel)
    length_section = model.length_m/model.section_count
    resistance = length_section .* (model.resistance_factor_ohm_per_m *
        transpose(model.resistance_factor_ohm_per_m))
    shunt = (length_section/2) .* (model.shunt_factor_s_per_m *
        transpose(model.shunt_factor_s_per_m))
    r_min = eigmin(Symmetric(resistance))
    g_min = eigmin(Symmetric(shunt))
    basis = model.modal_voltage_per_sqrt_w
    normalized_g = eigmin(Symmetric(transpose(basis)*shunt*basis))
    normalized_bound = opnorm(basis)^2 * (opnorm(shunt)+2/r_min)
    deficit = 4normalized_g/(1+normalized_bound)^2
    τ = maximum(model.modal_half_section_delay_s)
    r_min > 0 && g_min > 0 && 0 < deficit <= 1 && isfinite(τ) &&
        all(>(0),model.modal_half_section_delay_s) ||
        throw(ArgumentError("coupled line cannot establish strict section dissipation and positive delay"))
    return CoupledLineDelayPassivityCertificate(r_min,g_min,deficit,τ)
end

export CoupledLineDelayFitRequest, CoupledLineDelayFitResult

"""
    CoupledLineDelayFitRequest(frequencies_hz, series_ohm_per_m, shunt_s_per_m,
        length_m; rates_per_s, relative_fit_tolerance=0.05, kwargs...)

Prepare a delay-bearing fit from physical series and shunt matrices. The fixed
relaxation rates define the positive-real basis. The upper training frequency
fixes the total inductance allocation and limits the fitted frequency band.
"""
struct CoupledLineDelayFitRequest
    response::CoupledLineFrequencyResponse
    series_ohm_per_m::Vector{Matrix{ComplexF64}}
    shunt_s_per_m::Vector{Matrix{ComplexF64}}
    rates_per_s::Vector{Float64}
    relative_fit_tolerance::Float64

    function CoupledLineDelayFitRequest(frequencies_hz, series_ohm_per_m, shunt_s_per_m,
        length_m; rates_per_s, relative_fit_tolerance::Real=0.05, kwargs...)
        response = coupled_line_terminal_response(
            frequencies_hz, series_ohm_per_m, shunt_s_per_m, length_m; kwargs...)
        rates = Float64.(collect(rates_per_s))
        1 <= length(rates) <= 80 && all(p -> isfinite(p) && p > 0, rates) &&
            all(>(0), diff(rates)) ||
            throw(ArgumentError("delay fit needs 1 through 80 distinct increasing positive rates"))
        tolerance = Float64(relative_fit_tolerance)
        isfinite(tolerance) && tolerance > 0 ||
            throw(ArgumentError("relative fit tolerance must be finite and positive"))
        series = Matrix{ComplexF64}[Matrix{ComplexF64}(z) for z in series_ohm_per_m]
        shunt = Matrix{ComplexF64}[Matrix{ComplexF64}(y) for y in shunt_s_per_m]
        return new(response, series, shunt, rates, tolerance)
    end
end

function _coupled_line_delay_fit_signature(model,response,tolerance)
    io = IOBuffer()
    println(io,response.response_signature_sha256)
    println(io,join(model.phase_order,','),':',model.section_count)
    for values in ((model.length_m,tolerance),model.reference_impedance_ohm,
        model.modal_voltage_per_sqrt_w,model.modal_current_per_sqrt_w,
        model.modal_half_section_delay_s,model.resistance_factor_ohm_per_m,
        model.shunt_factor_s_per_m,model.rates_per_s,model.residue_factors_ohm_per_m...,
        response.frequencies_hz,response.scattering_matrices...)
        for v in values
            println(io,bitstring(real(v)),bitstring(imag(v)))
        end
    end
    return bytes2hex(sha256(take!(io)))
end

struct CoupledLineDelayFitResult
    model::CoupledLineDelayModel
    source_response::CoupledLineFrequencyResponse
    fit_error::CoupledLineFitErrorDiagnostics
    maximum_relative_fit_error::Float64
    maximum_relative_factor_perturbation::Float64
    relative_fit_tolerance::Float64
    certificate::CoupledLineDelayPassivityCertificate
    deterministic_signature_sha256::String
end

function CoupledLineDelayFitResult(model,response,fit_error,worst;
    perturbation=0.0,tolerance=CoupledLineFitSettings().relative_fit_tolerance)
    return CoupledLineDelayFitResult(model,response,fit_error,worst,perturbation,tolerance,
        coupled_line_passivity_certificate(model),_coupled_line_delay_fit_signature(model,response,tolerance))
end

function coupled_line_fit_report_text(result::CoupledLineDelayFitResult)
    certificate = result.certificate
    return join(("AIMORA coupled transmission line with propagation delays",
        "fit_signature=$(result.deterministic_signature_sha256)",
        "phase_order=$(join(result.model.phase_order, ','))",
        "frequency_band_hz=$(extrema(result.source_response.frequencies_hz))",
        "sections=$(result.model.section_count)",
        "half_section_delays_s=$(join(result.model.modal_half_section_delay_s, ','))",
        "maximum_relative_fit_error=$(result.maximum_relative_fit_error)",
        "maximum_relative_factor_perturbation=$(result.maximum_relative_factor_perturbation)",
        "squared_section_contraction_deficit=$(certificate.squared_section_contraction_deficit)",
        ""), '\n')
end

function write_coupled_line_fit_report(path::AbstractString,result::CoupledLineDelayFitResult)
    write(path,coupled_line_fit_report_text(result))
    return path
end
