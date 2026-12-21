using AIMORA.CoupledLineFitting

@testset "coupled line response and global passivity contracts" begin
    frequencies_hz = [10.0, 100.0, 1_000.0]
    series = [
        ComplexF64[
            0.08 + 2.0im * pi * frequency * 1.0e-3 0.01 + 2.0im * pi * frequency * 0.2e-3
            0.01 + 2.0im * pi * frequency * 0.2e-3 0.09 + 2.0im * pi * frequency * 1.1e-3
        ] for frequency in frequencies_hz
    ]
    shunt = [
        2.0im * pi * frequency .* ComplexF64[
            1.2e-6 -0.2e-6
            -0.2e-6 1.3e-6
        ] for frequency in frequencies_hz
    ]
    response = coupled_line_terminal_response(
        frequencies_hz,
        series,
        shunt,
        10.0;
        phase_order=[:a, :b],
        reference_impedance_ohm=fill(50.0, 4),
        source_signature_sha256=repeat("a", 64),
        segment_id=:engine_contract_uniform_segment,
        segment_kind=:manufactured_uniform,
    )
    @test response.port_order == [
        :sending_a,
        :sending_b,
        :receiving_a,
        :receiving_b,
    ]
    @test maximum(response.reciprocity_errors) <= 1.0e-12
    @test minimum(response.minimum_physical_loss_eigenvalues_s) >= -1.0e-12
    for index in eachindex(frequencies_hz)
        reconstructed = coupled_line_scattering_to_admittance(
            response.scattering_matrices[index],
            response.reference_impedance_ohm,
        )
        @test reconstructed ≈ response.terminal_admittance_matrices_s[index] rtol=1.0e-11
    end

    modal = coupled_line_modal_preparation(
        frequencies_hz,
        series,
        shunt,
        10.0;
        phase_order=[:a, :b],
    )
    @test length(modal.extracted_delays_s) == 2
    @test all(>=(0.0), modal.extracted_delays_s)
    @test minimum(modal.minimum_mode_overlaps) >= 0.05
    @test all(isfinite, modal.delay_phase_residuals_rad)
    default_fit_settings = CoupledLineFitSettings(candidate_orders=[1])
    @test default_fit_settings.maximum_direct_term_singular_value == 0.92
    @test default_fit_settings.maximum_relocation_sweeps == 64
    @test CoupledLineFitSettings(
        candidate_orders=[1],
        maximum_direct_term_singular_value=0.91,
    ).deterministic_signature_sha256 != default_fit_settings.deterministic_signature_sha256
    @test_throws ArgumentError CoupledLineFitSettings(
        candidate_orders=[1],
        maximum_direct_term_singular_value=0.0,
    )
    @test_throws ArgumentError CoupledLineFitSettings(
        candidate_orders=[1],
        maximum_direct_term_singular_value=1.0,
    )
    @test CoupledLineFitRequest(
        response,
        default_fit_settings,
        modal,
    ).modal_preparation === modal
    long_modal = coupled_line_modal_preparation(
        frequencies_hz,
        series,
        shunt,
        1_000.0;
        phase_order=[:a, :b],
    )
    @test all(>=(0.0), long_modal.extracted_delays_s)

    passive_model = coupled_line_rational_model(
        [10.0],
        zeros(2, 2),
        [2.0 .* Matrix{Float64}(I, 2, 2)];
        port_order=[:sending_a, :receiving_a],
        reference_impedance_ohm=fill(50.0, 2),
    )
    passive_certificate = coupled_line_passivity_certificate(
        passive_model;
        frequencies_hz,
    )
    @test passive_certificate.stable_realization
    @test passive_certificate.hamiltonian_crossing_free
    @test passive_certificate.continuous_passivity_passed
    @test passive_certificate.zero_frequency_maximum_singular_value ≈ 0.2
    @test isfinite(passive_certificate.minimum_physical_loss_eigenvalue_s)
    @test passive_certificate.minimum_physical_loss_eigenvalue_s > 0.0

    state_scaling = Diagonal([1.0e8, 1.0e-8])
    scaled_passive_model = coupled_line_rational_model_from_state_space(
        state_scaling \ passive_model.state_matrix_per_s * state_scaling,
        state_scaling \ passive_model.input_matrix,
        passive_model.output_matrix_per_s * state_scaling,
        passive_model.direct_term;
        port_order=passive_model.port_order,
        reference_impedance_ohm=passive_model.reference_impedance_ohm,
    )
    scaled_passive_certificate = coupled_line_passivity_certificate(
        scaled_passive_model;
        frequencies_hz,
    )
    @test scaled_passive_certificate.continuous_passivity_passed
    @test scaled_passive_certificate.zero_frequency_maximum_singular_value ≈
        passive_certificate.zero_frequency_maximum_singular_value

    active_model = coupled_line_rational_model(
        [10.0],
        zeros(2, 2),
        [12.0 .* Matrix{Float64}(I, 2, 2)];
        port_order=[:sending_a, :receiving_a],
        reference_impedance_ohm=fill(50.0, 2),
    )
    active_certificate = coupled_line_passivity_certificate(
        active_model;
        frequencies_hz,
    )
    @test active_certificate.stable_realization
    @test !active_certificate.zero_frequency_bounded
    @test !active_certificate.continuous_passivity_passed

    oscillatory_poles = ComplexF64[-20.0 + 100.0im, -20.0 - 100.0im]
    oscillatory_residue = ComplexF64[
        2.0 + 1.0im 0.2 + 0.1im
        0.2 + 0.1im 1.5 + 0.5im
    ]
    oscillatory_model = coupled_line_rational_model_from_poles(
        oscillatory_poles,
        [0.05 0.01; 0.01 0.04],
        [oscillatory_residue, conj.(oscillatory_residue)];
        port_order=[:sending_a, :receiving_a],
        reference_impedance_ohm=fill(50.0, 2),
    )
    @test oscillatory_model.poles_per_s == oscillatory_poles
    @test eltype(oscillatory_model.state_matrix_per_s) == Float64
    for frequency_hz in frequencies_hz
        s = 2.0im * pi * frequency_hz
        state_space_value = ComplexF64.(oscillatory_model.direct_term) +
            oscillatory_model.output_matrix_per_s *
            ((s * I - oscillatory_model.state_matrix_per_s) \
                oscillatory_model.input_matrix)
        @test state_space_value ≈ coupled_line_model_value(oscillatory_model, s) atol=1.0e-13
    end
    @test_throws ArgumentError coupled_line_rational_model_from_poles(
        oscillatory_poles[1:1],
        [0.05 0.01; 0.01 0.04],
        [oscillatory_residue];
        port_order=[:sending_a, :receiving_a],
        reference_impedance_ohm=fill(50.0, 2),
    )
end

@testset "coupled line realization identity and conditioning" begin
    ports = (; port_order=[:sending_a, :receiving_a], reference_impedance_ohm=[50., 50.])
    unit = Matrix{Float64}(I, 2, 2)
    model(a, b) = coupled_line_rational_model_from_poles(
        [-1., -100.], zeros(2, 2), [a * unit, b * unit]; ports...,
    )
    passive, active = model(0.1, 0.1), model(2., -200.)
    frequencies_hz = [0.1, 10 / (2pi), 10., 100.]
    certify(m) = coupled_line_passivity_certificate(m; frequencies_hz)
    @test certify(passive).continuous_passivity_passed
    @test !certify(active).continuous_passivity_passed
    @test opnorm(coupled_line_model_value(active, 10im)) > 1.96
    for change in (
        m -> copyto!(m.residue_matrices_per_s, active.residue_matrices_per_s),
        m -> reverse!(m.port_order),
        m -> (m.reference_impedance_ohm[1] += 1),
        m -> (m.state_matrix_per_s[1, 1] -= 1),
        m -> (m.direct_term[1, 1] += 1),
        m -> (m.input_matrix[1, 1] += 1),
        m -> (m.output_matrix_per_s[1, 1] += 1),
        m -> (m.poles_per_s[1] -= 1),
        m -> (m.decay_rates_per_s[1] += 1),
    )
        stale = deepcopy(passive)
        change(stale)
        @test_throws ArgumentError coupled_line_model_value(stale, 10im)
        @test_throws ArgumentError certify(stale)
    end
    one_port(A, C) = coupled_line_rational_model_from_state_space(
        A, ones(2, 1), C, zeros(1, 1); port_order=[:a], reference_impedance_ohm=[50.],
    )
    @test_throws ArgumentError one_port([-1. 1.; 0. -1.], [1. 1.])
    @test_throws ArgumentError coupled_line_model_value(
        one_port([-1. 0.; 0. -1e-20], [1. 1.]), 0.,
    )
    near = [-1. 0.; 0. -1.000000005]
    @test length(one_port(near, [0.1 0.1]).poles_per_s) == 2
    @test length(one_port(-unit, [0.1 0.1]).poles_per_s) == 1
    @test_throws ArgumentError certify(one_port(near, [4.0e8 -4.0e8]))
end

@testset "Shared transmission poles after exact cancellation" begin
    fitting = AIMORA.CoupledLineFitting
    ports = (; port_order=[:a], reference_impedance_ohm=[50.])
    canonical(p, r) = coupled_line_rational_model_from_poles(
        p, zeros(1,1), [fill(z, 1, 1) for z in r]; ports...,
    )
    state(A, b, c) = coupled_line_rational_model_from_state_space(
        A, reshape(b, :, 1), reshape(c, 1, :), zeros(1,1); ports...,
    )
    check = fitting._check_shared_poles
    @test_throws ArgumentError check(canonical([-1.,-2.], [1.,0.]))
    @test_throws ArgumentError check(canonical([-1.,-2.,-1.], [1.,1.,-1.]))
    @test check(canonical([-1.,-2.,-1.,-1.], [2.0^60,1.,1.,-2.0^60])) == 2
    @test check(canonical([-1.,prevfloat(-1.)], [1.,-1.])) == 2
    p = -2.0 + 1im
    @test check(canonical([p,conj(p)], [im,-im])) == 2
    @test_throws ArgumentError check(canonical(
        [p,conj(p),p,conj(p)], [im,-im,-im,im],
    ))
    @test check(canonical(-collect(1.:80.), ones(80))) == 80
    @test_throws ArgumentError check(canonical(-collect(1.:81.), ones(81)))
    @test_throws ArgumentError check(state(Diagonal([-1.,-1.,-2.]), ones(3), [1.,-1.,2.]))
    @test check(state(Diagonal([-1.,-1.,-2.]), ones(3), [1.,-prevfloat(1.),2.])) == 2
    @test check(state([-1. -5.;5. -1.], [1.,0.], [0.,1.])) == 2
    @test_throws ArgumentError check(state([-1. 1.;0. -2.], [1.,-1.], [0.,1.]))
    @test check(state([-1. 1.;0. -2.], [1.,1.], [1.,0.])) == 2
    @test_throws ArgumentError check(state(Diagonal(-collect(1.:81.)), ones(81), ones(81)))
    @test !fitting._simple_denominator(Rational{BigInt}[1,2,1])
end

@testset "Batched coupled_line_model_values parity and mutating-iterator consistency" begin
    model = coupled_line_rational_model_from_poles(
        [-1.0, -100.0],
        zeros(2, 2),
        [0.1 * Matrix{Float64}(I, 2, 2), 0.1 * Matrix{Float64}(I, 2, 2)];
        port_order=[:a, :b],
        reference_impedance_ohm=[50.0, 50.0],
    )
    freqs = ComplexF64[0.0im, 10.0im, 1000.0im]
    batch = AIMORA.CoupledLineFitting.coupled_line_model_values(model, freqs)
    scalar = [coupled_line_model_value(model, s) for s in freqs]
    @test length(batch) == length(scalar)
    @test all(isapprox.(batch, scalar; atol=1e-14, rtol=1e-14))

    mutating = (begin
        if s == 10.0im
            model.residue_matrices_per_s[1] .= 2.0 * Matrix{Float64}(I, 2, 2)
            model.residue_matrices_per_s[2] .= -200.0 * Matrix{Float64}(I, 2, 2)
        end
        s
    end for s in freqs)
    @test_throws ArgumentError AIMORA.CoupledLineFitting.coupled_line_model_values(model, mutating)
    @test_throws ArgumentError coupled_line_model_value(model, 10.0im)
end

