@testset "Public engineering inputs" begin
    tools = AIMORA.StudyTools
    before = AIMORA.solver_available()
    @test tools.sinusoidal_value(1/240, 1, 60) ≈ 1
    @test tools.analytic_source_value(11, 0.8, 0, 0, 0, 1, 0.5) == 0.8
    signal = tools.TabulatedSourceSignalProvider([0.,1.], hcat(zeros(10),ones(10)))
    @test tools.source_signal_values(signal,zeros(10),0.25) ≈ fill(0.25,10)
    @test tools.saturation_from_incremental_inductance(
        [0.,1.,2.,4.,8.], [0.50,0.45,0.30,0.16,0.08]).physical_checks_passed
    branch = tools.FaultSequenceBranch
    y = tools.fault_sequence_admittance_matrix(2, [branch(1,0,10.),branch(2,0,12.),branch(1,2,5.)])
    fit = tools.fit_fault_generator_equivalent(y,[2.,2.5];
        sequence_kind=:positive,frequency_hz=60.,target_x_over_r=[10.,20.])
    @test fit.physical_checks_passed
    @test fit.generator_resistance_ohm ≈ [0.350372906023,0.270277832254] rtol=1e-10
    @test AIMORA.solver_available() == before
end
