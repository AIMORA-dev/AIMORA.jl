using Test
using AIMORA

const HS = AIMORA.HarmonicStudy

@testset "Harmonic load flow, frequency scan, resonance & passive filter design contract" begin
    buses = [HS.HarmonicBusSpec("PCC", 13.8), HS.HarmonicBusSpec("LOAD", 13.8)]
    srcs = [HS.HarmonicSourceSpec("GRID", "PCC"; r1_pu = 0.005, x1_pu = 0.05)]
    lines = [HS.HarmonicLineSpec("L1", "PCC", "LOAD"; r1_pu = 0.01, x1_pu = 0.06, b1_pu = 0.002)]
    caps = [HS.HarmonicShuntCapacitorSpec("CAP1", "LOAD"; q_pu = 0.25)]
    injs = [HS.HarmonicCurrentInjectorSpec("VFD1", "LOAD"; preset = :six_pulse_vfd, i1_mag_pu = 0.15)]
    case = HS.HarmonicStudyCase(name = "unit_harmonic", fundamental_hz = 60.0, base_mva = 100.0,
        buses = buses, sources = srcs, lines = lines, capacitors = caps, injectors = injs)
    @test !isempty(HS.harmonic_study_signature(case))
    @test_throws ArgumentError HS.HarmonicShuntCapacitorSpec("BAD", "LOAD"; q_pu = -0.1)

    res = HS.run_harmonic_analysis(case)
    scan = HS.run_frequency_scan(case, "LOAD"; orders = collect(1.0:0.5:15.0))
    fdes = HS.design_passive_filter(bus_id = "LOAD", filter_type = :c_type, nominal_kv = 13.8,
        base_mva = 100.0, fundamental_hz = 60.0, q_mvar = 10.0, target_order = 5.0)
    if AIMORA.active_solver_backend() === nothing
        @test res isa AIMORA.SolverUnavailableResult
        @test res.required_capability == :harmonic_analysis
        @test scan isa AIMORA.SolverUnavailableResult
        @test fdes isa AIMORA.SolverUnavailableResult
    else
        @test res isa HS.HarmonicResult
        @test HS.validate_harmonic_result(res)
        @test res.standard.method_family == :harmonic_analysis
        @test res.max_thd_v_pct > 0.0
        @test scan isa HS.FrequencyScanResult
        @test !isempty(scan.parallel_resonances)
        @test fdes isa HS.PassiveFilterDesign
        @test abs(fdes.fundamental_loss_mw) < 1e-12
    end
end
