using Test
using AIMORA

const RMC = AIMORA.RenewableMicrogridComplianceStudy

@testset "PV/BESS Plant, Microgrid Transitions & IEEE 1547-2018 DER Compliance contract" begin
    pv = RMC.PVArrayEvalCase(;
        module_spec = RMC.PVModuleSpec("M60"; n_modules_series = 10, n_strings_parallel = 2, inverter_ac_limit_w = 5500.0),
        irradiance_w_per_m2 = 1000.0, cell_temp_c = 25.0,
    )
    bess = RMC.BESSCycleCase(;
        bess = RMC.BESSPlantSpec("B1"),
        dt_s = 60.0, p_cmd_w_profile = fill(400e3, 30), soc_init = 0.60,
    )
    mg = RMC.MicrogridTransitionCase(;
        gfm_units = [RMC.MicrogridGFMSpec("GFM1"; p_rated_mw = 2.0, p_set_mw = 1.0)],
        p_load_critical_mw = 1.4, p_load_sheddable_mw = 0.0, t_island_s = 0.5, t_resync_cmd_s = 4.0, t_end_s = 5.0,
    )
    ts = collect(0.0:0.1:2.0)
    der = RMC.DERComplianceTraceCase(;
        category = :category_iii, times_s = ts, v_pu = fill(1.0, length(ts)),
        f_hz = fill(60.0, length(ts)), p_pu = fill(1.0, length(ts)),
        q_pu = fill(0.0, length(ts)), connected = trues(length(ts)),
    )

    r_pv = RMC.run_pv_source_eval(pv)
    r_bess = RMC.run_bess_plant_cycle(bess)
    r_mg = RMC.run_microgrid_transition(mg)
    r_der = RMC.run_der_compliance_screen(der)
    if AIMORA.active_solver_backend() === nothing
        @test r_pv isa AIMORA.SolverUnavailableResult && r_pv.required_capability == :renewable_microgrid_compliance
        @test r_bess isa AIMORA.SolverUnavailableResult && r_bess.required_capability == :renewable_microgrid_compliance
        @test r_mg isa AIMORA.SolverUnavailableResult && r_mg.required_capability == :renewable_microgrid_compliance
        @test r_der isa AIMORA.SolverUnavailableResult && r_der.required_capability == :renewable_microgrid_compliance
    else
        @test r_pv isa RMC.PVArrayResult && r_pv.converged && r_pv.p_mpp_dc_w > 5000.0 && r_pv.max_diode_residual_a < 1e-11
        @test r_bess isa RMC.BESSPlantResult && r_bess.converged && r_bess.soc[end] < 0.60 && r_bess.peak_temp_c > 25.0
        @test r_mg isa RMC.MicrogridTransitionResult && r_mg.converged && r_mg.resync_succeeded
        @test r_der isa RMC.DERComplianceResult && r_der.converged && r_der.all_clauses_passed
    end
end
