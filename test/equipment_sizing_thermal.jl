using Test
using AIMORA

const SIZ = AIMORA.EquipmentSizingThermalStudy

@testset "Equipment Sizing & Thermal Aging (IEC 60287 / IEC 60949 / IEEE C57.91) contract" begin
    catalogue = [
        SIZ.CableCandidateSpec("Cu_95_XLPE"; area_mm2 = 95.0, material = :copper, insulation = :xlpe, r_dc_20_ohm_per_km = 0.193, x_ohm_per_km = 0.085, cost_per_km = 45000.0),
        SIZ.CableCandidateSpec("Cu_185_XLPE"; area_mm2 = 185.0, material = :copper, insulation = :xlpe, r_dc_20_ohm_per_km = 0.0991, x_ohm_per_km = 0.080, cost_per_km = 78000.0),
        SIZ.CableCandidateSpec("Cu_300_XLPE"; area_mm2 = 300.0, material = :copper, insulation = :xlpe, r_dc_20_ohm_per_km = 0.0601, x_ohm_per_km = 0.075, cost_per_km = 120000.0),
    ]
    c_case = SIZ.CableSizingCase(;
        name = "unit_11kv_feeder",
        voltage_ll_kv = 11.0,
        load_current_a = 300.0,
        power_factor = 0.90,
        length_km = 0.80,
        ambient_temp_c = 20.0,
        grouping_derating_factor = 0.85,
        max_voltage_drop_pct = 2.0,
        fault_current_ka = 16.0,
        fault_clearing_time_s = 0.50,
        max_parallel_runs = 2,
        catalogue = catalogue,
    )
    @test !isempty(SIZ.cable_sizing_signature(c_case))

    xf = SIZ.TransformerThermalSpec("TX_25MVA"; rated_mva = 25.0, cooling_mode = :onan)
    t_case = SIZ.TransformerLoadCycleCase(;
        name = "unit_24h_cycle",
        transformer = xf,
        dt_hr = 1.0,
        load_mva_profile = fill(25.0, 24),
        ambient_temp_c_profile = fill(30.0, 24),
    )
    @test !isempty(SIZ.transformer_thermal_signature(t_case))

    c_res = SIZ.run_cable_sizing(c_case)
    t_res = SIZ.run_transformer_thermal(t_case)
    if AIMORA.active_solver_backend() === nothing
        @test c_res isa AIMORA.SolverUnavailableResult
        @test c_res.required_capability == :equipment_sizing_thermal
        @test t_res isa AIMORA.SolverUnavailableResult
        @test t_res.required_capability == :equipment_sizing_thermal
    else
        @test c_res isa SIZ.CableSizingResult && c_res.converged
        @test SIZ.validate_cable_sizing_result(c_res)
        @test c_res.selected_min_area !== nothing && c_res.selected_min_area.feasible
        @test c_res.standard.method_family == :equipment_sizing

        @test t_res isa SIZ.ThermalStateResult && t_res.converged
        @test SIZ.validate_thermal_state_result(t_res)
        @test t_res.standard.method_family == :thermal_aging
        @test abs(t_res.peak_hot_spot_c - 110.0) < 1e-6
        @test abs(t_res.equivalent_aging_factor_feqa - 1.0) < 1e-6
    end
end
