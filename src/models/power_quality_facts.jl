module PowerQualityFACTS

import SHA
using ..ConverterSystems: DetailedConverterSemiconductorParameters,
                          detailed_chopper_semiconductor_signatures
using ..SwitchDetailedVSC: ExtendedVSCParameters,
                           ExtendedVSCPlantRequest,
                           ExtendedVSCWireForm,
                           FourWireForm,
                           ThreeWireForm,
                           SeriesLFilter,
                           SynchronousPLLGridFollowing,
                           PowerDroopGridForming,
                           VirtualSynchronousGridForming,
                           validate_extended_vsc_parameters
using ..TransformerApparatus: BCTRANTerminalTier,
                              LowFrequencyTerminalTier,
                              TransformerApparatusPreparation,
                              transformer_apparatus_signature
using ..StudyCore: ModelValidityDomain,
                   ParameterProvenance,
                   SwitchingDetailed

export PowerQualityFACTSFamily,
       ThreeWireDSTATCOMSystem,
       FourWireDSTATCOMSystem,
       EnergyStorageSTATCOMSystem,
       DynamicVoltageRestorerSystem,
       UnifiedPowerQualityConditionerSystem,
       AbstractPowerQualityFACTSStudy,
       PowerQualityGridDisturbance,
       PowerQualityStorageParameters,
       PowerQualityBypassParameters,
       SwitchingDetailedDSTATCOMStudy,
       SwitchingDetailedESTATCOMStudy,
       SwitchingDetailedDVRStudy,
       SwitchingDetailedUPQCStudy,
       PowerQualityFACTSReadiness,
       PowerQualityFACTSEventRecord,
       power_quality_facts_family,
       power_quality_facts_signature,
       power_quality_facts_readiness,
       analytical_dstatcom_compensation_reference,
       analytical_estatcom_inertia_reference,
       analytical_dvr_sag_injection_reference,
       analytical_upqc_power_balance_reference

@enum PowerQualityFACTSFamily begin
    ThreeWireDSTATCOMSystem
    FourWireDSTATCOMSystem
    EnergyStorageSTATCOMSystem
    DynamicVoltageRestorerSystem
    UnifiedPowerQualityConditionerSystem
end

abstract type AbstractPowerQualityFACTSStudy end

"""
    PowerQualityGridDisturbance

Programmable balanced or unbalanced AC grid voltage sag/swell and frequency
disturbance applied to the distribution source.
"""
struct PowerQualityGridDisturbance
    start_time_s::Float64
    end_time_s::Float64
    phase_retained_pu::NTuple{3,Float64}
    frequency_step_hz::Float64
    frequency_ramp_hz_per_s::Float64

    function PowerQualityGridDisturbance(;
        start_time_s::Real=Inf,
        end_time_s::Real=Inf,
        phase_retained_pu::NTuple{3,<:Real}=(1.0, 1.0, 1.0),
        frequency_step_hz::Real=0.0,
        frequency_ramp_hz_per_s::Real=0.0,
    )
        t0 = Float64(start_time_s)
        t1 = Float64(end_time_s)
        retained = Float64.(phase_retained_pu)
        df = Float64(frequency_step_hz)
        dfdt = Float64(frequency_ramp_hz_per_s)
        (isnan(t0) || isnan(t1)) && throw(ArgumentError(
            "power-quality disturbance times must not be NaN",
        ))
        if isfinite(t0)
            t0 >= 0.0 || throw(ArgumentError(
                "power-quality disturbance start_time_s must be nonnegative",
            ))
            t1 >= t0 || throw(ArgumentError(
                "power-quality disturbance end_time_s must be >= start_time_s",
            ))
        end
        all(isfinite, retained) && all(x -> 0.05 <= x <= 2.0, retained) ||
            throw(ArgumentError(
                "phase_retained_pu entries must lie in [0.05, 2.0]",
            ))
        isfinite(df) && abs(df) <= 10.0 || throw(ArgumentError(
            "frequency_step_hz must be finite and within +/-10 Hz",
        ))
        isfinite(dfdt) && abs(dfdt) <= 200.0 || throw(ArgumentError(
            "frequency_ramp_hz_per_s must be finite and within +/-200 Hz/s",
        ))
        return new(t0, t1, retained, df, dfdt)
    end
end

"""
    PowerQualityStorageParameters

DC energy-storage pack and synthetic-inertia / frequency-droop parameters for
E-STATCOM, storage-backed DVR, and storage-backed UPQC studies. Positive pack
current discharges the battery into the converter DC bus.
"""
struct PowerQualityStorageParameters
    open_circuit_voltage_v::Float64
    internal_resistance_ohm::Float64
    capacity_ah::Float64
    initial_soc::Float64
    temperature_c::Float64
    dc_bus_inductance_h::Float64
    dc_bus_resistance_ohm::Float64
    inertia_constant_s::Float64
    damping_coefficient::Float64
    frequency_droop_w_per_hz::Float64
    active_power_reference_w::Float64
    dc_voltage_reference_v::Float64

    function PowerQualityStorageParameters(;
        open_circuit_voltage_v::Real=800.0,
        internal_resistance_ohm::Real=0.35,
        capacity_ah::Real=50.0,
        initial_soc::Real=0.60,
        temperature_c::Real=25.0,
        dc_bus_inductance_h::Real=0.5e-3,
        dc_bus_resistance_ohm::Real=0.05,
        inertia_constant_s::Real=4.0,
        damping_coefficient::Real=2.0,
        frequency_droop_w_per_hz::Real=50.0e3,
        active_power_reference_w::Real=0.0,
        dc_voltage_reference_v::Real=open_circuit_voltage_v,
    )
        vals = Float64.((
            open_circuit_voltage_v,
            internal_resistance_ohm,
            capacity_ah,
            initial_soc,
            temperature_c,
            dc_bus_inductance_h,
            dc_bus_resistance_ohm,
            inertia_constant_s,
            damping_coefficient,
            frequency_droop_w_per_hz,
            active_power_reference_w,
            dc_voltage_reference_v,
        ))
        all(isfinite, vals) || throw(ArgumentError(
            "storage parameters must be finite",
        ))
        vals[1] > 0.0 && vals[2] > 0.0 && vals[3] > 0.0 || throw(ArgumentError(
            "battery OCV, internal resistance, and capacity must be positive",
        ))
        0.05 <= vals[4] <= 0.99 || throw(ArgumentError(
            "initial_soc must lie in [0.05, 0.99]",
        ))
        -40.0 <= vals[5] <= 85.0 || throw(ArgumentError(
            "temperature_c must lie in [-40, 85] C",
        ))
        vals[6] > 0.0 && vals[7] >= 0.0 || throw(ArgumentError(
            "dc_bus_inductance_h must be positive and dc_bus_resistance_ohm nonnegative",
        ))
        vals[8] >= 0.0 && vals[9] >= 0.0 && vals[10] >= 0.0 || throw(ArgumentError(
            "inertia, damping, and frequency droop parameters must be nonnegative",
        ))
        vals[12] > 0.0 || throw(ArgumentError(
            "dc_voltage_reference_v must be positive",
        ))
        return new(vals...)
    end
end

"""
    PowerQualityBypassParameters

Series bypass protection settings for DVR and UPQC series injection branches.
"""
struct PowerQualityBypassParameters
    overcurrent_trip_a::Float64
    dc_undervoltage_trip_v::Float64
    bypass_on_conductance_s::Float64
    bypass_off_conductance_s::Float64
    forced_bypass_time_s::Float64

    function PowerQualityBypassParameters(;
        overcurrent_trip_a::Real=450.0,
        dc_undervoltage_trip_v::Real=450.0,
        bypass_on_conductance_s::Real=200.0,
        bypass_off_conductance_s::Real=1.0e-7,
        forced_bypass_time_s::Real=Inf,
    )
        oc = Float64(overcurrent_trip_a)
        uv = Float64(dc_undervoltage_trip_v)
        gon = Float64(bypass_on_conductance_s)
        goff = Float64(bypass_off_conductance_s)
        tforce = Float64(forced_bypass_time_s)
        all(isfinite, (oc, uv, gon, goff)) && oc > 0.0 && uv > 0.0 &&
            gon > goff > 0.0 || throw(ArgumentError(
                "bypass protection thresholds and conductances must be finite and positive with gon > goff",
            ))
        (!isnan(tforce) && (!isfinite(tforce) || tforce >= 0.0)) ||
            throw(ArgumentError("forced_bypass_time_s must be nonnegative or Inf"))
        return new(oc, uv, gon, goff, tforce)
    end
end

struct PowerQualityFACTSEventRecord
    time_s::Float64
    kind::Symbol
    target::Symbol
    accepted::Bool
    message::String
end

function _pq_signature_hash(parts...)
    io = IOBuffer()
    for part in parts
        println(io, repr(part))
    end
    return bytes2hex(SHA.sha256(take!(io)))
end

function _validate_pq_horizon_and_vsc(
    vsc_parameters::ExtendedVSCParameters,
    semiconductor::DetailedConverterSemiconductorParameters,
    start_time_s::Float64,
    stop_time_s::Float64,
    allowed_wire_forms::Tuple{Vararg{ExtendedVSCWireForm}},
)
    params = validate_extended_vsc_parameters(vsc_parameters)
    params.wire_form in allowed_wire_forms || throw(ArgumentError(
        "wire_form $(params.wire_form) is not admitted for this power-quality FACTS family",
    ))
    params.filter.family === SeriesLFilter || throw(ArgumentError(
        "power-quality FACTS switching studies require an explicit SeriesLFilter converter reactor",
    ))
    isfinite(start_time_s) && isfinite(stop_time_s) &&
        start_time_s >= 0.0 && stop_time_s > start_time_s || throw(ArgumentError(
            "study horizon must satisfy 0 <= start_time_s < stop_time_s",
        ))
    step = params.timestep_s
    step <= min(
        semiconductor.recovered_charge_lifetime_s,
        semiconductor.turn_off_tail_time_s,
    ) / 10.0 || throw(ArgumentError(
        "timestep_s must resolve the fastest admitted semiconductor recovery/tail time constant",
    ))
    steps = (stop_time_s - start_time_s) / step
    isapprox(steps, round(steps); atol=1.0e-9, rtol=1.0e-9) ||
        throw(ArgumentError("study horizon must be commensurate with timestep_s"))
    return params
end

function _validate_series_injection_transformer(
    transformer::TransformerApparatusPreparation,
    step_s::Float64,
    start_time_s::Float64,
)
    transformer.specification.phase_count == 3 || throw(ArgumentError(
        "series injection transformer must be explicitly three-phase",
    ))
    transformer.specification.tier in (
        LowFrequencyTerminalTier,
        BCTRANTerminalTier,
    ) || throw(ArgumentError(
        "series injection transformer requires a physical terminal-matrix transformer tier",
    ))
    length(transformer.terminal_order) == 9 || throw(DimensionMismatch(
        "series injection transformer requires 9 explicit terminals (3 converter, 3 source-side, 3 load-side)",
    ))
    transformer.effective_linear_inductance_h !== nothing || throw(ArgumentError(
        "series injection transformer must retain finite physical winding inductance",
    ))
    isapprox(transformer.specification.settings.timestep_s, step_s;
        atol=0.0, rtol=16eps(Float64)) || throw(ArgumentError(
        "series injection transformer timestep must match the converter fixed step",
    ))
    isapprox(transformer.initial_time_s, start_time_s;
        atol=0.0, rtol=16eps(Float64)) || throw(ArgumentError(
        "series injection transformer initial time must match study start_time_s",
    ))
    return transformer
end

"""
    SwitchingDetailedDSTATCOMStudy

Switching-detailed 3-wire (6-valve) or 4-wire (8-valve, 4-leg with explicit
neutral filter inductor) Distribution STATCOM connected to a balanced or
unbalanced three-phase distribution feeder.
"""
struct SwitchingDetailedDSTATCOMStudy{V,P} <: AbstractPowerQualityFACTSStudy
    identity::Symbol
    wire_form::ExtendedVSCWireForm
    vsc_parameters::V
    plant_request::P
    detailed_semiconductor::DetailedConverterSemiconductorParameters
    source_phase_peak_voltage_v::Float64
    source_resistance_ohm::Float64
    source_inductance_h::Float64
    load_resistance_ohm::NTuple{3,Float64}
    load_inductance_h::NTuple{3,Float64}
    neutral_return_resistance_ohm::Float64
    neutral_filter_resistance_ohm::Float64
    neutral_filter_inductance_h::Float64
    reactive_power_reference_var::Float64
    unbalance_compensation_gain::Float64
    neutral_current_compensation_gain::Float64
    dc_voltage_reference_v::Float64
    disturbance::PowerQualityGridDisturbance
    start_time_s::Float64
    stop_time_s::Float64
    signature_sha256::String

    function SwitchingDetailedDSTATCOMStudy(;
        identity::Symbol=:dstatcom,
        vsc_parameters::ExtendedVSCParameters,
        plant_request::ExtendedVSCPlantRequest=ExtendedVSCPlantRequest(
            available_active_power_w=vsc_parameters.rated_power_va,
        ),
        detailed_semiconductor::DetailedConverterSemiconductorParameters=
            DetailedConverterSemiconductorParameters(),
        source_phase_peak_voltage_v::Real=sqrt(2.0 / 3.0) * vsc_parameters.grid_line_line_rms_v,
        source_resistance_ohm::Real=vsc_parameters.grid_source_resistance_ohm,
        source_inductance_h::Real=0.35e-3,
        load_resistance_ohm::NTuple{3,<:Real}=(24.0, 24.0, 24.0),
        load_inductance_h::NTuple{3,<:Real}=(12.0e-3, 12.0e-3, 12.0e-3),
        neutral_return_resistance_ohm::Real=0.25,
        neutral_filter_resistance_ohm::Real=vsc_parameters.filter.converter_resistance_ohm,
        neutral_filter_inductance_h::Real=vsc_parameters.filter.converter_inductance_h,
        reactive_power_reference_var::Real=4.0e3,
        unbalance_compensation_gain::Real=1.0,
        neutral_current_compensation_gain::Real=vsc_parameters.wire_form === FourWireForm ? 1.0 : 0.0,
        dc_voltage_reference_v::Real=vsc_parameters.dc_source_voltage_v,
        disturbance::PowerQualityGridDisturbance=PowerQualityGridDisturbance(),
        start_time_s::Real=0.0,
        stop_time_s::Real=0.02,
    )
        isempty(String(identity)) && throw(ArgumentError("D-STATCOM identity must not be empty"))
        t0 = Float64(start_time_s)
        t1 = Float64(stop_time_s)
        params = _validate_pq_horizon_and_vsc(
            vsc_parameters, detailed_semiconductor, t0, t1, (ThreeWireForm, FourWireForm),
        )
        vpk = Float64(source_phase_peak_voltage_v)
        rsrc = Float64(source_resistance_ohm)
        lsrc = Float64(source_inductance_h)
        rload = Float64.(load_resistance_ohm)
        lload = Float64.(load_inductance_h)
        rret = Float64(neutral_return_resistance_ohm)
        rnf = Float64(neutral_filter_resistance_ohm)
        lnf = Float64(neutral_filter_inductance_h)
        qref = Float64(reactive_power_reference_var)
        kunb = Float64(unbalance_compensation_gain)
        kneu = Float64(neutral_current_compensation_gain)
        vdcref = Float64(dc_voltage_reference_v)
        all(isfinite, (vpk, rsrc, lsrc, rload..., lload..., rret, rnf, lnf, qref, kunb, kneu, vdcref)) ||
            throw(ArgumentError("D-STATCOM electrical parameters must be finite"))
        vpk > 0.0 && rsrc > 0.0 && lsrc > 0.0 && all(>(0.0), rload) &&
            all(>(0.0), lload) && rret > 0.0 && rnf > 0.0 && lnf > 0.0 && vdcref > 0.0 ||
            throw(ArgumentError("D-STATCOM resistances, inductances, and reference voltages must be positive"))
        0.0 <= kunb <= 2.0 && 0.0 <= kneu <= 2.0 || throw(ArgumentError(
            "D-STATCOM compensation gains must lie in [0, 2]",
        ))
        if params.wire_form === ThreeWireForm && kneu != 0.0
            throw(ArgumentError(
                "three-wire D-STATCOM has no physical neutral leg; set neutral_current_compensation_gain=0.0 or use FourWireForm",
            ))
        end
        sig = _pq_signature_hash(
            :dstatcom_v1, identity, params.wire_form, params, plant_request,
            detailed_chopper_semiconductor_signatures(detailed_semiconductor),
            vpk, rsrc, lsrc, rload, lload, rret, rnf, lnf, qref, kunb, kneu, vdcref,
            disturbance, t0, t1,
        )
        return new{typeof(params),typeof(plant_request)}(
            identity, params.wire_form, params, plant_request, detailed_semiconductor,
            vpk, rsrc, lsrc, rload, lload, rret, rnf, lnf,
            qref, kunb, kneu, vdcref, disturbance, t0, t1, sig,
        )
    end
end

"""
    SwitchingDetailedESTATCOMStudy

Switching-detailed Energy-Storage STATCOM (E-STATCOM) coupling a two-level
shunt VSC to a physical DC battery pack with dynamic state-of-charge tracking,
synthetic inertia, frequency-droop active power support, and reactive voltage
regulation in grid-following or grid-forming operation.
"""
struct SwitchingDetailedESTATCOMStudy{V,P} <: AbstractPowerQualityFACTSStudy
    identity::Symbol
    wire_form::ExtendedVSCWireForm
    vsc_parameters::V
    plant_request::P
    detailed_semiconductor::DetailedConverterSemiconductorParameters
    storage::PowerQualityStorageParameters
    grid_forming::Bool
    source_phase_peak_voltage_v::Float64
    source_resistance_ohm::Float64
    source_inductance_h::Float64
    load_resistance_ohm::Float64
    load_inductance_h::Float64
    reactive_power_reference_var::Float64
    disturbance::PowerQualityGridDisturbance
    start_time_s::Float64
    stop_time_s::Float64
    signature_sha256::String

    function SwitchingDetailedESTATCOMStudy(;
        identity::Symbol=:estatcom,
        vsc_parameters::ExtendedVSCParameters,
        plant_request::ExtendedVSCPlantRequest=ExtendedVSCPlantRequest(
            available_active_power_w=vsc_parameters.rated_power_va,
        ),
        detailed_semiconductor::DetailedConverterSemiconductorParameters=
            DetailedConverterSemiconductorParameters(),
        storage::PowerQualityStorageParameters=PowerQualityStorageParameters(
            open_circuit_voltage_v=vsc_parameters.dc_source_voltage_v,
            dc_voltage_reference_v=vsc_parameters.dc_source_voltage_v,
        ),
        grid_forming::Bool=vsc_parameters.controller.family in (
            PowerDroopGridForming, VirtualSynchronousGridForming,
        ),
        source_phase_peak_voltage_v::Real=sqrt(2.0 / 3.0) * vsc_parameters.grid_line_line_rms_v,
        source_resistance_ohm::Real=vsc_parameters.grid_source_resistance_ohm,
        source_inductance_h::Real=0.45e-3,
        load_resistance_ohm::Real=vsc_parameters.grid_load_resistance_ohm,
        load_inductance_h::Real=10.0e-3,
        reactive_power_reference_var::Real=3.0e3,
        disturbance::PowerQualityGridDisturbance=PowerQualityGridDisturbance(),
        start_time_s::Real=0.0,
        stop_time_s::Real=0.02,
    )
        isempty(String(identity)) && throw(ArgumentError("E-STATCOM identity must not be empty"))
        t0 = Float64(start_time_s)
        t1 = Float64(stop_time_s)
        params = _validate_pq_horizon_and_vsc(
            vsc_parameters, detailed_semiconductor, t0, t1, (ThreeWireForm, FourWireForm),
        )
        vpk = Float64(source_phase_peak_voltage_v)
        rsrc = Float64(source_resistance_ohm)
        lsrc = Float64(source_inductance_h)
        rload = Float64(load_resistance_ohm)
        lload = Float64(load_inductance_h)
        qref = Float64(reactive_power_reference_var)
        all(isfinite, (vpk, rsrc, lsrc, rload, lload, qref)) &&
            vpk > 0.0 && rsrc > 0.0 && lsrc > 0.0 && rload > 0.0 && lload > 0.0 ||
            throw(ArgumentError("E-STATCOM network parameters must be finite and positive"))
        sig = _pq_signature_hash(
            :estatcom_v1, identity, params.wire_form, params, plant_request,
            detailed_chopper_semiconductor_signatures(detailed_semiconductor),
            storage, grid_forming, vpk, rsrc, lsrc, rload, lload, qref,
            disturbance, t0, t1,
        )
        return new{typeof(params),typeof(plant_request)}(
            identity, params.wire_form, params, plant_request, detailed_semiconductor,
            storage, grid_forming, vpk, rsrc, lsrc, rload, lload, qref,
            disturbance, t0, t1, sig,
        )
    end
end

"""
    SwitchingDetailedDVRStudy

Switching-detailed Dynamic Voltage Restorer (DVR) with a three-phase series
injection transformer, converter filter, DC energy storage (or self-supported
DC link), bypass protection switch, and programmable voltage sag/swell events.
"""
struct SwitchingDetailedDVRStudy{V,P,T} <: AbstractPowerQualityFACTSStudy
    identity::Symbol
    vsc_parameters::V
    plant_request::P
    injection_transformer::T
    detailed_semiconductor::DetailedConverterSemiconductorParameters
    storage::Union{Nothing,PowerQualityStorageParameters}
    bypass::PowerQualityBypassParameters
    source_phase_peak_voltage_v::Float64
    source_resistance_ohm::Float64
    source_inductance_h::Float64
    load_resistance_ohm::NTuple{3,Float64}
    load_inductance_h::NTuple{3,Float64}
    filter_capacitance_f::Float64
    filter_damping_resistance_ohm::Float64
    injection_gain::Float64
    disturbance::PowerQualityGridDisturbance
    start_time_s::Float64
    stop_time_s::Float64
    signature_sha256::String

    function SwitchingDetailedDVRStudy(;
        identity::Symbol=:dvr,
        vsc_parameters::ExtendedVSCParameters,
        plant_request::ExtendedVSCPlantRequest=ExtendedVSCPlantRequest(
            available_active_power_w=vsc_parameters.rated_power_va,
        ),
        injection_transformer::TransformerApparatusPreparation,
        detailed_semiconductor::DetailedConverterSemiconductorParameters=
            DetailedConverterSemiconductorParameters(),
        storage::Union{Nothing,PowerQualityStorageParameters}=PowerQualityStorageParameters(
            open_circuit_voltage_v=vsc_parameters.dc_source_voltage_v,
            dc_voltage_reference_v=vsc_parameters.dc_source_voltage_v,
        ),
        bypass::PowerQualityBypassParameters=PowerQualityBypassParameters(),
        source_phase_peak_voltage_v::Real=sqrt(2.0 / 3.0) * vsc_parameters.grid_line_line_rms_v,
        source_resistance_ohm::Real=vsc_parameters.grid_source_resistance_ohm,
        source_inductance_h::Real=0.30e-3,
        load_resistance_ohm::NTuple{3,<:Real}=(28.0, 28.0, 28.0),
        load_inductance_h::NTuple{3,<:Real}=(10.0e-3, 10.0e-3, 10.0e-3),
        filter_capacitance_f::Real=25.0e-6,
        filter_damping_resistance_ohm::Real=1.5,
        injection_gain::Real=1.0,
        disturbance::PowerQualityGridDisturbance=PowerQualityGridDisturbance(
            start_time_s=0.002, end_time_s=0.015, phase_retained_pu=(0.70, 0.70, 0.70),
        ),
        start_time_s::Real=0.0,
        stop_time_s::Real=0.02,
    )
        isempty(String(identity)) && throw(ArgumentError("DVR identity must not be empty"))
        t0 = Float64(start_time_s)
        t1 = Float64(stop_time_s)
        params = _validate_pq_horizon_and_vsc(
            vsc_parameters, detailed_semiconductor, t0, t1, (ThreeWireForm,),
        )
        _validate_series_injection_transformer(injection_transformer, params.timestep_s, t0)
        vpk = Float64(source_phase_peak_voltage_v)
        rsrc = Float64(source_resistance_ohm)
        lsrc = Float64(source_inductance_h)
        rload = Float64.(load_resistance_ohm)
        lload = Float64.(load_inductance_h)
        cf = Float64(filter_capacitance_f)
        rdf = Float64(filter_damping_resistance_ohm)
        kinj = Float64(injection_gain)
        all(isfinite, (vpk, rsrc, lsrc, rload..., lload..., cf, rdf, kinj)) &&
            vpk > 0.0 && rsrc > 0.0 && lsrc > 0.0 && all(>(0.0), rload) &&
            all(>(0.0), lload) && cf > 0.0 && rdf > 0.0 && 0.0 <= kinj <= 1.5 ||
            throw(ArgumentError("DVR electrical parameters must be finite and positive"))
        sig = _pq_signature_hash(
            :dvr_v1, identity, params, plant_request,
            transformer_apparatus_signature(injection_transformer.specification),
            injection_transformer.preparation_signature_sha256,
            detailed_chopper_semiconductor_signatures(detailed_semiconductor),
            storage, bypass, vpk, rsrc, lsrc, rload, lload, cf, rdf, kinj,
            disturbance, t0, t1,
        )
        return new{typeof(params),typeof(plant_request),typeof(injection_transformer)}(
            identity, params, plant_request, injection_transformer, detailed_semiconductor,
            storage, bypass, vpk, rsrc, lsrc, rload, lload, cf, rdf, kinj,
            disturbance, t0, t1, sig,
        )
    end
end

"""
    SwitchingDetailedUPQCStudy

Switching-detailed Unified Power Quality Conditioner (UPQC) combining a shunt
VSC (PCC current/reactive/DC-link control) and a series VSC (load voltage
sag/swell restoration through a 9-terminal series injection transformer) on a
single coupled physical DC link.
"""
struct SwitchingDetailedUPQCStudy{V,P,T} <: AbstractPowerQualityFACTSStudy
    identity::Symbol
    shunt_vsc_parameters::V
    series_vsc_parameters::V
    shunt_plant_request::P
    series_plant_request::P
    injection_transformer::T
    detailed_semiconductor::DetailedConverterSemiconductorParameters
    storage::Union{Nothing,PowerQualityStorageParameters}
    bypass::PowerQualityBypassParameters
    shared_dc_capacitance_f::Float64
    dc_voltage_reference_v::Float64
    reactive_power_reference_var::Float64
    source_phase_peak_voltage_v::Float64
    source_resistance_ohm::Float64
    source_inductance_h::Float64
    load_resistance_ohm::NTuple{3,Float64}
    load_inductance_h::NTuple{3,Float64}
    series_filter_capacitance_f::Float64
    series_filter_damping_resistance_ohm::Float64
    disturbance::PowerQualityGridDisturbance
    start_time_s::Float64
    stop_time_s::Float64
    signature_sha256::String

    function SwitchingDetailedUPQCStudy(;
        identity::Symbol=:upqc,
        shunt_vsc_parameters::ExtendedVSCParameters,
        series_vsc_parameters::ExtendedVSCParameters=shunt_vsc_parameters,
        shunt_plant_request::ExtendedVSCPlantRequest=ExtendedVSCPlantRequest(
            available_active_power_w=shunt_vsc_parameters.rated_power_va,
        ),
        series_plant_request::ExtendedVSCPlantRequest=ExtendedVSCPlantRequest(
            available_active_power_w=series_vsc_parameters.rated_power_va,
        ),
        injection_transformer::TransformerApparatusPreparation,
        detailed_semiconductor::DetailedConverterSemiconductorParameters=
            DetailedConverterSemiconductorParameters(),
        storage::Union{Nothing,PowerQualityStorageParameters}=nothing,
        bypass::PowerQualityBypassParameters=PowerQualityBypassParameters(),
        shared_dc_capacitance_f::Real=shunt_vsc_parameters.dc_link_capacitance_f +
            series_vsc_parameters.dc_link_capacitance_f,
        dc_voltage_reference_v::Real=shunt_vsc_parameters.dc_source_voltage_v,
        reactive_power_reference_var::Real=3.0e3,
        source_phase_peak_voltage_v::Real=sqrt(2.0 / 3.0) * shunt_vsc_parameters.grid_line_line_rms_v,
        source_resistance_ohm::Real=shunt_vsc_parameters.grid_source_resistance_ohm,
        source_inductance_h::Real=0.30e-3,
        load_resistance_ohm::NTuple{3,<:Real}=(26.0, 26.0, 26.0),
        load_inductance_h::NTuple{3,<:Real}=(10.0e-3, 10.0e-3, 10.0e-3),
        series_filter_capacitance_f::Real=25.0e-6,
        series_filter_damping_resistance_ohm::Real=1.5,
        disturbance::PowerQualityGridDisturbance=PowerQualityGridDisturbance(
            start_time_s=0.002, end_time_s=0.015, phase_retained_pu=(0.75, 0.75, 0.75),
        ),
        start_time_s::Real=0.0,
        stop_time_s::Real=0.02,
    )
        isempty(String(identity)) && throw(ArgumentError("UPQC identity must not be empty"))
        t0 = Float64(start_time_s)
        t1 = Float64(stop_time_s)
        p_sh = _validate_pq_horizon_and_vsc(
            shunt_vsc_parameters, detailed_semiconductor, t0, t1, (ThreeWireForm,),
        )
        p_se = _validate_pq_horizon_and_vsc(
            series_vsc_parameters, detailed_semiconductor, t0, t1, (ThreeWireForm,),
        )
        isapprox(p_sh.timestep_s, p_se.timestep_s; atol=0.0, rtol=16eps(Float64)) &&
            isapprox(p_sh.frequency_hz, p_se.frequency_hz; atol=0.0, rtol=16eps(Float64)) ||
            throw(ArgumentError("UPQC shunt and series VSC timesteps and frequencies must agree"))
        _validate_series_injection_transformer(injection_transformer, p_sh.timestep_s, t0)
        cdc = Float64(shared_dc_capacitance_f)
        vdcref = Float64(dc_voltage_reference_v)
        qref = Float64(reactive_power_reference_var)
        vpk = Float64(source_phase_peak_voltage_v)
        rsrc = Float64(source_resistance_ohm)
        lsrc = Float64(source_inductance_h)
        rload = Float64.(load_resistance_ohm)
        lload = Float64.(load_inductance_h)
        cf = Float64(series_filter_capacitance_f)
        rdf = Float64(series_filter_damping_resistance_ohm)
        all(isfinite, (cdc, vdcref, qref, vpk, rsrc, lsrc, rload..., lload..., cf, rdf)) &&
            cdc > 0.0 && vdcref > 0.0 && vpk > 0.0 && rsrc > 0.0 && lsrc > 0.0 &&
            all(>(0.0), rload) && all(>(0.0), lload) && cf > 0.0 && rdf > 0.0 ||
            throw(ArgumentError("UPQC electrical parameters must be finite and positive"))
        sig = _pq_signature_hash(
            :upqc_v1, identity, p_sh, p_se, shunt_plant_request, series_plant_request,
            transformer_apparatus_signature(injection_transformer.specification),
            injection_transformer.preparation_signature_sha256,
            detailed_chopper_semiconductor_signatures(detailed_semiconductor),
            storage, bypass, cdc, vdcref, qref, vpk, rsrc, lsrc, rload, lload, cf, rdf,
            disturbance, t0, t1,
        )
        return new{typeof(p_sh),typeof(shunt_plant_request),typeof(injection_transformer)}(
            identity, p_sh, p_se, shunt_plant_request, series_plant_request,
            injection_transformer, detailed_semiconductor, storage, bypass,
            cdc, vdcref, qref, vpk, rsrc, lsrc, rload, lload, cf, rdf,
            disturbance, t0, t1, sig,
        )
    end
end

power_quality_facts_family(s::SwitchingDetailedDSTATCOMStudy) =
    s.wire_form === FourWireForm ? FourWireDSTATCOMSystem : ThreeWireDSTATCOMSystem
power_quality_facts_family(::SwitchingDetailedESTATCOMStudy) = EnergyStorageSTATCOMSystem
power_quality_facts_family(::SwitchingDetailedDVRStudy) = DynamicVoltageRestorerSystem
power_quality_facts_family(::SwitchingDetailedUPQCStudy) = UnifiedPowerQualityConditionerSystem

power_quality_facts_signature(s::AbstractPowerQualityFACTSStudy) = s.signature_sha256

struct PowerQualityFACTSReadiness
    family::PowerQualityFACTSFamily
    ready::Bool
    solver_required::Bool
    wire_form::ExtendedVSCWireForm
    valve_count::Int
    timestep_s::Float64
    horizon_s::Float64
    signature_sha256::String
    issues::Vector{String}
end

function power_quality_facts_readiness(study::AbstractPowerQualityFACTSStudy)
    fam = power_quality_facts_family(study)
    wf = study isa Union{SwitchingDetailedDSTATCOMStudy,SwitchingDetailedESTATCOMStudy} ?
        study.wire_form : ThreeWireForm
    valves = if study isa SwitchingDetailedUPQCStudy
        24 # two 3-leg bridges (6 controlled + 6 diode each)
    elseif wf === FourWireForm
        16 # 4-leg bridge (8 controlled + 8 diode)
    else
        12 # 3-leg bridge (6 controlled + 6 diode)
    end
    step = study isa SwitchingDetailedUPQCStudy ?
        study.shunt_vsc_parameters.timestep_s : study.vsc_parameters.timestep_s
    return PowerQualityFACTSReadiness(
        fam,
        true,
        true,
        wf,
        valves,
        step,
        study.stop_time_s - study.start_time_s,
        study.signature_sha256,
        String[],
    )
end

# ---------------------------------------------------------------------------
# Solver-free independent analytical reference equations (SI units)
# ---------------------------------------------------------------------------

"""
    analytical_dstatcom_compensation_reference(study)

Independent solver-free symmetrical-component and reactive-power reference for
3-wire and 4-wire D-STATCOM operation. Computes exact per-phase load currents,
sequence components `(I0, I1, I2)`, uncompensated neutral return current, and
expected compensated source neutral current.
"""
function analytical_dstatcom_compensation_reference(study::SwitchingDetailedDSTATCOMStudy)
    omega = 2.0 * pi * study.vsc_parameters.frequency_hz
    a_op = cis(2.0 * pi / 3.0)
    v_rms = study.source_phase_peak_voltage_v / sqrt(2.0)
    V_abc = (v_rms * cis(0.0), v_rms * cis(-2.0 * pi / 3.0), v_rms * cis(2.0 * pi / 3.0))
    Z_src = complex(study.source_resistance_ohm, omega * study.source_inductance_h)
    I_load = ntuple(3) do p
        Z_load = complex(study.load_resistance_ohm[p], omega * study.load_inductance_h[p])
        V_abc[p] / (Z_src + Z_load)
    end
    I_zero = (I_load[1] + I_load[2] + I_load[3]) / 3.0
    I_pos = (I_load[1] + a_op * I_load[2] + a_op^2 * I_load[3]) / 3.0
    I_neg = (I_load[1] + a_op^2 * I_load[2] + a_op * I_load[3]) / 3.0
    I_neutral_uncomp = I_load[1] + I_load[2] + I_load[3]
    k_n = study.wire_form === FourWireForm ? clamp(study.neutral_current_compensation_gain, 0.0, 1.0) : 0.0
    I_neutral_comp = (1.0 - k_n) * I_neutral_uncomp
    S_load = sum(V_abc[p] * conj(I_load[p]) for p in 1:3)
    return (
        phase_load_currents_rms_a=I_load,
        positive_sequence_current_a=I_pos,
        negative_sequence_current_a=I_neg,
        zero_sequence_current_a=I_zero,
        uncompensated_neutral_current_rms_a=abs(I_neutral_uncomp),
        compensated_neutral_current_rms_a=abs(I_neutral_comp),
        neutral_reduction_ratio=abs(I_neutral_uncomp) > 1.0e-12 ?
            1.0 - abs(I_neutral_comp) / abs(I_neutral_uncomp) : 0.0,
        load_active_power_w=real(S_load),
        load_reactive_power_var=imag(S_load),
        compensated_source_reactive_power_var=imag(S_load) - study.reactive_power_reference_var,
    )
end

"""
    analytical_estatcom_inertia_reference(study; df_hz, dfdt_hz_per_s)

Independent solver-free synthetic inertia, frequency-droop, battery terminal
current, and state-of-charge rate reference for an E-STATCOM.
"""
function analytical_estatcom_inertia_reference(
    study::SwitchingDetailedESTATCOMStudy;
    df_hz::Real=study.disturbance.frequency_step_hz,
    dfdt_hz_per_s::Real=study.disturbance.frequency_ramp_hz_per_s,
)
    st = study.storage
    f0 = study.vsc_parameters.frequency_hz
    sbase = study.vsc_parameters.rated_power_va
    p_inertia = -2.0 * st.inertia_constant_s * sbase * (Float64(dfdt_hz_per_s) / f0)
    p_droop = -st.frequency_droop_w_per_hz * Float64(df_hz)
    p_total = clamp(
        st.active_power_reference_w + p_inertia + p_droop,
        -sbase,
        sbase,
    )
    r_tot = st.internal_resistance_ohm + st.dc_bus_resistance_ohm
    voc = st.open_circuit_voltage_v
    disc = max(voc^2 - 4.0 * r_tot * p_total, 0.0)
    i_batt = (voc - sqrt(disc)) / (2.0 * r_tot)
    v_dc = voc - r_tot * i_batt
    dsoc_dt = -i_batt / (3600.0 * st.capacity_ah)
    return (
        inertia_power_w=p_inertia,
        droop_power_w=p_droop,
        total_active_power_w=p_total,
        battery_current_a=i_batt,
        dc_bus_voltage_v=v_dc,
        soc_rate_per_s=dsoc_dt,
    )
end

"""
    analytical_dvr_sag_injection_reference(study)

Independent solver-free phasor series-voltage injection reference for balanced
and unbalanced voltage sags or swells.
"""
function analytical_dvr_sag_injection_reference(study::SwitchingDetailedDVRStudy)
    omega = 2.0 * pi * study.vsc_parameters.frequency_hz
    v_rms = study.source_phase_peak_voltage_v / sqrt(2.0)
    V_ref = (v_rms * cis(0.0), v_rms * cis(-2.0 * pi / 3.0), v_rms * cis(2.0 * pi / 3.0))
    V_sag = ntuple(p -> study.disturbance.phase_retained_pu[p] * V_ref[p], 3)
    V_inj = ntuple(p -> study.injection_gain * (V_ref[p] - V_sag[p]), 3)
    I_load = ntuple(p -> V_ref[p] / complex(study.load_resistance_ohm[p], omega * study.load_inductance_h[p]), 3)
    S_inj = sum(V_inj[p] * conj(I_load[p]) for p in 1:3)
    peak_load_current = maximum(p -> sqrt(2.0) * abs(I_load[p]), 1:3)
    return (
        reference_phase_voltage_rms_v=V_ref,
        sag_phase_voltage_rms_v=V_sag,
        injected_phase_voltage_rms_v=V_inj,
        injected_voltage_magnitude_rms_v=map(abs, V_inj),
        injected_active_power_w=real(S_inj),
        injected_reactive_power_var=imag(S_inj),
        injected_apparent_power_va=abs(S_inj),
        expected_peak_load_current_a=peak_load_current,
        bypass_margin_a=study.bypass.overcurrent_trip_a - peak_load_current,
    )
end

"""
    analytical_upqc_power_balance_reference(study)

Independent solver-free coupled shunt/series active power transfer and voltage
restoration reference across the shared UPQC DC link.
"""
function analytical_upqc_power_balance_reference(study::SwitchingDetailedUPQCStudy)
    omega = 2.0 * pi * study.shunt_vsc_parameters.frequency_hz
    v_rms = study.source_phase_peak_voltage_v / sqrt(2.0)
    V_ref = (v_rms * cis(0.0), v_rms * cis(-2.0 * pi / 3.0), v_rms * cis(2.0 * pi / 3.0))
    V_sag = ntuple(p -> study.disturbance.phase_retained_pu[p] * V_ref[p], 3)
    V_inj = ntuple(p -> V_ref[p] - V_sag[p], 3)
    I_load = ntuple(p -> V_ref[p] / complex(study.load_resistance_ohm[p], omega * study.load_inductance_h[p]), 3)
    S_load = sum(V_ref[p] * conj(I_load[p]) for p in 1:3)
    S_series = sum(V_inj[p] * conj(I_load[p]) for p in 1:3)
    # In steady coupled UPQC operation, shunt draws P_series from AC source into the shared DC link
    P_shunt_from_ac = real(S_series)
    Q_shunt_injected = study.reactive_power_reference_var
    return (
        load_active_power_w=real(S_load),
        load_reactive_power_var=imag(S_load),
        series_injected_voltage_rms_v=map(abs, V_inj),
        series_active_power_w=real(S_series),
        series_reactive_power_var=imag(S_series),
        required_shunt_dc_replenishment_w=P_shunt_from_ac,
        compensated_source_reactive_power_var=imag(S_load) - Q_shunt_injected,
    )
end

end
