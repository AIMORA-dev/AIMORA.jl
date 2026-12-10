module FACTSLCCSystems

using SHA
using ..ConverterSystems: DetailedConverterSemiconductorParameters
using ..ConverterSystems: detailed_chopper_semiconductor_signatures
using ..SwitchDetailedVSC: ExtendedVSCParameters,
                           ExtendedVSCPlantRequest,
                           SeriesLFilter,
                           ThreeWireForm,
                           validate_extended_vsc_parameters
using ..TransformerApparatus: BCTRANTerminalTier,
                              LowFrequencyTerminalTier,
                              TransformerApparatusPreparation,
                              transformer_terminal_current_cutset,
                              transformer_apparatus_signature
using ..CoupledLineRuntime: CoupledLineRuntimePreparation
using ..StudyCore: ModelValidityDomain,
                   ParameterProvenance,
                   PhysicalModelParameter,
                   SwitchingDetailed

include(joinpath(@__DIR__, "facts_lcc_hvdc", "contracts.jl"))
include(joinpath(@__DIR__, "facts_lcc_hvdc", "equations.jl"))
include(joinpath(@__DIR__, "facts_lcc_hvdc", "shunt_compensators.jl"))
include(joinpath(@__DIR__, "facts_lcc_hvdc", "series_compensators.jl"))
include(joinpath(@__DIR__, "facts_lcc_hvdc", "phase_shifters.jl"))
include(joinpath(@__DIR__, "facts_lcc_hvdc", "vsc_facts.jl"))
include(joinpath(@__DIR__, "facts_lcc_hvdc", "multi_vsc_facts.jl"))
include(joinpath(@__DIR__, "facts_lcc_hvdc", "lcc_hvdc.jl"))
include(joinpath(@__DIR__, "facts_lcc_hvdc", "results.jl"))

end
