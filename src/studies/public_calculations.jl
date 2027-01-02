module StudyTools
using LinearAlgebra

include("../models/generator_modal_branch.jl")
include("../models/source_values.jl")
include("../models/analytic_source_value.jl")
include("../models/nonlinear/zno_current.jl")
include("../models/nonlinear/preprocessing.jl")
include("emt/signal_interpolation.jl")
include("emt/fault_fitting.jl")

end

@doc """
    AIMORA.StudyTools

Standalone input calculations for public engineering examples. These operations
do not dispatch network studies. Use their numeric outputs as input data.
The types here are local to this namespace and are not runtime model objects.
""" StudyTools
