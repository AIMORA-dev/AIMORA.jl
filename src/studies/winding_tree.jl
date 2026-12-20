export PhaseTransformer, WindingTree

const WINDING_TREE_CONTRACT = v"0.1.0"

"""Three independent ideal coil pairs with a coupled secondary series impedance.

Use ABC positive rotation, exp(+jωt), RMS line-to-line ratings in volts,
and an explicit symmetric ABC leakage matrix in ohms referred to the secondary
coils at the declared frequency. YNyn0 connects both local neutrals. Dyn11
and Dyn1 use only the three primary phases. The two sides are galvanically
isolated. A receiving neutral must have a :solid bond or a matching :impedance
NeutralGround. No magnetizing, saturation, thermal or tap model is inferred.
"""
struct PhaseTransformer
    id::String
    from_bus::String
    to_bus::String
    vector_group::Symbol
    primary_v_ll::Float64
    secondary_v_ll::Float64
    frequency_hz::Float64
    leakage_ohm::Matrix{ComplexF64}
    receiving_neutral::Symbol
    function PhaseTransformer(id,from_bus,to_bus,group,primary,secondary,frequency,z,bond)
        any(x->x isa Bool,(primary,secondary,frequency)) &&
            throw(ArgumentError("Require numeric ratings and frequency"))
        new(id,from_bus,to_bus,group,primary,secondary,frequency,z,bond)
    end
end

"""The spans and transformers together form one directed radial feeder.
Use an empty typed span vector for loads at a secondary bus without a line.
The transformer ports are .primary and .secondary. A solid secondary reference
also has a .bond terminal carrying the signed current into earth.
"""
struct WindingTree{T}
    tree::ConductorTree{T}
    transformers::Vector{PhaseTransformer}
end
network_case(c::WindingTree) = c.tree
signature(c::WindingTree) = AIMORA.PhysicalParameters.digest((
    :winding_tree,WINDING_TREE_CONTRACT,signature(c.tree),c.transformers))
function validate_case(c::WindingTree)
    isempty(c.transformers) && return [Diagnostic(:missing_transformer,c.tree.revision,
        "Require an explicit winding connection")]
    validate_tree(c.tree;four_wire=false,transformers=c.transformers)
end
