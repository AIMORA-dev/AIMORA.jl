"""Machine-readable failure for standalone and project calculation requests."""
struct CalculationError <: Exception
    code::Symbol
    key::Symbol
    detail::String
end
Base.showerror(io::IO,e::CalculationError) = print(io,e.code," [",e.key,"] ",e.detail)
reject(code,key,detail) = throw(CalculationError(code,key,detail))

function unique_keys(entries)
    result = Dict{Symbol,Any}()
    for entry in (entries isa NamedTuple ? pairs(entries) : entries)
        entry isa Pair && first(entry) isa Symbol || reject(:invalid_input,:fields,"expected symbol pairs")
        k,v=entry
        haskey(result,k) && reject(:duplicate,k,"send each input once")
        result[k]=v
    end
    result
end
function checked_inputs(entries)
    result=Dict{Symbol,Input}()
    for (k,v) in unique_keys(entries)
        v isa Input || reject(:invalid_input,k,"expected a physical input")
        result[k]=v
    end
    result
end

"""Re-read current and locks from the authoritative project transaction on both preview and apply."""
function preview_ac(asset,revision,baseline::Calculation,updates,requested;
                    current_signature,qsign=:unknown)
    current_signature==baseline.signature || reject(:stale,:revision,"baseline no longer current")
    original=Dict(pairs(baseline.inputs))
    checked=try
        ac(asset,revision,original,();qsign)
    catch e
        e isa ArgumentError || rethrow()
        reject(:invalid_input,:baseline,sprint(showerror,e))
    end
    checked.signature==baseline.signature || reject(:stale,:revision,"wrong asset, method or revision")
    for (k,v) in checked_inputs(updates)
        if haskey(original,k) && original[k].locked
            isequal(v,original[k]) || reject(:locked,k,"change the lock explicitly before editing")
        end
        original[k]=v
    end
    try
        ac(asset,revision,original,requested;qsign)
    catch e
        e isa ArgumentError || rethrow()
        reject(:invalid_input,:equations,sprint(showerror,e))
    end
end

function branch_outputs(x::PF.Cable,base,kv,f)
    rl=series_rl(x,f)
    ((:impedance,series_ohm(x),:ohm,"(R'+jX') length / circuits",
        (:r_ohm_km,:x_ohm_km,:length_km,:circuits,:temperature_c,:frequency_hz)),
     (:per_unit,series_pu(x,base,kv),:pu,"Z S_base / V_LL²",(:impedance,:base_mva,:kv_ll)),
     (:inductance,rl.l_h,:H,"Im(Z)/(2π f)",(:impedance,:frequency_hz)))
end

function branch_outputs(x::PF.Transformer,base,kv,f)
    ((:leakage,leakage_pu(x),:pu,"r=P_loss/(1000 S_test), x=√(uk²-r²)",
        (:loss_kw,:test_mva,:uk_ratio,:test_temperature_c,:frequency_hz,:tap_side,:tap_ratio,:vector_group)),
     (:per_unit,series_pu(x,base,kv),:pu,"Z_test S_base/S_test on matched winding bases",
        (:leakage,:base_mva,:kv_ll,:hv_kv,:lv_kv)))
end

"""Preview a typed branch. The caller supplies authoritative source identity and lock policy.
Unknown temperature remains nothing. No result or project mutation occurs.
"""
function branch_receipt(x::Union{PF.Transformer,PF.Cable},revision;
                        source,base_mva,kv_ll,frequency_hz)
    all(t->t isa AbstractString && !isempty(strip(t)),(revision,source,x.id,x.from,x.to)) &&
        x.from!=x.to || reject(:missing,:identity,"asset, distinct endpoints, revision and source required")
    all(t->t isa Real && !(t isa Bool) && isfinite(t) && t>0,(base_mva,kv_ll,frequency_hz)) ||
        reject(:invalid_input,:base,"positive system bases and frequency required")
    method="series/1"
    values=(; (k=>getfield(x,k) for k in fieldnames(typeof(x)))...,base_mva,kv_ll,frequency_hz)
    rows=try
        branch_outputs(x,base_mva,kv_ll,frequency_hz)
    catch e
        e isa ArgumentError || rethrow()
        reject(:invalid_input,:branch,sprint(showerror,e))
    end
    all(r->isfinite(r[2]),rows) || reject(:invalid_scale,:branch,"nonfinite output")
    outputs=map(rows) do r
        name,value,unit,formula,deps=r
        record=ParameterProvenance(source,string(unit),formula,"unknown",
            "balanced series only, specified operating conditions and matched voltage bases",
            PhysicalModelParameter)
        (;name,value,unit,formula,dependencies=deps,record)
    end
    signature=digest((VERSION_ID,method,revision,source,values,outputs))
    (;asset=x.id,revision,source,method,values,outputs,signature)
end

function verify_preview(preview,current,authoritative_locks; expected_signature)
    current.signature==expected_signature || reject(:stale,:revision,"equipment changed since preview")
    for item in (current,preview)
        item.asset==item.values.id && item.signature==digest((VERSION_ID,item.method,item.revision,
            item.source,item.values,item.outputs)) || reject(:invalid_input,:signature,"altered receipt")
    end
    keys(current.values)==keys(preview.values) || reject(:invalid_input,:model,"branch type changed")
    preview.asset==current.asset && preview.revision==current.revision &&
        preview.source==current.source && preview.method==current.method ||
        reject(:stale,:revision,"changed calculation context")
    for k in authoritative_locks
        k isa Symbol && haskey(current.values,k) && haskey(preview.values,k) ||
            reject(:invalid_input,:locks,"unknown protected field")
        isequal(current.values[k],preview.values[k]) || reject(:locked,k,"protected field changed")
    end
    preview
end
