const AC_UNITS = (p=:kW,q=:kvar,s=:kVA,pf=:ratio,v=:kV_LL,i=:A,
    f=:Hz,l=:H,c=:F,xl=:ohm,xc=:ohm,sc=:MVA,xr=:ratio,z=:ohm,r=:ohm,x=:ohm)
positive(x) = isfinite(x) && x > 0 ? x : throw(ArgumentError("positive value required"))
nonnegative(x) = isfinite(x) && x >= 0 ? x : throw(ArgumentError("nonnegative value required"))
ratio(x,y) = iszero(y) ? nothing : x/y

"""Positive ideal capacitor susceptance in S at the declared sinusoidal frequency."""
function capacitive_susceptance(frequency_hz::Real,capacitance_f::Real)
    (frequency_hz isa Bool || capacitance_f isa Bool) &&
        throw(ArgumentError("Require frequency in hertz and capacitance in farads"))
    positive(2pi*positive(Float64(frequency_hz))*positive(Float64(capacitance_f)))
end

function ac_equations(qsign, known)
    qsign in (:inductive,:capacitive,:unknown) || throw(ArgumentError("invalid reactive direction"))
    sign_q = qsign === :inductive ? 1 : -1
    eq(k,ds,expr,fn) = Equation(k,ds,expr,"Balanced RMS power triangle, sinusoidal AC and Ohm's law",fn)
    rules = Equation[
        eq(:s,(:p,:q),"S=hypot(P,Q)",hypot),
        eq(:p,(:s,:q),"P=√(S²-Q²)",(s,q)->sqrt(nonnegative(s-abs(q))*(s+abs(q)))),
        eq(:pf,(:p,:s),"pf=P/S",ratio),
        eq(:p,(:s,:pf),"P=S pf",*),
        eq(:s,(:q,:pf),"S=|Q|/√(1-pf²)",(q,pf)->ratio(abs(q),sqrt(nonnegative(1-pf)*(1+pf)))),
        eq(:s,(:p,:pf),"S=P/pf",ratio),
        eq(:s,(:v,:i),"S=√3 V_LL I",(v,i)->sqrt(3)*v*i),
        eq(:v,(:s,:i),"V_LL=S/(√3 I)",(s,i)->ratio(s,sqrt(3)*i)),
        eq(:i,(:s,:v),"I=S/(√3 V_LL)",(s,v)->s/(sqrt(3)*v)),
        eq(:xl,(:f,:l),"X_L=2π f L",(f,l)->2pi*f*l),
        eq(:f,(:xl,:l),"f=X_L/(2π L)",(x,l)->ratio(x,2pi*l)),
        eq(:l,(:f,:xl),"L=X_L/(2π f)",(f,x)->x/(2pi*f)),
        eq(:xc,(:f,:c),"|X_C|=1/(2π f C)",(f,c)->inv(capacitive_susceptance(f,c))),
        eq(:f,(:xc,:c),"f=1/(2π |X_C| C)",(x,c)->inv(2pi*x*c)),
        eq(:c,(:f,:xc),"C=1/(2π f |X_C|)",(f,x)->inv(2pi*f*x)),
        eq(:z,(:v,:sc),"|Z|=V_LL²/S_sc",(v,s)->v^2/s),
        eq(:sc,(:v,:z),"S_sc=V_LL²/|Z|",(v,z)->v^2/z),
        eq(:r,(:z,:xr),"R=|Z|/hypot(1,X/R)",(z,k)->z/hypot(1,k)),
        eq(:x,(:r,:xr),"X=R(X/R)",*),
        eq(:xr,(:x,:r),"X/R",ratio),
        eq(:z,(:r,:x),"|Z|=hypot(R,X)",hypot),
    ]
    # Do not back-solve a small component from a rounded magnitude or factor.
    # Supplied components are checked by the well-conditioned forward relations.
    filter!(rules) do r
        !(r.target===:q || (r.target===:p && :q in r.dependencies &&
            (:p in known || :pf in known)) ||
            (r.target===:s && :q in r.dependencies && :pf in r.dependencies &&
            !(:pf in known && :q in known && !(:p in known) && !(:s in known))))
    end
    if qsign !== :unknown && !(:q in known)
        push!(rules,eq(:q,(:s,:p),"Q=$sign_q √(S²-P²)",
            (s,p)->sign_q*sqrt(nonnegative(s-p)*(s+p))))
    end
    rules
end

function ac(asset, revision, inputs, requested; qsign=:unknown)
    inputs = checked_inputs(inputs)
    if haskey(inputs,:pf)
        pf=inputs[:pf].value
        0 <= pf <= 1 || throw(ArgumentError("invalid power factor"))
        pf==1 && haskey(inputs,:q) && !iszero(inputs[:q].value) &&
            throw(ArgumentError("unity power factor conflicts with reactive demand"))
        pf==0 && haskey(inputs,:p) && !iszero(inputs[:p].value) &&
            throw(ArgumentError("zero power factor conflicts with real demand"))
    end
    c = calculate(asset,revision,inputs,Dict(pairs(AC_UNITS)),ac_equations(qsign,keys(inputs)),requested;
        domain="Balanced passive three-phase demand, Q=$qsign, RMS LL, inductive grid, positive capacitive reactance magnitude",
        method_version="sinusoidal/1")
    haskey(c.values,:pf) && get(c.values,:s,nothing) == 0 && throw(ArgumentError("power factor undefined at zero power"))
    for (k,v) in pairs(c.values)
        if k === :q
            qsign === :unknown || (qsign === :inductive ? v >= 0 : v <= 0) ||
                throw(ArgumentError("conflicting Q direction"))
        elseif k === :pf
            0 <= v <= 1 || throw(ArgumentError("invalid power factor"))
        elseif k in (:v,:f,:c,:xc,:z,:sc)
            positive(v)
        else
            nonnegative(v)
        end
    end
    c
end

function corrected_resistance(r, alpha, reference_c, operating_c)
    all(isfinite,(alpha,reference_c,operating_c)) && min(reference_c,operating_c)>-273.15 ||
        throw(ArgumentError("invalid temperature or coefficient"))
    positive(positive(r)*positive(1+alpha*(operating_c-reference_c)))
end

function series_ohm(x::PF.Cable)
    PF.validate_branch!((code,id,msg)->throw(ArgumentError(msg)),x)
    z = complex(x.r_ohm_km,x.x_ohm_km)*(x.length_km/x.circuits)
    isfinite(z) && !iszero(z) || throw(ArgumentError("invalid total impedance"))
    z
end

function leakage_pu(x::PF.Transformer)
    PF.validate_branch!((code,id,msg)->throw(ArgumentError(msg)),x)
    TransformerParameters.series_test_pu(x.loss_kw,x.test_mva,x.uk_ratio)
end
function series_pu(x::PF.Transformer,base,kv)
    isapprox(positive(kv),x.hv_kv;rtol=1e-12) || throw(ArgumentError("primary base mismatch"))
    leakage_pu(x)*(positive(base)/x.test_mva)
end
series_pu(x::PF.Cable,base,kv) = series_ohm(x)*positive(base)/positive(kv)^2

"""Explicit series-only sinusoidal equivalent at the supplied frequency, without inferred shunt."""
function series_rl(x::PF.Cable, frequency_hz)
    z = series_ohm(x)
    (r_ohm=real(z),l_h=imag(z)/(2pi*positive(frequency_hz)))
end

"""Transfer one series circuit under sinusoidal steady excitation. No hidden controller states."""
function phasor_seed(c::PF.BalancedCase, result::PF.OperatingPointResult, id::String)
    PF.current_result(c,result) ||
        throw(ArgumentError("stale or invalid operating point"))
    x = only(filter(b -> b.id==id,c.branches))
    x isa PF.Cable && x.closed || throw(ArgumentError("require closed series cable"))
    function v(bus)
        b = only(filter(y -> y.id==bus,result.buses))
        positive(b.voltage_kv)*1000/sqrt(3)*cispi(b.angle_deg/180)
    end
    u,w = v(x.from),v(x.to)
    i = (u-w)/series_ohm(x)
    for (role,bus,voltage,current) in (("from",x.from,u,i),("to",x.to,w,-i))
        t = only(filter(y -> y.id==id*"."*role,result.terminals))
        t.bus==bus && isapprox(abs(i),t.current_a;atol=1e-7,rtol=1e-9) &&
            isapprox(3voltage*conj(current)/1000,complex(t.p_kw,t.q_kvar);atol=1e-6,rtol=1e-9) ||
            throw(ArgumentError("inconsistent signed terminal"))
    end
    rotation = [1+0im,cispi(-2/3),cispi(2/3)]
    (current_a=i.*rotation,drop_v=(u-w).*rotation,rl=series_rl(x,c.frequency_hz),
        source=result.signature,order=(:A,:B,:C))
end

"""Equivalent total shunt on the energized test winding, balanced sinusoidal test.
No inference about phase connection, flux, remanence or individual winding losses.
"""
function excitation_pu(no_load_kw,current_ratio,test_mva)
    loads = nonnegative(no_load_kw)/(1000*positive(test_mva))
    m = nonnegative(current_ratio)
    loads <= m && isfinite(1000test_mva) || throw(ArgumentError("inconsistent no-load test"))
    b = sqrt((m-loads)*(m+loads))
    isfinite(b) || throw(ArgumentError("unrepresentable excitation"))
    complex(loads,-b)
end

"""Known, independent Gaussian voltage errors at exact currents. Fit V=RI through zero."""
function identify_resistance(current_a,voltage_v,sigma_v)
    n=length(current_a)
    n>=2 && length(voltage_v)==length(sigma_v)==n ||
        throw(ArgumentError("need paired voltage, current and uncertainty observations"))
    all(isfinite,current_a) && all(isfinite,voltage_v) && all(x->isfinite(x)&&x>0,sigma_v) ||
        throw(ArgumentError("invalid observations"))
    u = Float64.(current_a)./sigma_v
    v = Float64.(voltage_v)./sigma_v
    scale = positive(norm(u))
    r = positive(dot(u/scale,v)/scale)
    residual = voltage_v .- r .* current_a
    chisq = sum(abs2,residual./sigma_v)
    isfinite(chisq) || throw(ArgumentError("invalid fit"))
    (r_ohm=r,standard_uncertainty_ohm=positive(inv(scale)),residual_v=residual,
        chi_squared=chisq,dof=n-1,source=digest((VERSION_ID,current_a,voltage_v,sigma_v)))
end
