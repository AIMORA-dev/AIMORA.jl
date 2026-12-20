using AIMORA, Test
const E = AIMORA.PhysicalParameters
input(v,u;lock=false) = E.Input(v,u,:measured,"analytic fixture";locked=lock)
@testset "Physical equations" begin
    s=Dict(:p=>input(3,:kW),:pf=>input(.6,:ratio),:v=>input(.4,:kV_LL;lock=true))
    c=E.ac("L","1",s,[:q,:i];qsign=:inductive)
    @test c.values[:q]≈4
    @test c.values[:i]≈5/(sqrt(3)*.4)
    @test E.ac("L","1",s,[:q];qsign=:capacitive).values[:q]≈-4
    @test_throws ArgumentError E.ac("L","1",s,[:q])
    @test_throws ArgumentError E.replace_input(c,:v,input(11,:kV_LL))
    @test_throws ArgumentError E.ac("L","1",merge(s,Dict(:q=>input(2,:kvar))),[:s])
    @test_throws ArgumentError E.ac("L","1",Dict(:p=>input(1,:W)),[:p])
    @test_throws ArgumentError E.ac("L","1",Dict(),[:s])
    @test_throws ArgumentError E.ac("L","1",Dict(:pf=>input(2,:ratio)),[:pf])
    @test E.ac("L","1",E.replace_input(c,:p,input(4,:kW)),[:i];qsign=:inductive).signature!=c.signature
    @test E.ac("L","1",Dict(reverse(collect(s))),[:q,:i];qsign=:inductive).signature==c.signature
    g=E.ac("G","1",Dict(:v=>input(11,:kV_LL),:sc=>input(121,:MVA),:xr=>input(4/3,:ratio)),[:r,:x])
    @test g.values[:r]≈.6 && g.values[:x]≈.8
    for (k,v,x) in ((:l,0.01,:xl),(:c,1e-5,:xc))
        a=E.ac("P","1",Dict(k=>input(v,E.AC_UNITS[k]),:f=>input(50,:Hz)),[x])
        b=E.ac("P","1",Dict(x=>input(a.values[x],:ohm),:f=>input(50,:Hz)),[k])
        @test b.values[k]≈v
    end
    @test E.corrected_resistance(1,.004,20,75)≈1.22
    @test_throws ArgumentError E.corrected_resistance(1,.004,20,-300)
end
@testset "Inverse and test data" begin
    @test E.excitation_pu(6,0.01,1)≈.006-.008im
    @test_throws ArgumentError E.excitation_pu(12,0.01,1)
    fit=E.identify_resistance([1.,2.,3.],[2.,4.,6.],fill(.1,3))
    @test fit.r_ohm≈2.
    @test fit.standard_uncertainty_ohm≈.1/sqrt(14)
    @test fit.dof==2 && fit.chi_squared<1e-20
    @test_throws ArgumentError E.identify_resistance(zeros(2),ones(2),ones(2))
    @test_throws ArgumentError E.identify_resistance(ones(2),-ones(2),ones(2))
    @test E.ac("L","1",Dict(:q=>input(4,:kvar),:pf=>input(.6,:ratio)),[:p]).values[:p]≈3.
    @test E.ac("L","1",Dict(:xl=>input(pi,:ohm),:l=>input(.01,:H)),[:f]).values[:f]≈50.
    @test_throws ArgumentError E.ac("L","1",Dict(:p=>input(3,:kW),:q=>input(4,:kvar),:s=>input(4,:kVA)),[:s])
end
@test_throws ArgumentError E.ac("L","1",Dict(:pf=>input(.8,:ratio),:s=>input(0,:kVA)),[:q];qsign=:inductive)
@testset "Ill-conditioned power triangle and immutable source" begin
    s=Dict(:p=>input(1,:kW;lock=true),:q=>input(1e-9,:kvar))
    calc=E.ac("L","1",s,[:s];qsign=:inductive)
    @test calc.values.q==1e-9 && calc.values.s==1.
    @test_throws MethodError setindex!(calc.inputs,input(10,:kW),:p)
    @test_throws ArgumentError E.ac("L","1",Dict(:q=>input(1,:kvar),:pf=>input(1,:ratio)),[:q])
    @test_throws ArgumentError E.ac("L","1",Dict(:p=>input(1,:kW),:pf=>input(0,:ratio)),[:p])
end
@testset "Revision-bound equipment calculations" begin
    function code(f)
        try
            f()
            :accepted
        catch e
            e isa E.CalculationError || rethrow()
            e.code
        end
    end
    op=p->E.ac("L","1",p,[:i])
    d=[:s=>input(630,:kVA),:v=>input(11,:kV_LL;lock=true)]
    @test code(()->op(vcat(d,d)))===:duplicate
    base=op(d)
    update=(k,rev="1")->E.preview_ac("L",rev,base,k,[:i];current_signature=base.signature)
    @test code(()->update([:v=>input(11,:kV_LL)]))===:locked
    @test code(()->update([], "2"))===:stale
    @test code(()->update(d[1:1]))===:accepted
    @test update([:s=>input(315,:kVA)]).values.i≈base.values.i/2
    P=AIMORA.PowerFlowStudy
    w=l->P.Cable("W21","bus.w21","bus.lp2",l,.125,.08,75,1,350,true,:series_only)
    receipt=(b,k=.4)->E.branch_receipt(b,"Base/1";source="illustrative",base_mva=.63,kv_ll=k,frequency_hz=50.)
    a,b=receipt(w(.085)),receipt(w(.095))
    @test a.signature!=b.signature
    @test a.outputs[1].value≈(.125+.08im)*.085
    @test :temperature_c in a.outputs[1].dependencies
    @test code(()->E.verify_preview(b,a,[:length_km];expected_signature=a.signature))===:locked
    @test code(()->E.verify_preview(b,a,[];expected_signature=b.signature))===:stale
    @test E.verify_preview(b,a,[:ampacity_a];expected_signature=a.signature)===b
    cable=P.Cable("C-01","bus.grid","bus.load",4,.2,.12,nothing,1,200,true,:series_only)
    @test E.branch_receipt(cable,"1";source="as given",base_mva=10.,kv_ll=11.,frequency_hz=50.).values.temperature_c===nothing
    tx=P.Transformer("T01","grid","lv",11,.4,.63,:Yy0,0,:primary,1,.63,75,.04609772228646444,6.3,:series_only)
    @test receipt(tx,11).outputs[1].value≈.01+.045im
    @test code(()->receipt(tx))===:invalid_input
end
