using AIMORA, Test, LinearAlgebra

@testset "Explicit source and receiving neutral" begin
    study = AIMORA.PowerFlowStudy
    parameters = AIMORA.PhysicalParameters
    order = [:A,:B,:C,:N]
    d = Matrix{Float64}(I,4,4)
    line = parameters.primitive(:wire,:line,order,10.,50.,.001d,1e-8im*d,1e10pi*d,"uniform")
    other = parameters.primitive(:wire,:line,Any[order...],10.,50.,.001d,1e-8im*d,1e10pi*d,"uniform")
    @test parameters.identity_of(other) == other.signature == line.signature
    v = Dict{Symbol,ComplexF64}(:A=>230+0im,:B=>230cispi(-2/3),:C=>230cispi(2/3),:N=>0im)
    loads = [study.PhaseLoad("load",:B,500,40)]
    make(bond) = study.FourWireCase("base","grid","a","b",line,v,:solid,bond,loads)
    @test isempty(study.validate_case(make(:isolated)))
    if !AIMORA.solver_available()
        @test study.run_power_flow(make(:isolated)) isa AIMORA.SolverUnavailableResult
    end
    @test only(study.run_power_flow(make(:solid)).diagnostics).code===:neutral
    line.z[1,2]+=1
    @test only(study.run_power_flow(make(:isolated)).diagnostics).code===:stale_line
end

@testset "Directed neutral return" begin
    s = AIMORA.PowerFlowStudy
    d = Matrix{Float64}(I,4,4)
    line = AIMORA.PhysicalParameters.primitive(:wire,:line,[:A,:B,:C,:N],10.,50.,
        .001d,1e-8im*d,1e10pi*d,"uniform")
    v = Dict{Symbol,ComplexF64}(:A=>230,:B=>230cispi(-2/3),:C=>230cispi(2/3),:N=>0)
    tree = s.FourWireTree("base","grid","a",v,:solid,
        [s.FourWireSpan("a","b",line,:isolated)],s.BusPhaseLoad[])
    @test isempty(s.validate_case(tree))
    if !AIMORA.solver_available()
        @test s.run_power_flow(tree) isa AIMORA.SolverUnavailableResult
    end
    push!(tree.spans,s.FourWireSpan("b","a",line,:isolated))
    @test only(s.run_power_flow(tree).diagnostics).code===:topology
end

@testset "Conductor pair and grounding declarations" begin
    s = AIMORA.PowerFlowStudy
    d = Matrix{Float64}(I,3,3)
    p = AIMORA.PhysicalParameters.primitive(:feed,:line,[:N,:B,:A],10.,50.,
        .001d,1e-8im*d,1e10pi*d,"uniform")
    v = Dict{Symbol,ComplexF64}(:A=>230,:B=>230cispi(-2/3),:N=>0)
    c = s.ConductorTree("base","grid","a",v,:solid,
        [s.FourWireSpan("a","b",p,:impedance)],
        [s.ConductorLoad("load","b",:A,:B,500,40)],
        [s.NeutralGround("bond","b",1+0.1im)])
    @test isempty(s.validate_case(c))
    if !AIMORA.solver_available()
        @test s.run_power_flow(c) isa AIMORA.SolverUnavailableResult
    end
    signature = s.signature(c)
    c.loads[1] = s.ConductorLoad("load","b",:A,:N,500,40)
    @test isempty(s.validate_case(c)) && s.signature(c)!=signature
    c.loads[1] = s.ConductorLoad("load","b",:A,:C,500,40)
    @test only(s.run_power_flow(c).diagnostics).code===:load
    empty!(c.loads)
    empty!(c.grounds)
    @test only(s.run_power_flow(c).diagnostics).code===:neutral
end

@testset "Rated conductor-pair ZIP law" begin
    s = AIMORA.PowerFlowStudy
    a = s.ZIPFractions(.2,.3,.5)
    b = s.ZIPFractions(.4,.5,.1)
    f = s.ZIPProfile("leg",400.,a,b)
    l = s.ConductorLoad("leg","end",:B,:C,4000,-500)
    @test s.zip_power(l,f,400) ≈ 4000-500im
    @test s.zip_power(l,f,200) ≈ 2800-225im
    @test_throws ArgumentError s.zip_power(l,f,-1)
    @test_throws ArgumentError s.zip_power(l,s.ZIPProfile("x",400,a,b),400)
    @test_throws ArgumentError s.zip_power(l,s.ZIPProfile("leg",0,a,b),400)
    @test_throws ArgumentError s.zip_power(l,s.ZIPProfile("leg",400,a,s.ZIPFractions(1,1,1)),400)
    @test_throws ArgumentError s.ZIPFractions(true,0,0)
    @test_throws ArgumentError s.ZIPProfile("leg",true,a,b)
    @test !applicable(s.ZIPProfile,"leg",400,a)
    d = Matrix{Float64}(I,2,2)
    p = AIMORA.PhysicalParameters.primitive(:feed,:line,[:B,:C],10.,50.,
        .001d,1e-8im*d,1e10pi*d,"uniform")
    v = Dict{Symbol,ComplexF64}(:B=>230cispi(-2/3),:C=>230cispi(2/3),:N=>0)
    c = s.ConductorTree("rated","grid","src",v,:solid,
        [s.FourWireSpan("src","end",p,:absent)],[l],s.NeutralGround[])
    tree = s.ZIPTree(c,[f])
    @test isempty(s.validate_case(tree))
    if !AIMORA.solver_available()
        @test s.run_power_flow(tree) isa AIMORA.SolverUnavailableResult
    end
    empty!(tree.profiles)
    @test only(s.run_power_flow(tree).diagnostics).code===:zip_profile
end

@testset "Explicit capacitor connection and physical units" begin
    s = AIMORA.PowerFlowStudy
    e = AIMORA.PhysicalParameters
    t = e.ac("CD","revision",Dict(:c=>e.Input(20e-6,:F,:user,"bank"),
             :f=>e.Input(50,:Hz,:user,"case")),[:xc])
    @test e.capacitive_susceptance(50,20e-6) ≈ 1/t.values.xc
    @test_throws ArgumentError e.capacitive_susceptance(0,20e-6)
    @test_throws ArgumentError s.CapacitorLeg("CAB",:A,:B,true)
    d = Matrix{Float64}(I,2,2)
    p = e.primitive(:feed,:line,[:A,:B],10.,50.,.001d,1e-8im*d,1e10pi*d,"uniform")
    v = Dict{Symbol,ComplexF64}(:A=>230,:B=>230cispi(-2/3),:N=>0)
    c = s.ConductorTree("rated","grid","root",v,:solid,
        [s.FourWireSpan("root","end",p,:absent)],s.ConductorLoad[],s.NeutralGround[])
    bank = s.CapacitorBank("CD","end",:open,[s.CapacitorLeg("CAB",:A,:B,20e-6)])
    request = s.ShuntTree(c,[bank])
    @test isempty(s.validate_case(request))
    if !AIMORA.solver_available()
        @test s.run_power_flow(request) isa AIMORA.SolverUnavailableResult
    end
    old = s.signature(request)
    request.banks[1] = s.switch_bank(bank,true)
    @test s.signature(request)!=old && bank.state===:open
    empty!(request.banks[1].legs)
    @test only(s.run_power_flow(request).diagnostics).code===:bank_legs
    @test length(bank.legs)==1
end

@testset "Fixed PQ generation on a phase pair" begin
    s = AIMORA.PowerFlowStudy
    d = Matrix{Float64}(I,2,2)
    p = AIMORA.PhysicalParameters.primitive(:feed,:line,[:A,:B],10.,50.,.001d,1e-8im*d,1e10pi*d,"uniform")
    v = Dict{Symbol,ComplexF64}(:A=>230,:B=>230cispi(-2/3),:N=>0)
    c = s.ConductorTree("rated","grid","root",v,:solid,
        [s.FourWireSpan("root","end",p,:absent)],s.ConductorLoad[],s.NeutralGround[])
    device(w) = s.PQGenerator("gen","end",:A,:B,w,-100,2000,-500,500,2500,10)
    @test_throws ArgumentError device(true)
    request = s.GenerationTree(c,[device(1500)])
    @test isempty(s.validate_case(request))
    if !AIMORA.solver_available()
        @test s.run_power_flow(request) isa AIMORA.SolverUnavailableResult
    end
    old = s.signature(request)
    request.generators[1] = device(2001)
    @test s.signature(request)!=old
    @test only(s.run_power_flow(request).diagnostics).code===:generator_dispatch
end

@testset "Conductor ampacity and nominal leg bases" begin
    s = AIMORA.PowerFlowStudy
    @test s.ConductorRating(:feed,:N,40).ampacity_a == 40
    @test s.LegBase(:feed,:B,:C,400).nominal_v == 400
    for bad in (true,0,-1,Inf,NaN)
        @test_throws ArgumentError s.ConductorRating(:feed,:A,bad)
        @test_throws ArgumentError s.LegBase(:feed,:A,:N,bad)
    end
end

@testset "Radial conductor study discovery" begin
    s = AIMORA.PowerFlowStudy.FOUR_WIRE_STUDY
    @test s.id === :unbalanced_power_flow
    @test only(filter(x->x.id===s.id,AIMORA.StudyCatalog.prototype_studies())) === s
    p = AIMORA.StudyInputProfiles.input_profile(s.id)
    @test Set(AIMORA.StudyInputs.required_keys(p)) == Set((:source_v,:spans,:loads,:grounds))
    @test Set(AIMORA.StudyInputs.optional_keys(p)) == Set((:profiles,:banks,:generators,:regulators,:controls,:ratings,:bases))
    @test AIMORA.PowerFlowStudy.POWER_FLOW_STUDY.id === :power_flow
end

@testset "Fixed regulator map in primitive order" begin
    s,e = AIMORA.PowerFlowStudy,AIMORA.PhysicalParameters
    taps = [s.FixedTap(:A,1.05,:boost),s.FixedTap(:C,.975,:buck)]
    t = e.regulator_map([:C,:N,:A],taps)
    @test t*[210.,10.,230.] ≈ [205.,10.,241.]
    @test transpose(t)*[2.,-3.,1.] ≈ [1.95,-3.,1.05]
    @test_throws ArgumentError s.FixedTap(:A,true,:unity)
    @test_throws ArgumentError e.regulator_map([:A,:C],taps)
    @test_throws ArgumentError e.regulator_map([:A,:C,:N],[taps[1],taps[1]])
    @test_throws ArgumentError e.regulator_map([:A,:N],[s.FixedTap(:A,0.98,:boost)])
    d = Matrix{Float64}(I,2,2)
    p = e.primitive(:feed,:line,[:A,:N],10.,50.,.001d,1e-8im*d,1e10pi*d,"uniform")
    v = Dict{Symbol,ComplexF64}(:A=>230,:N=>0)
    c = s.ConductorTree("rated","grid","root",v,:solid,
        [s.FourWireSpan("root","end",p,:isolated)],s.ConductorLoad[],s.NeutralGround[])
    b = s.RegulatorBank("R","out",:feed,[first(taps)])
    request = s.RegulatedTree(c,[b])
    @test isempty(s.validate_case(request))
    if !AIMORA.solver_available()
        @test s.run_power_flow(request) isa AIMORA.SolverUnavailableResult
    end
    b.taps[1] = s.FixedTap(:A,1.,:automatic)
    @test only(s.run_power_flow(request).diagnostics).code===:regulator_taps
end

@testset "Steady-state tap control input" begin
    s,e = AIMORA.PowerFlowStudy,AIMORA.PhysicalParameters
    d = Matrix{Float64}(I,2,2)
    p = e.primitive(:feed,:line,[:A,:N],10.,50.,.001d,1e-8im*d,1e10pi*d,"uniform")
    c = s.ConductorTree("rated","grid","root",Dict{Symbol,ComplexF64}(:A=>230,:N=>0),:solid,
        [s.FourWireSpan("root","end",p,:isolated)],s.ConductorLoad[],s.NeutralGround[])
    b = s.RegulatorBank("R","out",:feed,[s.FixedTap(:A,1.,:unity)])
    q = s.TapControl("R",:A,[.975,1.,1.025],2,"end",:A,:N,230,2,:increase)
    request = s.TapControlCase(s.RegulatedTree(c,[b]),[q])
    @test isempty(s.validate_case(request))
    if !AIMORA.solver_available()
        @test s.run_power_flow(request) isa AIMORA.SolverUnavailableResult
    end
    @test_throws ArgumentError s.TapControl("R",:A,[1.,1.01],true,"end",:A,:N,230,2,:increase)
    q.ratios[2] = 0.99
    bad = s.run_power_flow(request)
    @test only(bad.diagnostics).code===:tap_positions
    @test isnothing(bad.point) && isempty(bad.steps)
end

@testset "Conductor and control result identity after conversion" begin
    s = AIMORA.PowerFlowStudy
    point = s.FourWireResult("revision","input",:converged,[],1,0,[],0)
    @test s.intact(point)
    @test point.mismatch_a === 0.0 && point.loss_va === 0.0 + 0.0im
    control = s.TapControlResult("request",:converged,[],[s.TapStep([1],[230.0],0)],point)
    @test s.intact(control)
    push!(point.diagnostics,s.Diagnostic(:edited,"bus","changed"))
    @test !s.intact(point)
    @test !s.intact(control)
    @test s.intact(s.TapControlResult("request",:invalid_input,[],[],nothing))
end

@testset "Secondary winding reference and connection" begin
    s=AIMORA.PowerFlowStudy
    e=AIMORA.PhysicalParameters
    grid=Dict{Symbol,ComplexF64}(:A=>6600,:B=>6600cispi(-2/3),:C=>6600cispi(2/3),:N=>0)
    tree=s.ConductorTree("secondary","source","hv",grid,:solid,s.FourWireSpan{e.Primitive}[],
        s.ConductorLoad[],s.NeutralGround[])
    bank(group,bond)=s.PhaseTransformer("t","hv","lv",group,11000,400,50,
        (.01+.02im)*Matrix{Float64}(I,3,3),bond)
    for group in (:YNyn0,:Dyn1,:Dyn11)
        c=s.WindingTree(tree,[bank(group,:solid)])
        g=s.PQGenerator("pv","lv",:A,:N,50,0,100,-25,25,120,1)
        gen=s.GenerationTree(c,[g])
        @test isempty(s.validate_case(gen))
        if !AIMORA.solver_available()
            @test s.run_power_flow(gen) isa AIMORA.SolverUnavailableResult
        end
        conflict=s.PQGenerator("t","lv",:B,:C,50,0,100,-25,25,120,1)
        @test only(s.validate_case(s.GenerationTree(c,[conflict]))).code===:identity
        @test isempty(s.validate_case(c))
        if !AIMORA.solver_available()
            @test s.run_power_flow(c) isa AIMORA.SolverUnavailableResult
        end
    end
    for (group,bond) in ((:Dyn11,:isolated),(:Dyn1,:impedance),(:Dd0,:solid))
        @test s.run_power_flow(s.WindingTree(tree,[bank(group,bond)])).status===:invalid_input
    end
end

@testset "Explicit parallel line requires a meshed backend" begin
    s=AIMORA.PowerFlowStudy
    e=AIMORA.PhysicalParameters
    d=Matrix{Float64}(I,2,2)
    line(id)=e.primitive(id,:line,[:A,:N],70,50,.001d,1e-8im*d,1e10pi*d,"test")
    grid=Dict{Symbol,ComplexF64}(:A=>230,:N=>0)
    tree=s.ConductorTree("parallel","supply","grid",grid,:solid,
        [s.FourWireSpan("grid","out",line(:one),:isolated)],s.ConductorLoad[],s.NeutralGround[])
    c=s.MeshedFeeder(tree,[s.ConductorTie("grid","out",line(:two))])
    @test isempty(s.validate_case(c))
    if !AIMORA.solver_available()
        @test s.run_power_flow(c) isa AIMORA.SolverUnavailableResult
    end
    empty!(c.ties)
    @test s.run_power_flow(c).status===:invalid_input
end

@testset "Distributed balance requires explicit participation" begin
    p=AIMORA.PowerFlowStudy
    e=AIMORA.PhysicalParameters
    d=Matrix{Float64}(I,2,2)
    span=e.primitive(:pair,:line,[:A,:N],20,50,.001d,1e-8im*d,1e10pi*d,"test")
    tree=p.ConductorTree("control","grid","head",Dict{Symbol,ComplexF64}(:A=>230,:N=>0),
        :solid,[p.FourWireSpan("head","out",span,:isolated)],p.ConductorLoad[],p.NeutralGround[])
    gen=p.GenerationTree(tree,[p.PQGenerator("pv","out",:A,:N,50,0,100,-25,25,120,1)])
    point=p.PVSetpoint("pv",230)
    policy=p.SlackPolicy(-50,.5,[p.SlackShare("pv",.5)])
    c=p.DispatchCase(gen,policy,point)
    @test isempty(p.validate_case(c))
    if !AIMORA.solver_available()
        @test p.run_power_flow(c) isa AIMORA.SolverUnavailableResult
    end
    for (w,f,id) in ((0.,1.,"pv"),(.1,.8,"pv"),(.5,.5,"other"),(.5,NaN,"pv"))
        bad=p.DispatchCase(gen,p.SlackPolicy(0,w,[p.SlackShare(id,f)]),point)
        @test p.run_power_flow(bad).status===:invalid_input
    end
    @test p.run_power_flow(p.DispatchCase(gen,policy,p.PVSetpoint("pv",0))).status===:invalid_input
    @test_throws ArgumentError p.SlackShare("pv",true)
end

@testset "Voltage unbalance requires resolved positive sequence" begin
    p=AIMORA.PowerFlowStudy
    e=AIMORA.PhysicalParameters
    order=[:B,:A,:N,:C]
    d=Matrix{Float64}(I,4,4)
    line=e.primitive(:pair,:line,order,20,50,.001d,1e-8im*d,1e10pi*d,"test")
    v=Dict{Symbol,ComplexF64}(:A=>230,:B=>230cispi(-2/3),:C=>230cispi(2/3),:N=>0)
    c=p.ConductorTree("three","grid","head",v,:solid,
        [p.FourWireSpan("head","out",line,:isolated)],p.ConductorLoad[],p.NeutralGround[])
    failed=p.failure(c,:not_converged,p.Diagnostic[])
    @test_throws ArgumentError p.voltage_unbalance(c,failed)
    sequence=p.bus_unbalance("head",v,e.abc_basis(),"test")
    @test sequence.status===:available
    @test sequence.phase_order==(:A,:B,:C)
    @test abs(sequence.positive_v-230)<1e-12 && abs(sequence.negative_v)<1e-12
    @test sequence.vuf_percent<1e-12
    v[:B],v[:C]=v[:C],v[:B]
    inverse_order=p.bus_unbalance("head",v,e.abc_basis(),"test")
    @test inverse_order.status===:unresolved_positive && isnothing(inverse_order.vuf_percent)
    delete!(v,:B)
    @test p.bus_unbalance("head",v,e.abc_basis(),"test").status===:missing_phase
end

@testset "Finite reciprocal passive multiport" begin
    p=AIMORA.PowerFlowStudy
    e=AIMORA.PhysicalParameters
    ends=[("in",:A),("out",:A)]
    matrix=[1. -1.;-1. 1.]
    y=e.terminal_admittance("link",60,ends,matrix,"test conductor")
    @test e.check_admittance(y)===y
    @test_throws ArgumentError e.terminal_admittance("link",60,ends,-matrix,"negative resistor")
    @test_throws ArgumentError e.terminal_admittance("link",60,ends,[1. 0.;1. 1.],"nonreciprocal")
    @test_throws ArgumentError e.terminal_admittance("link",60,ends,[1. 2.;2. 1.],"active combination")
    @test_throws ArgumentError e.terminal_admittance("link",60,ends,matrix,"")
    @test_throws ArgumentError p.VoltageBand(.95,.5,1.05)
    c=p.TerminalNetwork("1","source","in",Dict{Symbol,ComplexF64}(:A=>230),[y],
        p.ConductorLoad[],p.ZIPProfile[],p.VoltageBand(.5,.95,1.05))
    @test isempty(p.validate_case(c))
    if !AIMORA.solver_available()
        @test p.run_power_flow(c) isa AIMORA.SolverUnavailableResult
    end
    y.pins[1]=("in",:B)
    @test p.run_power_flow(c).status===:invalid_input
end
