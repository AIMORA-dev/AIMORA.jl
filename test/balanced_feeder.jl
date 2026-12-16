using AIMORA, Test
@testset "Balanced feeder public contract" begin
    PF = AIMORA.PowerFlowStudy
    sample = PF.BalancedCase("test/base",50,1,:ABC,[PF.Bus("a",1),PF.Bus("b",1)],
        [PF.Grid("g","a",1,0)],[PF.Load("l","b",10,2)],
        PF.Branch[PF.Breaker("q","a","b",100,true)])
    @test isempty(PF.validate_case(sample))
    if !AIMORA.solver_available()
        @test PF.run_power_flow(sample) isa AIMORA.SolverUnavailableResult
    end
    # Constructor conversions must precede the binding of mutable result rows.
    point = PF.OperatingPointResult(sample.revision,PF.signature(sample),:converged,
        [],1,0,[PF.BusResult("a","g",1,0),PF.BusResult("b","g",1,0)],
        [PF.BranchResult("q","q.incoming","q.outgoing",true,0,0,5.89)],
        [PF.TerminalResult("g.terminal","a",5.89,-10,-2),
         PF.TerminalResult("q.incoming","a",5.89,10,2),
         PF.TerminalResult("q.outgoing","b",5.89,-10,-2),
         PF.TerminalResult("l.supply","b",5.89,10,2)])
    @test PF.current_result(sample,point)
    @test PF.current_result(deepcopy(sample),deepcopy(point))
    for (field,row) in ((:buses,PF.BusResult("a","g",1,1)),
                        (:buses,PF.BusResult("a","g",1.01,0)),
                        (:branches,PF.BranchResult("q","q.incoming","q.outgoing",true,1,0,5.89)),
                        (:terminals,PF.TerminalResult("g.terminal","a",6.89,-10,-2)),
                        (:terminals,PF.TerminalResult("g.terminal","a",5.89,-11,-2)),
                        (:terminals,PF.TerminalResult("other","a",5.89,-10,-2)))
        edited = deepcopy(point)
        getfield(edited,field)[1] = row
        @test !PF.current_result(sample,edited)
    end
    changed = deepcopy(sample)
    changed.loads[1] = PF.Load("l","b",11,2)
    @test !PF.current_result(changed,point)
    sample.branches[1] = PF.Breaker("q","a","b",100,false)
    refusal = PF.run_power_flow(sample)
    @test !PF.current_result(sample,point)
    @test !PF.current_result(sample,refusal)
    @test refusal.status == :unsupplied
    @test isempty(refusal.buses) && isempty(refusal.terminals)
    @test any(d -> d.id=="q" && d.code===:open_branch,refusal.diagnostics)
    @test any(d -> d.id=="b" && d.code===:unsupplied_bus,refusal.diagnostics)
end
