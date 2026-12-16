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
    sample.branches[1] = PF.Breaker("q","a","b",100,false)
    refusal = PF.run_power_flow(sample)
    @test refusal.status == :unsupplied
    @test isempty(refusal.buses) && isempty(refusal.terminals)
    @test any(d -> d.id=="q" && d.code===:open_branch,refusal.diagnostics)
    @test any(d -> d.id=="b" && d.code===:unsupplied_bus,refusal.diagnostics)
end
