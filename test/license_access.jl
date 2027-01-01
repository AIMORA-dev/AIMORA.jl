struct AccessProbe <: AIMORA.AbstractAIMORASolverBackend
    granted::Ref{Bool}
end
AIMORA.solver_capabilities(::AccessProbe) =
    [AIMORA.SolverCapability(:probe, :test, :test, v"1.0.0")]

function AIMORA._check_study_access(backend::AccessProbe)
    backend.granted[] || error("Test license expired")
    return nothing
end

@testset "Public imports and solver access are independent" begin
    withenv("AIMORA_RUNTIME_HOME" => nothing, "CI" => "true") do
        @test_throws ErrorException AIMORA.activate_license!()
        @test_throws ArgumentError AIMORA.run_licensed("absent-study.jl")
        @test_throws ErrorException AIMORA.run_licensed(@__FILE__)
    end
    previous = AIMORA.active_solver_backend()
    if previous === nothing
        @test !AIMORA.solver_available()
        @test AIMORA.execute_study!(nothing) isa AIMORA.SolverUnavailableResult
        @test_throws ErrorException AIMORA.require_solver()
        access = Ref(true)
        try
            AIMORA._ACTIVE_SOLVER_BACKEND[] = AccessProbe(access)
            @test AIMORA.require_solver() === nothing
            @test AIMORA.solver_status().available
            @test only(AIMORA.solver_capabilities()).id == :probe
            access[] = false
            @test isempty(AIMORA.solver_capabilities())
            @test !AIMORA.solver_available()
            @test AIMORA.solver_status().source == :access_denied
            @test_throws ErrorException AIMORA.require_solver()
            access[] = true
            @test AIMORA.require_solver() === nothing
        finally
            AIMORA._ACTIVE_SOLVER_BACKEND[] = previous
        end
    end
end

@testset "Installed desktop runtime layout" begin
    mktempdir(; prefix="aimora desktop ") do home
        withenv("AIMORA_RUNTIME_HOME" => home) do
            @test_throws ErrorException AIMORA._customer_installation()
            bin = mkpath(joinpath(home, "runtime", "bin"))
            project = mkpath(joinpath(home, "environment"))
            exe = joinpath(bin, Sys.iswindows() ? "julia.exe" : "julia")
            image = joinpath(bin, Sys.iswindows() ? "aimora.dll" : Sys.isapple() ? "aimora.dylib" : "aimora.so")
            assistant = joinpath(home, Sys.iswindows() ? "Activate.ps1" : "AIMORA")
            foreach(touch, (exe, image, assistant, joinpath(project, "Project.toml")))
            @test AIMORA._customer_installation() == (; exe, image, project, assistant)
            rm(image)
            @test_throws ErrorException AIMORA._customer_installation()
        end
    end
end
