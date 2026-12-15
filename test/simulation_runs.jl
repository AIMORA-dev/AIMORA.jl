module SimulationRunsTests
import AIMORA
using Test, SHA, AIMORA.SimulationRuns

# A user-defined series RC with an analytic step and a scheduled voltage change.
mutable struct Circuit
    index::Int
    voltage::Float64
    power::Vector{Float64}
end

digest(s) = bytes2hex(sha256(s))
function advance!(s)
    source = s.index < 2 ? 10.0 : 0.0
    s.voltage += (source - s.voltage) * -expm1(-0.25)
    push!(s.power, source * (source - s.voltage) / 4.0)
    s.index += 1
    return true
end
encode(s) = join((s.index, s.voltage, s.power...), '\n')
function restore(path)
    lines = readlines(path)
    return Circuit(parse(Int, lines[1]), parse(Float64, lines[2]), parse.(Float64, lines[3:end]))
end
function inspect(s)
    length(s.power) == s.index && isfinite(s.voltage) && all(isfinite, s.power) ||
        error("invalid accepted state")
    return s.index, digest(encode(s))
end
adapter(; model="4 ohm/1 F/1 s", step=advance!, load=restore) =
    SimulationAdapter("rc.v1", digest(model), step, (p, s) -> write(p, encode(s)), load, inspect)

@testset "Cooperative pause, exclusive continuation and rollback" begin
    mktempdir() do dir
        a = adapter()
        original = Circuit(0, 0.0, Float64[])
        h0 = start_simulation!(dir, a, original)
        @test_throws ErrorException start_simulation!(dir, a, original)
        signal = Ref("")
        controlled = adapter(step=function (s)
            advance!(s)
            if s.index == 2
                @test_throws ErrorException resume_simulation!(dir, a, 3)
                signal[] = request_pause!(dir)
            end
            return true
        end)
        request_pause!(dir)
        @test_throws ErrorException migrate_simulation!(dir, a, h0, simulation_revision(), (s,h)->true)
        @test simulation_status(dir) == h0
        paused = resume_simulation!(dir, a, 6)
        @test paused.index == 0
        h = resume_simulation!(dir, controlled, 6; expected=paused.generation)
        @test h.index == 2
        @test h.pause == signal[]
        @test read_simulation(dir,a).voltage ≈ 10 * (1 - exp(-0.5))
        @test original.index == 0
        @test_throws ErrorException resume_simulation!(dir, a, 6; expected=h0.generation)
        @test_throws ArgumentError resume_simulation!(dir, adapter(model="changed"), 6)
        @test_throws ErrorException resume_simulation!(dir, adapter(step=s->false), 6)
        @test_throws ErrorException resume_simulation!(dir, adapter(step=s->true), 6)
        @test_throws ErrorException resume_simulation!(dir, adapter(load=p->original), 6)
        dest = simulation_revision()
        @test_throws ErrorException migrate_simulation!(dir, a, h, merge(dest, (solver="wrong",)), (s,h)->true)
        @test_throws ErrorException migrate_simulation!(dir, a, h, dest, (s,h)->false)
        @test_throws ErrorException migrate_simulation!(dir, a, h, dest, (s,h)->error("injected rejection"))
        @test_throws ErrorException migrate_simulation!(dir, a, h, dest,
            (s,h)->(s.voltage = 0.0; true))
        destructive = adapter(load=p->begin
            state = restore(p)
            write(p, "damaged")
            state
        end)
        @test_throws ErrorException resume_simulation!(dir, destructive, 3)
        @test simulation_status(dir) == h
        @test read_simulation(dir,a).index == 2
        h3 = migrate_simulation!(dir, a, h, dest, (s,h)->s.index == 3 && s.power[end] == 0)
        @test h3.parent == h.generation
        @test_throws ErrorException migrate_simulation!(dir, a, h, dest, (s,h)->true)
        final = adapter(step=s->begin
            advance!(s)
            s.index == 6 && (signal[] = request_pause!(dir))
            true
        end)
        hf = resume_simulation!(dir,final,6)
        @test hf.pause == signal[]
        control = Circuit(0,0.0,Float64[])
        foreach(_->advance!(control), 1:6)
        @test encode(read_simulation(dir,a)) == encode(control)
        write(joinpath(dir, hf.payload * ".checkpoint"), "broken")
        @test_throws ErrorException read_simulation(dir,a)
        @test_throws ErrorException resume_simulation!(dir,a,7)
        write(joinpath(dir,"HEAD"),"wrong\nstale")
        @test_throws ErrorException simulation_status(dir)
    end
end

@testset "Relative paths remain bound during callbacks" begin
    mktempdir() do parent
        mkpath(joinpath(parent,"other","run"))
        cd(parent) do
            a = adapter(step=s->begin
                cd(joinpath(parent,"other"))
                advance!(s)
            end)
            h = start_simulation!("run", a, Circuit(0,0.0,Float64[]);target=1)
            @test h.index == 1
            @test !isfile(joinpath(parent,"other","run","HEAD"))
            @test simulation_status(joinpath(parent,"run")) == h
        end
    end
end

if AIMORA.solver_available()
    @testset "Physical checkpoint owners" begin
        E = AIMORA.EMTStudy
        for make in (E.configure_extended_vsc, E.configure_three_phase_vsc,
                     E.configure_battery_transient)
            initial = make()
            adapter = make === E.configure_battery_transient ?
                E.battery_simulation(initial) : E.converter_simulation(initial)
            mktempdir() do dir
                h = start_simulation!(dir, adapter, initial; target=1)
                @test h.index == 1
                if make !== E.configure_battery_transient
                    crossed = read_simulation(dir, adapter)
                    crossed.pwm_tasks[1].write = crossed.pwm_tasks[2].write
                    @test_throws ArgumentError adapter.inspect(crossed)
                    detached = read_simulation(dir, adapter)
                    detached.scheduler.tasks = deepcopy(detached.scheduler.tasks)
                    @test_throws ArgumentError adapter.inspect(detached)
                end
                if make === E.configure_three_phase_vsc
                    @test_throws ArgumentError adapter.inspect(E.CausalThreePhaseVSCIntegrator(initial))
                    @test_throws ErrorException migrate_simulation!(dir, adapter, h,
                        simulation_revision(), (s,r)->(s.scheduler.origin_s += 1e-6; true))
                    @test simulation_status(dir) == h
                end
                @test resume_simulation!(dir, adapter, 2).index == 2
                control = make()
                @test adapter.advance!(control)
                @test adapter.advance!(control)
                @test adapter.inspect(read_simulation(dir, adapter)) == adapter.inspect(control)
            end
        end
    end
    @testset "Portable circuit continuation through a switch" begin
        E = AIMORA.EMTStudy
        lines = ["BEGIN NEW DATA CASE", "0.0001 0.0008",
            "source supply source 1.0e8 1.0 60.0 0.0 1.0",
            "bergeron_line feeder source bus 2.0 0.0002 0.0001 0.8",
            "resistor load bus 0 2.5", "time_switch tie bus 0 0.0004 0.002 false 20.0 0.0",
            "over16_output VOUT bus", "END"]
        prepared = E.prepare_emt_study(AIMORA.DeckParser.parse_deck_lines(lines; source="test circuit");
            dt_s=0.0001, t_end_s=0.0008)
        inputs = (project_signature_sha256=digest(join(lines, '\n')),
            model_signature_sha256=digest("source-line-load-switch"),
            settings_signature_sha256=digest("dt=1e-4;end=8e-4"))
        for mode in ((;), (; hybrid_factory=w->E.configure_emt_hybrid_execution(w),
                          task_program_signature_sha256=digest("no tasks"),
                          event_program_signature_sha256=digest("default devices")))
            a = E.circuit_simulation(prepared; inputs..., mode...)
            mktempdir() do directory
                first = start_simulation!(directory, a.adapter, a.initial; target=3)
                pause = request_pause!(directory)
                stopped = resume_simulation!(directory, a.adapter, 8)
                @test stopped.index == 3 && stopped.pause == pause
                @test stopped.payload == first.payload
                h = resume_simulation!(directory, a.adapter, 8; expected=stopped.generation)
                @test h.index == 8
                resumed = read_simulation(directory, a.adapter)
                @test a.adapter.inspect(resumed) == (8, h.state)
                for _ in 1:8
                    @test a.adapter.advance!(a.initial)
                end
                # Reconstruction can incur another backend factorization.
                # All public physical, discrete, history and output fields must agree.
                direct = a.initial
                if !isempty(mode)
                    @test resumed.occurrences == direct.occurrences
                    resumed = resumed.workspace
                    direct = direct.workspace
                end
                @test E._portable_emt_state_inventory(resumed).signature_sha256 ==
                      E._portable_emt_state_inventory(direct).signature_sha256
            end
        end
    end
end
end
