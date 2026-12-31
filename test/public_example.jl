# Public example only. Run separately from the package suite with CSV and output directory.
using AIMORA
using Test
using Printf
const INV = AIMORA.Inverter
archive, out = ARGS
mkpath(out)
@test !AIMORA.solver_status().available
rows = INV.simulate_inverter()
INV.write_inverter_csv(joinpath(out, "inverter.csv"), rows)
recorded = readlines(archive)
@test length(rows) == 7501
@test length(recorded) == length(rows) + 1
@test first(recorded) == "time_s,id_pu,iq_pu,id_ref_pu,iq_ref_pu,p_pu,q_pu,p_ref_pu,q_ref_pu"
archive_error = maximum(eachindex(rows)) do i
    expected = parse.(Float64, split(recorded[i+1], ','))
    @test length(expected) == 9
    maximum(abs(rows[i][j] - expected[j]) for j in 1:9)
end

# For a stiff grid and unsaturated, decoupled PI control, the two real roots
# of L*s^2 + Kp*s + Ki give the continuous active-power tracking error.
function exact_power(t, p)
    t <= p.step_time_s && return p.p_ref_0_pu
    tau = t - p.step_time_s
    d = sqrt(p.kp_i^2 - 4*p.l_filter_h*p.ki_i)
    a = (-p.kp_i + d)/(2*p.l_filter_h)
    b = (-p.kp_i - d)/(2*p.l_filter_h)
    e = (a*exp(a*tau) - b*exp(b*tau))/(a-b)
    p.p_ref_1_pu - (p.p_ref_1_pu - p.p_ref_0_pu)*e
end

open(joinpath(out, "comparison.md"), "w") do io
    println(io, "Maximum absolute difference from the nine-column archive (native units) = ", archive_error)
    println(io, "\n| P start → end (pu) | Q (pu) | Δt (µs) | Max P error (pu) | Max Q error (pu) | Warm run (s) |")
    println(io, "|---|---|---|---|---|---|")
    @test archive_error <= 1e-8
    for (p0, p1, q) in ((0.45,0.45,0.1), (0.45,0.85,0.1), (0.85,0.45,0.1),
                        (0.20,0.40,0.0), (0.60,0.30,-0.1))
        p = INV.InverterParams(p_ref_0_pu=p0, p_ref_1_pu=p1, q_ref_pu=q)
        for dt in (20e-6, 10e-6)
            run = @timed INV.simulate_inverter(; p, dt)
            pe = maximum(abs(r[6] - exact_power(r[1], p)) for r in run.value)
            qe = maximum(abs(r[7] - q) for r in run.value)
            @printf(io, "| %.2f → %.2f | %.2f | %.0f | %.8g | %.8g | %.6f |\n",
                    p0,p1,q,dt*1e6,pe,qe,run.time)
            # Absolute screening bounds include the RK4 stage at the reference discontinuity.
            @test pe <= (p0 == p1 ? 1e-10 : 0.01)
            @test qe <= 1e-10
        end
    end
end
