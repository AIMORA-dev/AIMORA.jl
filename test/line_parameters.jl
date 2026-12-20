using AIMORA, Test
@testset "Public conductor geometry" begin
    L = AIMORA.LineParameters
    ids=[:A,:B,:C,:N]
    wires=[L.overhead_wire(i; resistance_ohm_m=.306/1609.344, gmr_m=.0244*.3048,
        diameter_m=.02,x_m=(i-1)*.6096,height_m=10.) for i in 1:4]
    line=L.modified_carson(:span,ids,wires,100.,60.,100.,zeros(4,4);source="SI input")
    @test size(line.z)==(4,4)
    @test real(line.z[1,1]-line.z[1,2])≈.306/1609.344
    @test imag(line.z[1,1]-line.z[1,2])≈2pi*60*2e-7*log(2/.0244)
    @test_throws ArgumentError L.overhead_wire(1;resistance_ohm_m=.1,gmr_m=.1,diameter_m=.02,x_m=0.,height_m=10.)
    @test size(L.overhead_primitive(:span,ids,wires,100.,60.,100.,zeros(4,4);source="SI input").y)==(4,4)
    cable=[L.CableGeometryConductor(.01,x,1.,1.72e-8,2.3,1.) for x in (-.15,0.,.15,.3)]
    @test size(L.cable_primitive(:run,ids,cable,85.,50.,100.;source="example").z)==(4,4)
end
