using Test
using CabinThermal

@testset "CabinThermal.jl" begin
    @testset "Numerics" begin
        @test isapprox(bisect(x -> x^2 - 2.0, 0.0, 2.0), sqrt(2.0); atol=1e-10)
        @test isapprox(fixed_point(cos, 0.5), 0.7390851332; atol=1e-6)
        t = fixed_point(((a, b),) -> (0.5*(a + 2.0), 0.5*(b + 4.0)), (0.0, 0.0))
        @test isapprox(t[1], 2.0; atol=1e-6) && isapprox(t[2], 4.0; atol=1e-6)
    end

    @testset "Psychrometrics & ISA" begin
        @test isapprox(isa_pressure(0.0), 101325.0; rtol=1e-6)
        @test isapprox(isa_pressure(11278.0), 21662.0; rtol=1e-2)

        pr = air_props(293.15, 101325.0)
        @test 1.15 < pr.rho < 1.25
        @test 0.70 < pr.Pr < 0.75

        mix = mix_streams(1.0, 0.005, 30000.0, 1.0, 0.015, 50000.0)
        @test mix.m == 2.0 && mix.x == 0.010 && mix.h == 40000.0
    end

    @testset "Convection & Radiation" begin
        h_nat = natural_conv(300.0, 290.0, 101325.0, :vertical; Lc=2.0)
        @test 2.0 < h_nat < 6.0

        T_sky = T_sky_martin_berdahl(318.15, 23.2)
        @test 300.0 < T_sky < 318.15

        @test shgc_beam(1.0) == 0.86
        @test shgc_beam(0.0) == 0.0
    end

    @testset "Comfort & Compressible Flow" begin
        occ = human_heat_release(100, 21.0, 18.0)
        @test occ.P_sens > 0.0 && occ.P_lat > 0.0
        @test isapprox(occ.q_sens + occ.q_lat, 70.0; atol=1e-10)

        @test isapprox(co2_ppm(100, 100 * 282e-3 / 60.0), 1124.2; atol=1.0)
        @test stagnation_temp(216.65, 0.72) > 216.65
        @test bleed_temp(239.1, 7.0) > 400.0
    end
end
