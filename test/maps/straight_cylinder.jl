using CoordinateMaps
using CoordinateMaps: to_cartesian, DF, J, g♭, g♯
using LinearAlgebra
using Test
import ForwardDiff

@testset "closed form, $T" for T in (Float32, Float64, BigFloat), L in (3, 7 // 10)

    map = StraightCylinder(T(L))
    rtol = 10 * eps(T)
    for q in (T[11 // 10, 1 // 5, 7 // 10], T[-2, -1 // 3, -40])
        slope = L / (2 * T(π))
        @test to_cartesian(map, q) ≈ [q[1], q[2], slope * q[3]] rtol=rtol
        @test DF(map, q) ≈ Diagonal([1, 1, slope]) rtol=rtol
        @test J(map, q) ≈ slope rtol=rtol
        @test g♭(map, q) ≈ Diagonal([1, 1, slope^2]) rtol=rtol
        @test g♯(map, q) ≈ Diagonal([1, 1, 1 / slope^2]) rtol=rtol
    end
    # one turn of ζ is one length
    @test to_cartesian(map, T[0, 0, 2 * T(π)])[3] ≈ L rtol=rtol
end

@testset "length" begin
    for L in (0, -1, 0.0, -0.0, -2.0, Inf, -Inf, NaN, 0.0f0, big"-1.0")
        @test_throws r"^ArgumentError: the length of the cylinder" StraightCylinder(L)
    end
    @test StraightCylinder(3) === StraightCylinder(3.0)
    @test StraightCylinder(3 // 2) === StraightCylinder(1.5)
    @test StraightCylinder(3.0f0) isa StraightCylinder{Float32}
    @test StraightCylinder(big"3.0") isa StraightCylinder{BigFloat}
    for L in (ForwardDiff.Dual(3.0, 1.0), ForwardDiff.Dual(NaN, 1.0), 3.0 + 0.0im)
        @test_throws r"^ArgumentError: the length of the cylinder must be a real number" StraightCylinder(L)
    end
end
