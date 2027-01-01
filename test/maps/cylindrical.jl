using CoordinateMaps
using CoordinateMaps: to_cartesian, DF, J, g♭, g♯
using LinearAlgebra
using Test

@testset "closed form, $T" for T in (Float32, Float64, BigFloat)
    map = Cylindrical()
    rtol = 20 * eps(T)
    for q in (T[11 // 10, 1 // 5, 7 // 10], T[3, 1, 40], T[-1, 1 // 5, -5])
        s, c = sincos(q[3])
        @test to_cartesian(map, q) ≈ [q[1] * c, -q[1] * s, q[2]] rtol=rtol
        @test DF(map, q) ≈ [c 0 -q[1]*s; -s 0 -q[1]*c; 0 1 0] rtol=rtol
        @test J(map, q) ≈ q[1] rtol=rtol
        @test g♭(map, q) ≈ Diagonal([1, 1, q[1]^2]) rtol=rtol
        @test g♯(map, q) ≈ Diagonal([1, 1, 1 / q[1]^2]) rtol=rtol
    end
end

@testset "the axis q¹ = 0" begin
    q = [0.0, 0.1, 0.2]
    @test J(Cylindrical(), q) == 0
    @test !all(isfinite, g♯(Cylindrical(), q))
    @test all(isfinite, DF(Cylindrical(), q))
end
