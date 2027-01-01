using CoordinateMaps
using CoordinateMaps: at, to_cartesian, DF, J, g♭, g♯
using LinearAlgebra
using OffsetArrays: OffsetVector
using StaticArrays
using Test
import ForwardDiff

include("helpers/allocations.jl")
include("helpers/maps.jl")

const FUNCTIONS = (to_cartesian, DF, J, g♭, g♯)
function all_maps(T)
    (Skew(), StraightCylinder(T(3)), Cylindrical(),
        GFrame(frame_data(T, 1, 3)...), GFrame(frame_data(T, -1, 5)...))
end

@testset "names" begin
    for name in (:AbstractReferenceMap, :StraightCylinder, :Cylindrical, :GFrame)
        @test Base.isexported(CoordinateMaps, name)
    end
    for name in (:at, :to_cartesian, :DF, :J, :g♭, :g♯)
        @test Base.ispublic(CoordinateMaps, name)
        @test !Base.isexported(CoordinateMaps, name)
    end
    @test isempty(Docs.undocumented_names(CoordinateMaps))
    parent = supertype(AbstractReferenceMap)
    @test nameof(parent) === :AbstractCoordinateMap
    @test nameof(parentmodule(parent)) === :FunctionSpacesBase
end

@testset "metric and Jacobian, $T" for T in (Float32, Float64, BigFloat)
    for q in (T[3 // 10, -7 // 10, 6 // 5], T[-2, 1 // 3, 1 // 2], T[1 // 2, 1, -1 // 2])
        F = skew_tangents(q)
        rtol = 100 * eps(T)
        @test to_cartesian(Skew(), q) ≈ skew_position(q) rtol=rtol
        @test DF(Skew(), q) ≈ F rtol=rtol
        @test J(Skew(), q)≈dot(F[:, 1], cross(F[:, 2], F[:, 3])) atol=rtol * norm(F)^3
        @test g♭(Skew(), q)≈[dot(F[:, i], F[:, j]) for i in 1:3, j in 1:3] rtol=rtol
        # cond(F) < 10 at the three points
        @test g♯(Skew(), q)≈inv(transpose(F) * F) rtol=rtol * 10^2
        @test g♯(Skew(), q) * g♭(Skew(), q)≈I atol=rtol * 10^2
        @test J(Skew(), q) isa T
    end
    @test J(Skew(), T[1 // 2, 1, -1 // 2]) ≈ -11 // 4 rtol=100 * eps(T)
    @test J(Cylindrical(), T[-1, 1 // 5, 7 // 10]) ≈ -1 rtol=10 * eps(T)
end

@testset "data and point give the same result, $T" for T in (Float32, Float64, BigFloat)
    q = T[11 // 10, 1 // 5, 7 // 10]
    for map in all_maps(T), f in FUNCTIONS

        @test f(map, at(map, q[3]), q[1], q[2]) == f(map, q) == f(map, SVector{3}(q))
    end
end

@testset "points that are no points" begin
    for map in all_maps(Float64), f in FUNCTIONS

        for n in (0, 2, 4)
            @test_throws r"^DimensionMismatch: a point has the 3 coordinates" f(map, ones(n))
        end
        @test_throws r"^ArgumentError: offset arrays" f(map, OffsetVector([1.0, 2.0, 3.0], -1))
    end
end

@testset "number types of a point" begin
    for map in all_maps(Float64)[2:end], f in FUNCTIONS

        for q in ([1, 0, 2], Real[1, 0.5, 2], Any[1, 0.5f0, 2])
            value = @inferred f(map, SVector{3, Float64}(q))
            @test f(map, q) ≈ value
            @test eltype(f(map, q)) === Float64
        end
        @test eltype(f(map, [1 // 2, 1 // 3, 2 // 1])) === Float64
    end
    for map in (StraightCylinder(3.0f0), GFrame(frame_data(Float32, 1, 3)...)),
        f in FUNCTIONS

        @test eltype(f(map, [1.0, 0.5, 2.0])) === Float64
        @test eltype(f(map, [1, 0, 2])) === Float32
    end
    for map in (StraightCylinder(3.0), GFrame(frame_data(Float64, 1, 3)...)), f in FUNCTIONS

        @test eltype(f(map, Float32[1, 0.5, 2])) === Float64
    end
    # data of a lower precision than the coordinates in the plane
    for map in all_maps(Float32)[2:end], f in FUNCTIONS

        @test eltype(f(map, at(map, 0.7f0), 1.5, 0.5)) === Float64
    end
end

@testset "non-finite points" begin
    for map in all_maps(Float64)
        for i in 1:3
            q = [1.0, 0.5, 0.3]
            q[i] = NaN
            @test any(isnan, to_cartesian(map, q))
        end
    end
end

# The `sincos` of `BigFloat` gives `NaN` for an infinite angle, and no error.
@testset "infinite and NaN angles, $T" for T in (Float32, Float64, BigFloat)
    for map in (Cylindrical(), GFrame(frame_data(T, 1, 3)...)), f in FUNCTIONS

        @test_throws r"^DomainError with Inf:\nthe angle ζ must be finite" f(map, T[1, 0, Inf])
        @test_throws r"^DomainError with -Inf:\nthe angle ζ must be finite" f(map, T[1, 0, -Inf])
        @test any(isnan, f(map, T[1, 0, NaN]))
    end
    @test to_cartesian(StraightCylinder(T(3)), T[1, 0, Inf]) == [1, 0, Inf]
end

# An unsigned number has no negative: `-UInt8(1)` is 255.
@testset "unsigned coordinates" begin
    for map in all_maps(Float64)[2:end], f in FUNCTIONS

        for q in (Real[UInt8(1), 0.0, 0.0], Real[UInt8(2), UInt8(1), 0.7],
            UInt8[3, 1, 2], Real[UInt64(1), Int64(-1), 0.0])
            @test f(map, q) ≈ f(map, Float64.(q))
        end
    end
end

@testset "complex points use transpose, not adjoint" begin
    qc = [1.1 + 0.1im, 0.2 - 0.05im, 0.7 + 0.03im]
    for map in all_maps(Float64)
        F = DF(map, qc)
        @test g♭(map, qc) ≈ transpose(F) * F rtol=100 * eps()
        @test g♯(map, qc) ≈ inv(F) * transpose(inv(F)) rtol=100 * eps()
        @test g♯(map, qc) * g♭(map, qc) ≈ I atol=100 * eps()
    end
    # Complex-step differentiation of `g♭` requires the algebraic transpose.
    h = 1e-20
    cs = imag.(g♭(Cylindrical(), [1.1 + h * im, 0.2, 0.7])) ./ h
    ad = ForwardDiff.derivative(r -> g♭(Cylindrical(), [r, 0.2, 0.7]), 1.1)
    @test cs ≈ ad rtol=100 * eps()
end

# `N` and `B` almost parallel. The inverse of `g♭` would lose the square of the condition number.
@testset "inverse metric of an ill-conditioned frame, $T" for (T, δ) in (
    (Float32, 2.0f0^-8), (Float64, 2.0^-20))
    column(S, x...) = reshape(collect(S, x), 3, 1)
    frame(S) = GFrame(S[0], column(S, 2, 0, 0), column(S, 1, 0, 0), column(S, 1, 0, δ), 1)
    q = T[1 // 10, 1 // 5, 1]
    F = DF(frame(BigFloat), big.(q))
    κ = cond(Float64.(F))
    @test κ > 1 / δ
    @test g♯(frame(T), q)≈inv(transpose(F) * F) rtol=10 * κ * eps(T)
end

@testset "types, inference and allocations, $T" for T in (Float32, Float64)
    @test min_allocated(collect, 1:3) > 0      # the helper sees an allocation
    q = T[11 // 10, 1 // 5, 7 // 10]
    s = SVector{3}(q)
    dual = ForwardDiff.Dual{Nothing}.(s, one(T))
    for map in all_maps(T)
        @test to_cartesian(map, q) isa SVector{3, T}
        @test DF(map, q) isa SMatrix{3, 3, T}
        for f in FUNCTIONS, x in (q, s, dual)

            @test min_allocated(f, map, x) == 0
            @test isconcretetype(Base.promote_op(f, typeof(map), typeof(x)))
        end
    end
end

@testset "second derivatives by dual numbers, $T" for T in (Float32, Float64)
    q = T[11 // 10, 1 // 5, 7 // 10]
    closed = (skew_position, q -> [q[1], q[2], 3 * q[3] / (2 * T(π))],
        q -> [q[1] * cos(q[3]), -q[1] * sin(q[3]), q[2]],
        q -> frame_position(1, 3, q), q -> frame_position(-1, 5, q))
    for (map, x) in zip(all_maps(T), closed)
        D = ForwardDiff.jacobian(q -> vec(DF(map, q)), q)
        E = ForwardDiff.jacobian(q -> vec(ForwardDiff.jacobian(x, q)), q)
        @test norm(D - E) ≤ 2000 * eps(T) * (1 + norm(E))
        @test eltype(D) === T
    end
end
