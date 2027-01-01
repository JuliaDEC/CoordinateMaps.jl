using CoordinateMaps
using CoordinateMaps: to_cartesian, DF
using LinearAlgebra
using OffsetArrays: OffsetArray
using StaticArrays
using Test
import ForwardDiff

include("../helpers/maps.jl")

# The errors of the position and of the tangents at `q`, relative to the norms of the closed form.
function errors(map, x, q)
    F = ForwardDiff.jacobian(x, q)
    return norm(to_cartesian(map, q) - x(q)) / norm(x(q)), norm(DF(map, q) - F) / norm(F)
end

@testset "interpolation, $T, nfp = $nfp, direction $d" for T in (Float32, Float64, BigFloat),
    (nfp, d) in ((1, 1), (2, 1), (3, 1), (3, -1), (4, 1), (4, -1), (5, 1), (5, -1))

    for n in (5, 9), offset in (0, 1 // 2, -3)

        map = GFrame(frame_data(T, d, nfp, n; offset)...)
        for q in (T[1 // 3, -1 // 4, 3 // 10], T[0, 0, 4], T[-2, 1, -3])
            position, tangents = errors(map, q -> frame_position(d, nfp, q), q)
            @test position ≤ 200 * eps(T)
            @test tangents ≤ 2000 * eps(T)
        end
    end
end

# For one and two field periods the data do not show the direction. Data that turn in the direction -1
# have 2/nfp more harmonics in the frame of the constructor, here 4 and 3 in place of 2.
@testset "data that turn in the other direction, nfp = $nfp" for (nfp, n) in ((1, 9), (
    2, 7))
    x(q) = frame_position(-1, nfp, q)
    q = [1 / 3, -1 / 4, 0.3]
    enough = GFrame(frame_data(Float64, -1, nfp, n)...)
    @test all(errors(enough, x, q) .≤ 2000 * eps())
    few = GFrame(frame_data(Float64, -1, nfp, n - 2)...)
    @test errors(few, x, q)[1] > 1e-4
    # both agree with the data at the samples
    ζ, axis, = frame_data(Float64, -1, nfp, n - 2)
    @test to_cartesian(few, [0.0, 0.0, ζ[2]]) ≈ axis[:, 2]
end

# Each data set alone can show the direction: the in-plane part of the others is zero.
@testset "direction from the data set $i" for i in 1:3
    for d in (1, -1)
        mask = [k == 3 || j == i for k in 1:3, j in 1:3]
        map = GFrame(frame_data(ζ -> mask .* frame_columns(d, 3, ζ), frame_angles(Float64, 3, 5), 3)...)
        x(q) = (mask .* frame_columns(d, 3, q[3])) * [1, q[1], q[2]]
        @test all(errors(map, x, [0.7, 0.4, 0.3]) .≤ 2000 * eps())
    end
end

# U = exp(cos(nfp ζ)) has the Fourier coefficients I_m(1) ≤ e^(1/4) / (2^m m!). The bounds are those of the
# documentation, 2 Σ |Û_m| and 2 nfp Σ |m| |Û_m| over |m| > K.
@testset "error for data with all harmonics" begin
    nfp = 3
    x(ζ) = [cos(ζ) * exp(cos(nfp * ζ)), sin(ζ) * exp(cos(nfp * ζ)), 0]
    columns(ζ) = [x(ζ) [0, 0, 1] [0, 0, 1]]
    coefficient(m) = exp(1 / 4) / (2.0^m * factorial(m))
    for K in 1:5
        map = GFrame(frame_data(columns, frame_angles(Float64, nfp, 2K + 1), nfp)...)
        bound = 4 * sum(coefficient, (K + 1):20)
        slope_bound = 4 * nfp * sum(m -> m * coefficient(m), (K + 1):20)
        points = range(0, 2; length = 23)
        error = maximum(ζ -> norm(to_cartesian(map, [0, 0, ζ]) - x(ζ)), points)
        slope = maximum(points) do ζ
            norm(DF(map, [0, 0, ζ])[:, 3] - ForwardDiff.derivative(x, ζ))
        end
        @test bound / 100 < error ≤ bound
        @test slope_bound / 100 < slope ≤ slope_bound + bound
    end
end

@testset "one point per field period" begin
    column(x...) = reshape(collect(Float64, x), 3, 1)
    circle = GFrame([0.0], column(2, 0, 0), column(1, 0, 0), column(0, 0, -1), 1)
    @test to_cartesian(circle, [0.5, 0.25, 1.0]) ≈ [2.5cos(1), 2.5sin(1), -0.25]
    @test DF(circle, [0.5, 0.25, 1.0]) ≈ [cos(1) 0 -2.5sin(1); sin(1) 0 2.5cos(1); 0 -1 0]
end

@testset "size and rounding of the data, $T" for T in (Float32, Float64)
    ζ, axis, N, B, nfp = frame_data(T, 1, 3)
    q = T[0, 0, 1]
    for scale in T.((1e-3, 1e3, 1e8))
        map = GFrame(ζ, scale * axis, N, B, nfp)
        @test to_cartesian(map, q) ≈ scale * frame_position(1, 3, q) rtol=200 * eps(T)
        @test GFrame(ζ, axis, scale * N, B, nfp) isa GFrame{T}
    end
    # a data set of zeros has no size
    flat = GFrame(ζ, zero(axis), N, B, nfp)
    @test to_cartesian(flat, q) == [0, 0, 0]
end

@testset "data with 12 digits" begin
    rounded(x) = round.(x; sigdigits = 12)
    ζ, axis, N, B, nfp = frame_data(Float64, 1, 3)
    map = GFrame(rounded(ζ), rounded(axis), rounded(N), rounded(B), nfp)
    @test to_cartesian(map, [0.1, 0.2, 1.0]) ≈ frame_position(1, 3, [0.1, 0.2, 1.0]) rtol=1e-10
end

@testset "data of several number types" begin
    ζ, axis, N, B, nfp = frame_data(Float64, 1, 3)
    map = GFrame(ζ, axis, N, B, nfp)
    @test map isa GFrame{Float64}
    @test GFrame([0.0f0], [2.0; 0; 0;;], [1.0f0; 0; 0;;], [0; 0; -1;;], 1) isa
          GFrame{Float64}
    @test GFrame(ζ, axis, N, B, Int8(nfp)) isa GFrame{Float64}
    @test GFrame([0], [2; 0; 0;;], [1; 0; 0;;], [0; 0; -1;;], 1) isa GFrame{Float64}
    # An abstract element type would hide the precision of an entry.
    for S in (Real, AbstractFloat, Union{Float32, Float64}, Any, Union{Missing, Float64}),
        i in 1:4

        data = Any[ζ, axis, N, B]
        data[i] = convert(AbstractArray{S}, data[i])
        @test_throws r"^ArgumentError: the data of a G-frame must be real" GFrame(data..., nfp)
    end
    @test_throws r"^ArgumentError: the data of a G-frame must be real" GFrame(
        fill("0", 5), fill("0", 3, 15), fill("0", 3, 15), fill("0", 3, 15), nfp)
    @test_throws r"^ArgumentError: the data of a G-frame must be real" GFrame(
        ζ, complex(axis), N, B, nfp)
    @test_throws r"^ArgumentError: the data of a G-frame must be real" GFrame(
        ForwardDiff.Dual.(ζ, 1.0), axis, N, B, nfp)
end

@testset "the map keeps no data of the caller" begin
    data = frame_data(Float64, 1, 3)
    map = GFrame(data...)
    before = to_cartesian(map, [0.1, 0.2, 0.3])
    foreach(V -> fill!(V, 0), data[1:4])
    @test to_cartesian(map, [0.1, 0.2, 0.3]) == before
end

@testset "data that are not periodic, $T" for T in (Float32, Float64)
    ζ, axis, N, B, nfp = frame_data(T, 1, 3)
    for period in 2:3, i in 1:3

        shift = T(1 // 1000) * [fld1(j, 5) == period for _ in 1:3, j in 1:15]
        sets = ntuple(k -> (axis, N, B)[k] + (k == i) * shift, 3)
        @test_throws r"^ArgumentError: .*not periodic" GFrame(ζ, sets..., nfp)
        # a large curve does not hide the fault of a vector
        i == 1 && continue
        @test GFrame(ζ, 1000 * axis, N, B, nfp) isa GFrame{T}
        @test_throws r"^ArgumentError: .*not periodic" GFrame(ζ, 1000 * sets[1], sets[2:3]..., nfp)
    end
end

@testset "one wrong entry, $T" for T in (Float32, Float64)
    for column in 1:15, set in 1:3

        data = frame_data(T, -1, 3)
        data[set + 1][fld1(column, 5), column] += T(1 // 1000)
        @test_throws r"^ArgumentError: .*not periodic" GFrame(data...)
    end
end

@testset "invalid data, $T" for T in (Float32, Float64)
    ζ, axis, N, B, nfp = frame_data(T, 1, 3)
    @test GFrame(ζ, axis, N, B, nfp) isa GFrame{T}
    changed(V, i, v) = (W = copy(V); W[i] = v; W)

    for v in T.((NaN, Inf, -Inf))
        for args in ((changed(ζ, 2, v), axis, N, B), (ζ, changed(axis, 2, v), N, B),
            (ζ, axis, changed(N, 7, v), B), (ζ, axis, N, changed(B, 45, v)))
            @test_throws r"^ArgumentError: .*finite" GFrame(args..., nfp)
        end
    end
    for j in (2, 5), δ in T.((1 // 100, -1 // 100))

        @test_throws r"^ArgumentError: .*equal steps" GFrame(
            changed(ζ, j, ζ[j] + δ), axis, N, B, nfp)
    end
    @test_throws r"^ArgumentError: .*equal steps" GFrame(ζ / 2, axis, N, B, nfp)
    @test_throws r"^ArgumentError: .*equal steps" GFrame(reverse(ζ), axis, N, B, nfp)

    for args in ((ζ, axis[:, 1:5], N, B), (ζ, axis, N[:, 1:14], B), (
        ζ, axis, N, permutedims(B)),
        (ζ, axis[1:2, :], N, B))
        @test_throws r"^DimensionMismatch: .*\(3, 15\)" GFrame(args..., nfp)
    end
    @test_throws r"^DimensionMismatch: .*\(3, 5\)" GFrame(ζ, axis, N, B, 1)
    @test_throws r"^ArgumentError: offset arrays" GFrame(
        OffsetArray(ζ, -1), axis, N, B, nfp)
    @test_throws r"^ArgumentError: offset arrays" GFrame(
        ζ, OffsetArray(axis, 0, 1), N, B, nfp)

    for wrong in (0, -1)
        @test_throws r"^ArgumentError: the number of field periods" GFrame(
            ζ, axis, N, B, wrong)
    end
    @test_throws r"^ArgumentError: .*odd" GFrame(frame_data(T, 1, 3, 4)...)
    @test_throws r"^ArgumentError: .*odd" GFrame(
        T[], zeros(T, 3, 0), zeros(T, 3, 0), zeros(T, 3, 0), 3)
end
