using CoordinateMaps
using CoordinateMaps: DF
using GeometricBase: interface_violations
using LinearAlgebra
using OffsetArrays: OffsetArray, OffsetVector
using StaticArrays
using Test
import ForwardDiff

include("helpers/maps.jl")

# The cylindrical map with one fault.
struct Faulty{fault} <: AbstractReferenceMap end
CoordinateMaps.at(::Faulty, ζ) = sincos(ζ)
CoordinateMaps.to_cartesian(::Faulty, (s, c), q¹, q²) = SVector(q¹ * c, -q¹ * s, q²)
CoordinateMaps.to_cartesian(::Faulty{:vector}, (s, c), q¹, q²) = [q¹ * c, -q¹ * s, q²]
CoordinateMaps.to_cartesian(::Faulty{:tuple}, (s, c), q¹, q²) = (q¹ * c, -q¹ * s, q²)
function CoordinateMaps.to_cartesian(::Faulty{:named}, (s, c), q¹, q²)
    (x = q¹ * c, y = -q¹ * s, z = q²)
end
CoordinateMaps.to_cartesian(::Faulty{:plane}, (s, c), q¹, q²) = SVector(q¹ * c, -q¹ * s)
function CoordinateMaps.to_cartesian(::Faulty{:offset_vector}, (s, c), q¹, q²)
    OffsetVector([q¹ * c, -q¹ * s, q²], -1)
end
CoordinateMaps.to_cartesian(::Faulty{:both}, (s, c), q¹, q²) = [q¹ * c, -q¹ * s, q²]
CoordinateMaps.DF(::Faulty, data, q¹, q²) = DF(Cylindrical(), data, q¹, q²)
function CoordinateMaps.DF(::Faulty{:offset_matrix}, data, q¹, q²)
    OffsetArray(DF(Cylindrical(), data, q¹, q²), -1, -1)
end
function CoordinateMaps.DF(::Faulty{:named_tangents}, data, q¹, q²)
    F = DF(Cylindrical(), data, q¹, q²)
    return (t₁ = F[:, 1], t₂ = F[:, 2], t₃ = F[:, 3])
end
CoordinateMaps.DF(::Faulty{:both}, data, q¹, q²) = DF(Faulty{(3, -1.0)}(), data, q¹, q²)
CoordinateMaps.DF(::Faulty{:matrix}, data, q¹, q²) = Matrix(DF(Cylindrical(), data, q¹, q²))
CoordinateMaps.DF(::Faulty{:transpose}, data, q¹, q²) = DF(Cylindrical(), data, q¹, q²)'
function CoordinateMaps.DF(::Faulty{:columns}, data, q¹, q²)
    DF(Cylindrical(), data, q¹, q²)[:, SVector(1, 2)]
end
function CoordinateMaps.DF(::Faulty{:tangents}, data, q¹, q²)
    Tuple(eachcol(DF(Cylindrical(), data, q¹, q²)))
end
function CoordinateMaps.DF(::Faulty{fault}, data, q¹, q²) where {fault}
    fault isa Tuple || return DF(Cylindrical(), data, q¹, q²)
    # a fault (i, factor) multiplies the column i
    i, factor = fault
    return DF(Cylindrical(), data, q¹, q²) *
           Diagonal(SVector(ntuple(k -> k == i ? factor : 1.0, 3)))
end

points(T) = [T[11 // 10, 1 // 5, 7 // 10], T[2, -1 // 3, -5], T[1 // 2, 0, 0], T[3, 1, 40]]
summary_of(found) = [(v.f, v.kind) for v in found]

@testset "correct maps, $T" for T in (Float32, Float64, BigFloat)
    for map in (Skew(), StraightCylinder(T(3)), Cylindrical(), GFrame(frame_data(T, 1, 3)...),
        GFrame(frame_data(T, -1, 5)...), Faulty{:none}())
        @test isempty(interface_violations(map, points(T)))
    end
end

@testset "kinds of points" begin
    for q in ([1, 0, 2], Real[1, 0.5, 2], Real[1.0f0, 0, 2],
        Real[UInt64(1), Int64(-1), Int64(0)], SVector(1.0f0, 0.5f0, 2.0f0))
        @test isempty(interface_violations(Cylindrical(), [q]))
        @test !isempty(interface_violations(Faulty{(3, -1.0)}(), [q]))
    end
    @test isempty(interface_violations(Cylindrical(), (q for q in points(Float64))))
    @test_throws r"^ArgumentError: interface_violations needs at least one point" interface_violations(
        Cylindrical(), [])
    # a polynomial map keeps integers
    @test isempty(interface_violations(Skew(), [[1, 0, 2]]))
    @test_throws r"^DimensionMismatch: a point has the 3 coordinates" interface_violations(
        Cylindrical(), [[1.0, 2.0]])
    @test_throws r"^ArgumentError: offset arrays" interface_violations(
        Cylindrical(), [OffsetVector([1.0, 2.0, 3.0], -1)])
end

@testset "wrong derivatives" begin
    q = points(Float64)[1:1]
    for i in 1:3, factor in (-1.0, 1 + 1e-10)

        violation = only(interface_violations(Faulty{(i, factor)}(), q))
        @test (violation.f, violation.kind) == (:DF, :derivative)
        @test startswith(violation.detail, "column $i at [1.1, 0.2, 0.7]")
    end
    # below the bound of 1000 eps
    @test isempty(interface_violations(Faulty{(3, 1 + 1e-14)}(), q))
    # the size of the position is part of the bound
    @test isempty(interface_violations(Faulty{(1, 1 + 1e-10)}(), [[1.1, 1e6, 0.7]]))
    found = interface_violations(Faulty{:transpose}(), q)
    @test !isempty(found) && all(==((:DF, :derivative)), summary_of(found))
    @test any(v -> startswith(v.detail, "column 1"), found)
    # one entry for each point with a fault
    @test length(interface_violations(Faulty{(3, -1.0)}(), points(Float64))) == 4
    @test summary_of(interface_violations(Faulty{(1, NaN)}(), q)) == [(:DF, :derivative)]
end

@testset "wrong types" begin
    q = points(Float64)[1:1]
    cases = [(:vector, :to_cartesian, "Vector"), (:tuple, :to_cartesian, "Tuple"),
        (:named, :to_cartesian, "@NamedTuple"), (:plane, :to_cartesian, "SVector{2"),
        (:offset_vector, :to_cartesian, "OffsetVector"),
        (:matrix, :DF, "Matrix"), (:columns, :DF, "SMatrix{3, 2"),
        (:tangents, :DF, "Tuple"), (:named_tangents, :DF, "@NamedTuple"),
        (:offset_matrix, :DF, "Offset")]
    for (fault, f, type) in cases
        violation = only(interface_violations(Faulty{fault}(), q))
        @test (violation.f, violation.kind) == (f, :type)
        @test occursin(type, violation.detail)
    end
    # A position that is a `Vector` does not stop the comparison with the derivative.
    @test summary_of(interface_violations(Faulty{:both}(), q)) ==
          [(:to_cartesian, :type), (:DF, :derivative)]
end
