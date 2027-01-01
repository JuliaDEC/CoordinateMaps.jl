# Extending the package

A new map is a subtype of [`AbstractReferenceMap`](@ref) with three methods:

| method | result |
|:--|:--|
| [`CoordinateMaps.at(map, ζ)`](@ref CoordinateMaps.at) | everything that depends on ``ζ`` alone, in any form |
| [`CoordinateMaps.to_cartesian(map, data, q¹, q²)`](@ref CoordinateMaps.to_cartesian) | the position, a static vector of length 3 |
| [`CoordinateMaps.DF(map, data, q¹, q²)`](@ref CoordinateMaps.DF) | the tangents as columns, a static matrix of size 3 × 3 |

[`J`](@ref CoordinateMaps.J), [`g♭`](@ref CoordinateMaps.g♭), [`g♯`](@ref CoordinateMaps.g♯) and the
methods for a point follow from these. The methods accept numbers of any real type, dual numbers
included.

## A complete map

A twisted cylinder turns its cross-section `m` times over the length `L`:

```math
\mathbf f(q^1, q^2, ζ) = \bigl(q^1\cos mζ - q^2\sin mζ,\; q^1\sin mζ + q^2\cos mζ,\; Lζ/2π\bigr).
```

The sine and the cosine depend on ``ζ`` alone, so `at` computes them:

```@example extending
using CoordinateMaps, StaticArrays

struct TwistedCylinder{T <: AbstractFloat} <: AbstractReferenceMap
    L::T        # not an integer, because `T(π)` needs a floating-point type
    m::Int
end

slope(map::TwistedCylinder{T}) where {T} = map.L / (2 * T(π))

function CoordinateMaps.at(map::TwistedCylinder, ζ)
    s, c = sincos(map.m * ζ)
    return (; s, c, z = slope(map) * ζ)
end

CoordinateMaps.to_cartesian(::TwistedCylinder, (; s, c, z), q¹, q²) =
    SVector(q¹ * c - q² * s, q¹ * s + q² * c, z)

function CoordinateMaps.DF(map::TwistedCylinder, (; s, c), q¹, q²)
    m = map.m
    return @SMatrix [c -s -m*(q¹ * s + q² * c)
                     s c m*(q¹ * c - q² * s)
                     0 0 slope(map)]
end
nothing # hide
```

The other functions work at once. The twist does not change the volume, so the Jacobian is ``L/2π``:

```@example extending
map = TwistedCylinder(3.0, 2)
CoordinateMaps.J(map, [0.5, 0.2, 1.0]) ≈ 3 / 2π
```

## The shared test

With `ForwardDiff` loaded, `interface_violations` of `GeometricBase` compares `DF` with the derivative
of `to_cartesian` at the points that the caller gives, and tests the types of both. It returns an
empty vector for a correct map:

```@example extending
import ForwardDiff
using GeometricBase: interface_violations

points = [[0.5, 0.2, 1.0], [-1.0, 0.7, 4.0]]
interface_violations(map, points)
```

The tests of a package with a map hold this line, for each of its number types:

```julia
@test isempty(interface_violations(map, points))
```

A wrong sign in the third tangent shows what a violation looks like:

```@example extending
struct WrongSign <: AbstractReferenceMap end
CoordinateMaps.at(::WrongSign, ζ) = sincos(ζ)
CoordinateMaps.to_cartesian(::WrongSign, (s, c), q¹, q²) = SVector(q¹ * c, -q¹ * s, q²)
CoordinateMaps.DF(::WrongSign, (s, c), q¹, q²) = @SMatrix [c 0 q¹*s; -s 0 q¹*c; 0 1 0]

only(interface_violations(WrongSign(), points[1:1]))
```

The test sees the given points only, and it does not know which map was intended. Choose points
without a symmetry, such as ``ζ = 1`` and not ``ζ = 0``, and compare the position with a second formula
as well. The [docstring](@ref GeometricBase.interface_violations(::AbstractReferenceMap, ::Any)) gives
the kinds of entries and the tolerance.
