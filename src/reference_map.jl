"""
    AbstractReferenceMap <: AbstractCoordinateMap

A map ``\\mathbf f(q^1, q^2, ζ)`` from two coordinates in a plane and one angle to Cartesian space.

A subtype defines three methods:

- [`CoordinateMaps.at(map, ζ)`](@ref CoordinateMaps.at), the data of the map at the angle `ζ`;
- [`CoordinateMaps.to_cartesian(map, data, q¹, q²)`](@ref CoordinateMaps.to_cartesian), the position;
- [`CoordinateMaps.DF(map, data, q¹, q²)`](@ref CoordinateMaps.DF), the matrix of the three tangents.

[`J`](@ref CoordinateMaps.J), [`g♭`](@ref CoordinateMaps.g♭), [`g♯`](@ref CoordinateMaps.g♯) and the
methods for a point follow from these. With `ForwardDiff` loaded,
`GeometricBase.interface_violations(map, points)` tests a subtype against this contract.
"""
abstract type AbstractReferenceMap <: AbstractCoordinateMap end

"""
    at(map, ζ)

What `map` needs at the angle `ζ`, in a form that only the map knows. A caller that evaluates many
points at one angle calls `at` once and gives the result to [`to_cartesian`](@ref
CoordinateMaps.to_cartesian), [`DF`](@ref CoordinateMaps.DF), [`J`](@ref CoordinateMaps.J),
[`g♭`](@ref CoordinateMaps.g♭) and [`g♯`](@ref CoordinateMaps.g♯).
"""
function at end

"""
    to_cartesian(map, data, q¹, q²)
    to_cartesian(map, q)

The Cartesian position as an `SVector{3}`, with `data = at(map, ζ)`, or at the point
`q = (q¹, q², ζ)`.

A point is a vector with the indices 1 to 3. Another length throws a `DimensionMismatch`, and other
indices throw an `ArgumentError`. A `NaN` in a point passes to the result.
"""
function to_cartesian end

"""
    DF(map, data, q¹, q²)
    DF(map, q)

The derivative of [`to_cartesian`](@ref CoordinateMaps.to_cartesian) as an `SMatrix{3, 3}`. Its columns
are the tangents ``∂\\mathbf f/∂q^1``, ``∂\\mathbf f/∂q^2`` and ``∂\\mathbf f/∂ζ``.
"""
function DF end

"""
    J(map, data, q¹, q²)
    J(map, q)

The Jacobian: the determinant of [`DF`](@ref CoordinateMaps.DF), with its sign. It is positive where
the three tangents are right-handed.
"""
J(map::AbstractReferenceMap, data, q¹, q²) = det(DF(map, data, q¹, q²))

"""
    g♭(map, data, q¹, q²)
    g♭(map, q)

The metric ``\\mathrm{DF}^⊤ \\mathrm{DF}``, the matrix of the scalar products of the tangents.
"""
function g♭(map::AbstractReferenceMap, data, q¹, q²)
    F = DF(map, data, q¹, q²)
    return transpose(F) * F
end

"""
    g♯(map, data, q¹, q²)
    g♯(map, q)

The inverse of the metric [`g♭`](@ref CoordinateMaps.g♭), computed from the inverse of
[`DF`](@ref CoordinateMaps.DF). Where [`J`](@ref CoordinateMaps.J) is zero, the result is not finite, and
no error is thrown.
"""
function g♯(map::AbstractReferenceMap, data, q¹, q²)
    F̄ = inv(DF(map, data, q¹, q²))
    return F̄ * transpose(F̄)
end

to_cartesian(map::AbstractReferenceMap, q::AbstractVector) = at_point(to_cartesian, map, q)
DF(map::AbstractReferenceMap, q::AbstractVector) = at_point(DF, map, q)
J(map::AbstractReferenceMap, q::AbstractVector) = at_point(J, map, q)
g♭(map::AbstractReferenceMap, q::AbstractVector) = at_point(g♭, map, q)
g♯(map::AbstractReferenceMap, q::AbstractVector) = at_point(g♯, map, q)

function at_point(f::F, map, q) where {F}
    q¹, q², ζ = coordinates(q)
    return f(map, at(map, ζ), q¹, q²)
end

function coordinates(q)
    Base.require_one_based_indexing(q)
    length(q) == 3 ||
        throw(DimensionMismatch("a point has the 3 coordinates (q¹, q², ζ), not $(length(q))"))
    return q[1], q[2], q[3]
end

# The `sincos` of `BigFloat` gives `NaN` for an infinite angle, and no error. A `NaN` passes.
function require_finite_angle(ζ)
    isinf(ζ) && throw(DomainError(ζ, "the angle ζ must be finite"))
    return nothing
end
