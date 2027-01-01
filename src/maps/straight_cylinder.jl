"""
    StraightCylinder(L)

The map ``(q^1, q^2, Lζ/2π)``: a periodic cylinder of the length `L`, which is one turn of `ζ`.
Its Jacobian is ``L/2π``.

The length must be positive and finite; another one throws an `ArgumentError`. An integer or a
rational length becomes a floating-point number. A dual or a complex number throws an `ArgumentError`.

```jldoctest
julia> cylinder = StraightCylinder(3);

julia> CoordinateMaps.to_cartesian(cylinder, [0.5, 0.25, π])
3-element StaticArraysCore.SVector{3, Float64} with indices SOneTo(3):
 0.5
 0.25
 1.5
```
"""
struct StraightCylinder{T <: AbstractFloat} <: AbstractReferenceMap
    L::T

    function StraightCylinder(L::Number)
        length = float(L)
        length isa AbstractFloat || throw(ArgumentError(
            "the length of the cylinder must be a real number with a floating-point type, " *
            "not a $(typeof(L))"))
        isfinite(L) && L > 0 || throw(ArgumentError(
            "the length of the cylinder must be positive and finite, not $L"))
        return new{typeof(length)}(length)
    end
end

slope(map::StraightCylinder{T}) where {T} = map.L / (2 * T(π))

at(::StraightCylinder, ζ) = ζ

to_cartesian(map::StraightCylinder, ζ, q¹, q²) = SVector(q¹, q², slope(map) * ζ)

function DF(map::StraightCylinder{T}, ζ, q¹, q²) where {T}
    R = promote_type(T, typeof(ζ), typeof(q¹), typeof(q²))
    return SMatrix{3, 3, R}(1, 0, 0, 0, 1, 0, 0, 0, slope(map))
end
