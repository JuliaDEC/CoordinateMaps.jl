"""
    Cylindrical()

The map ``(q^1 \\cos ζ, -q^1 \\sin ζ, q^2)``: cylinder coordinates with the radius ``q^1``, the height
``q^2`` and an angle that turns ``y`` towards ``x``. Its Jacobian is ``q^1``, so the coordinates
``(q^1, q^2, ζ)`` are right-handed for ``q^1 > 0``.

At ``q^1 = 0`` the Jacobian is zero and the inverse metric is not finite. An infinite `ζ` throws a
`DomainError`.

```jldoctest
julia> CoordinateMaps.J(Cylindrical(), [2.0, 0.5, 0.0])
2.0
```
"""
struct Cylindrical <: AbstractReferenceMap end

function at(::Cylindrical, ζ)
    require_finite_angle(ζ)
    return sincos(ζ)
end

# The sine and the cosine are negated, not `q¹`, because an unsigned `q¹` has no negative.
to_cartesian(::Cylindrical, (s, c), q¹, q²) = SVector(q¹ * c, q¹ * -s, q²)

function DF(::Cylindrical, (s, c), q¹, q²)
    R = promote_type(typeof(s), typeof(q¹), typeof(q²))
    return SMatrix{3, 3, R}(c, -s, 0, 0, 0, 1, q¹ * -s, q¹ * -c, 0)
end
