module CoordinateMapsForwardDiffExt

using CoordinateMaps: CoordinateMaps, AbstractReferenceMap
using ForwardDiff: ForwardDiff
using GeometricBase: GeometricBase

"""
    interface_violations(map::AbstractReferenceMap, points)

The ways in which `map` breaks the contract of [`AbstractReferenceMap`](@ref) at the `points`, each a
vector ``(q^1, q^2, ζ)``. The method needs `ForwardDiff` to be loaded. A map that meets its contract
gives an empty vector. Each entry has the fields `f`, `kind` and `detail`:

- `kind = :derivative`: a column of `DF` differs from the derivative of `to_cartesian` by more than
  1000 `eps`, relative to the norm of this derivative plus the norm of the position. `f` is `:DF`, and
  `detail` names the column, the point and the difference.
- `kind = :type`: the position is no static vector of length 3 (`f` is `:to_cartesian`), or the matrix is
  no static matrix of size 3 × 3 (`f` is `:DF`).

The derivative is not compared at a point where the position is no vector of length 3, where the
tangents are no matrix of size 3 × 3, or where the indices of the matrix do not start at 1. Without a
point, the function throws an `ArgumentError`.
"""
function GeometricBase.interface_violations(map::AbstractReferenceMap, points)
    return CoordinateMaps.map_violations(ForwardDiff.jacobian, map, points)
end

end
