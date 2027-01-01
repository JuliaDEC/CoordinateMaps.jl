# Conventions

**Coordinates.** A point is ``(q^1, q^2, ζ)``, in this order, as a vector with the indices 1 to 3. The
Cartesian components are ``(x, y, z)``.

**Angles.** ``ζ`` is in radians, and one full turn is ``2π``, also for a map with several field periods.
The coordinate ``z`` of the straight cylinder is ``Lζ/2π``, so the factor ``1/2π`` is in its tangent
and in its Jacobian.

**Directions.** With growing ``ζ``, the cylindrical map turns from ``y`` towards ``x``. This makes
``(q^1, q^2, ζ)`` with the radius and the height right-handed. A G-frame turns as its data do; for one
and two field periods see [the direction of a field period](@ref "The direction of a field period").

**Tangents.** The entry ``(i, j)`` of `DF` is ``∂x_i/∂q^j`` with ``q^3 = ζ``: the columns are the
tangents, and the rows the Cartesian components.

**Sign of the Jacobian.** [`J`](@ref CoordinateMaps.J) is ``\det \mathrm{DF}`` with its sign. The sign
says whether the coordinates are right-handed, and a change of sign shows where a map is not valid.

**Difference from ElectromagneticFields.** The package `ElectromagneticFields` has functions with the
names `to_cartesian`, `DF`, `J`, `g♭` and `g♯` for the same quantities of its fields. They are other
functions: their accessors take the field first and a time, as in `DF(field, t, ξ)`. Its `J` is the
volume element ``|\det \mathrm{DF}|``, without a sign. `ElectromagneticFields` exports its names and
this package does not, so both can be loaded in one session:

```julia
using ElectromagneticFields, CoordinateMaps
CoordinateMaps.J(map, q)      # with its sign
```

**Metric.** `g♭` has the entries ``g_{ij} = ∂_i\mathbf f·∂_j\mathbf f``, and `g♯` the entries ``g^{ij}``
of the inverse matrix. Both are in the basis of ``(q^1, q^2, ζ)``, with no normalisation.

**Mode numbers.** The harmonic ``k`` of a G-frame is ``\cos(k\,n_\mathrm{fp}ζ)`` and
``\sin(k\,n_\mathrm{fp}ζ)`` with ``k ≥ 0``. The package has no public access to the coefficients.

**Units.** The package has none. The position has the unit of the length ``L``, of ``q^1`` and ``q^2``,
or of the curve of a G-frame.
