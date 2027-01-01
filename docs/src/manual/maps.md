# The three maps

| map | position | Jacobian |
|:--|:--|:--|
| [`StraightCylinder(L)`](@ref StraightCylinder) | ``(q^1, q^2, Lζ/2π)`` | ``L/2π`` |
| [`Cylindrical()`](@ref Cylindrical) | ``(q^1\cos ζ, -q^1\sin ζ, q^2)`` | ``q^1`` |
| [`GFrame(ζ, axis, N, B, nfp)`](@ref GFrame) | ``\mathbf X_0(ζ) + q^1\mathbf N(ζ) + q^2\mathbf B(ζ)`` | affine in ``(q^1, q^2)`` |

The page [Frames, Jacobians and metrics](../mathematics/frames.md) derives the Jacobians.

- **The straight cylinder** is for problems in a periodic cylinder, such as a screw pinch. Its length
  must be positive and finite. It cannot be a dual number.
- **The cylindrical map** is for a torus around the ``z`` axis. It has no options. At ``q^1 = 0`` its
  Jacobian is zero, and the coordinates are left-handed for ``q^1 < 0``.
- **The G-frame** follows a closed curve, for a domain that is far from a circle around the ``z`` axis.
  It is valid where its Jacobian is not zero and keeps its sign. This holds in a neighbourhood of the
  curve if the Jacobian is not zero on the curve. [G-frames and their data](g_frame.md) describes its
  input.

## Functions

The names are short, so the package does not export them:

```@example maps
using CoordinateMaps
using CoordinateMaps: at, to_cartesian, DF, J, g♭, g♯
nothing # hide
```

| function | result |
|:--|:--|
| [`to_cartesian`](@ref CoordinateMaps.to_cartesian) | the position |
| [`DF`](@ref CoordinateMaps.DF) | the 3 × 3 matrix of the tangents |
| [`J`](@ref CoordinateMaps.J) | the determinant of `DF`, with its sign |
| [`g♭`](@ref CoordinateMaps.g♭) | the metric |
| [`g♯`](@ref CoordinateMaps.g♯) | the inverse metric |

Each has two forms. `DF(map, q)` takes a point, a vector with the three coordinates.
`DF(map, data, q¹, q²)` takes the result of [`at(map, ζ)`](@ref CoordinateMaps.at). It is the form for
a loop over many points at one angle, because a G-frame evaluates its Fourier series in `at` only:

```@example maps
map = Cylindrical()
data = at(map, 0.3)
[J(map, data, q¹, 0.0) for q¹ in (1.0, 2.0, 3.0)]
```

The result of `J` is a number, and the other results are static arrays. A call with floating-point
numbers of `Float32` or `Float64` allocates nothing.

## Number types

The result has the wider type of the map and the point. Integers give floating-point results:

```@example maps
typeof(to_cartesian(StraightCylinder(3.0f0), [1, 0, 2])),
typeof(to_cartesian(StraightCylinder(3.0f0), [1.0, 0.0, 2.0]))
```

Dual numbers of `ForwardDiff` pass through every function, so a caller gets second derivatives of a
map by differentiating `DF`.

## Invalid points

A point with another length throws a `DimensionMismatch`, and one whose indices do not start at 1
throws an `ArgumentError`. A `NaN` passes to the result. An infinite ``ζ`` throws a `DomainError` in the
cylindrical map and the G-frame.

Where the Jacobian is zero, `g♯` is not finite. No function tests for it, because a caller that needs
only the tangents at such a point has no use for the test:

```@example maps
DF(map, [0.0, 0.5, 0.0]), J(map, [0.0, 0.5, 0.0]), g♯(map, [0.0, 0.5, 0.0])
```
