# CoordinateMaps

```@docs
CoordinateMaps
```

A reference map takes two coordinates ``q^1``, ``q^2`` in a plane and an angle ``ζ`` to a point in
space. The package holds three maps: a periodic [straight cylinder](@ref StraightCylinder),
[cylinder coordinates](@ref Cylindrical) and the [G-frame](@ref GFrame), a frame along a closed curve.
Each map gives its position and its three tangents. The Jacobian, the metric and its inverse follow.
No map assumes nested surfaces.

The manual starts with a [first example](manual/first_example.md). It then describes
[the three maps](manual/maps.md), [the data of a G-frame](manual/g_frame.md),
[how a package adds its own map](manual/extending.md) and [the conventions](manual/conventions.md).

The mathematical half derives what the code evaluates:
[the Jacobian and the metric of a frame](mathematics/frames.md),
[the field periods](mathematics/field_periods.md) and
[the interpolation of a G-frame](mathematics/interpolation.md).

The [reference](reference.md) holds the docstrings of all public names.
