# First example

The volume of a torus with a circular cross-section is ``2π^2 R a^2``, with the major radius ``R`` and
the minor radius ``a``. This example computes it from the Jacobian of a map.

[`Cylindrical`](@ref) takes the radius ``q^1``, the height ``q^2`` and the angle ``ζ`` to a point in
space:

```@example first
using CoordinateMaps
using CoordinateMaps: to_cartesian, DF, J, g♭

map = Cylindrical()
q = [2.0, 0.5, 0.0]
to_cartesian(map, q)
```

The columns of `DF` are the tangents in ``q^1``, ``q^2`` and ``ζ``:

```@example first
DF(map, q)
```

The Jacobian is the radius, and the metric is diagonal:

```@example first
J(map, q), g♭(map, q)
```

The cross-section is the disc ``q^1 = R + ρ\cos θ``, ``q^2 = ρ\sin θ`` with ``0 ≤ ρ ≤ a``. Its area
element is ``ρ\,dρ\,dθ``, so the volume is the integral of ``ρ J`` over ``ρ``, ``θ`` and ``ζ``. The
midpoint rule is enough for this integrand. The data of the map at one angle serve all points of the
cross-section, so the loop calls [`at`](@ref CoordinateMaps.at) once for each ``ζ``:

```@example first
using CoordinateMaps: at

function volume(map, R, a; nρ = 32, nθ = 16, nζ = 8)
    V = 0.0
    for ζ in (1:nζ) .* (2π / nζ)
        data = at(map, ζ)
        for θ in (1:nθ) .* (2π / nθ), ρ in ((1:nρ) .- 1 / 2) .* (a / nρ)
            V += ρ * J(map, data, R + ρ * cos(θ), ρ * sin(θ))
        end
    end
    return V * (a / nρ) * (2π / nθ) * (2π / nζ)
end

volume(map, 3.0, 1.0), 2π^2 * 3.0
```

Another map needs no change of the function. In a periodic cylinder of the length ``2πR``, the same
cross-section gives the same volume:

```@example first
volume(StraightCylinder(2π * 3.0), 3.0, 1.0)
```

[The three maps](maps.md) describes the maps, and [Conventions](conventions.md) the signs.
