# G-frames and their data

A [`GFrame`](@ref) is given by a closed curve ``\mathbf X_0`` and two vectors ``\mathbf N`` and
``\mathbf B`` along it. The vectors span the plane of ``q^1`` and ``q^2``. They need not be orthogonal
or of unit length, and the curve need not be a magnetic axis. The frame was introduced for the
equilibrium code GVEC by F. Hindenlang, G. G. Plunk and O. Maj, *Computing MHD equilibria of
stellarators with a flexible coordinate frame*, Plasma Physics and Controlled Fusion 67(4), 2025,
[doi:10.1088/1361-6587/adba11](https://doi.org/10.1088/1361-6587/adba11).

## An example

The curve winds around a circle, three times in one turn. ``\mathbf N`` points outwards, and
``\mathbf B`` points down, so that ``\mathbf N``, ``\mathbf B`` and the direction of the curve are
right-handed:

```@example gframe
using CoordinateMaps, LinearAlgebra
using CoordinateMaps: to_cartesian, J

X₀(ζ) = [(3 + 0.3cos(3ζ)) * cos(ζ), (3 + 0.3cos(3ζ)) * sin(ζ), 0.3sin(3ζ)]
N(ζ) = [cos(ζ), sin(ζ), 0]
B(ζ) = [0, 0, -1]
nothing # hide
```

`ζ` holds the angles of *one* field period. The three matrices hold the values on *one full turn*,
period after period:

```@example gframe
nfp, n = 3, 5
ζ = [(j - 1) * 2π / (nfp * n) for j in 1:n]
full_turn = [z + 2π * k / nfp for k in 0:(nfp - 1) for z in ζ]
samples(f) = reduce(hcat, f.(full_turn))

frame = GFrame(ζ, samples(X₀), samples(N), samples(B), nfp)
size(samples(X₀))
```

The map agrees with the curve and the vectors between the samples, because 5 points resolve the one
harmonic of this curve:

```@example gframe
norm(to_cartesian(frame, [0.2, 0.1, 1.0]) - (X₀(1.0) + 0.2N(1.0) + 0.1B(1.0))) < 1e-14,
J(frame, [0.2, 0.1, 1.0]) > 0
```

## The form of the data

| argument | form |
|:--|:--|
| `ζ` | an odd number `n` of angles in equal steps of ``2π/(n\,n_\mathrm{fp})``; the first one is free |
| `axis`, `N`, `B` | matrices of the size `(3, nfp * n)`; the column `k * n + j` belongs to `ζ[j] + 2πk/nfp` |
| `nfp` | the number of field periods, at least 1 |

The rows are the Cartesian components ``x``, ``y`` and ``z``. A file that holds one field period only
does not have this form: the caller builds the other periods by turning the data about the ``z`` axis.
The constructor copies what it needs.

The number of points is odd because the highest harmonic of an even number of points is not
determined by the data. The `n` samples resolve ``(n-1)/2`` harmonics of the field period. For data
with more, the error between the samples falls with the size of the harmonics that are left out; see
[Interpolation in the turning frame](../mathematics/interpolation.md).

The constructor tests the data. It refuses

- a matrix of the wrong size, with a `DimensionMismatch`;
- an even number of points, unequal steps, an entry that is not finite, numbers that are not real,
  dual numbers, an abstract element type such as `Real`, and data that are not periodic, with an
  `ArgumentError`.

The tolerance for the steps and for the periodicity is `cbrt(eps(T))^2`, which is about ``4·10^{-11}``
in `Float64` and ``2·10^{-5}`` in `Float32`. For the periodicity it is relative to the largest entry of
each matrix, so the unit of length plays no role. For the steps it is relative to ``1 + |ζ_j|``.
Data from a file with 12 digits pass in `Float64`, and fail in `BigFloat`, whose tolerance is far
smaller. Convert data of mixed precision to one type first, because the widest type sets the
tolerance.

## The direction of a field period

From one field period to the next, the curve and the vectors turn by ``2π/n_\mathrm{fp}`` about the
``z`` axis, either from ``x`` towards ``y`` or the other way. The package interpolates in a frame
that turns with them.

**For more than two field periods** the data show the direction, and the constructor finds it.

**For one and two field periods they do not**, because a rotation by ``2π`` or by ``π`` is the same
in both directions. The constructor then takes the frame that turns ``x`` towards ``y`` with growing
``ζ``. At the samples the map agrees with the data in any case. Between the samples the interpolant
depends on this choice. Data that turn the other way have more harmonics in this frame: two more of the
field period for ``n_\mathrm{fp} = 1``, and one more for ``n_\mathrm{fp} = 2``. The samples must resolve
them too.

Here a curve with one harmonic and two field periods turns from ``y`` towards ``x``. It needs two
harmonics in the frame of the constructor, so 3 points are not enough and 5 points are:

```@example gframe
Y₀(ζ) = [(3 + 0.3cos(2ζ)) * cos(ζ), -(3 + 0.3cos(2ζ)) * sin(ζ), 0.3sin(2ζ)]
M(ζ) = [cos(ζ), -sin(ζ), 0]
C(ζ) = [0, 0, 1]

function largest_error(n)
    ζ = [(j - 1) * 2π / (2n) for j in 1:n]
    samples(f) = reduce(hcat, f.([ζ; ζ .+ π]))
    frame = GFrame(ζ, samples(Y₀), samples(M), samples(C), 2)
    return maximum(ζ -> norm(to_cartesian(frame, [0, 0, ζ]) - Y₀(ζ)), range(0, 2π; length = 100))
end

largest_error(3) > 0.1, largest_error(5) < 1e-13
```

Where the data of one or two field periods turn from ``y`` towards ``x``, use more points, or reflect
the data: with the sign of ``y`` changed, they turn from ``x`` towards ``y``. The map then gives the
reflected geometry. To get the original one back, change the sign of the second component of
`to_cartesian` and of the second row of `DF`. The Jacobian `J` of the original map has the other
sign, and `g♭` and `g♯` are the same. With the reflection, 3 points are enough for the curve above:

```@example gframe
S = Diagonal([1, -1, 1])
ζ₃ = [(j - 1) * 2π / 6 for j in 1:3]
reflected(f) = S * reduce(hcat, f.([ζ₃; ζ₃ .+ π]))
mirror = GFrame(ζ₃, reflected(Y₀), reflected(M), reflected(C), 2)
q = [0.2, 0.1, 1.0]
norm(S * to_cartesian(mirror, q) - (Y₀(1.0) + 0.2M(1.0) + 0.1C(1.0))) < 1e-14, -J(mirror, q) > 0
```

## Limits

- The map is valid where its Jacobian is not zero and keeps its sign. The constructor does not test it,
  because it does not know the range of ``q^1`` and ``q^2``. It also accepts data whose Jacobian is zero
  on the curve, such as a zero vector or two parallel vectors. Such a map is valid in no neighbourhood
  of the curve.
- Three vectors along a curve are data and not a construction: the package computes no frame from the
  curve alone.
