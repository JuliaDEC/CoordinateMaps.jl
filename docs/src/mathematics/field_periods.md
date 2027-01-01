# Field periods

This page belongs to the test of the periodicity and to the choice of the direction in
[`GFrame`](@ref).

## Setting

Let ``N_p ≥ 1`` be the number of field periods, `nfp` in the code, and ``a = 2π/N_p``. Let

```math
R(α) = \begin{pmatrix} \cos α & -\sin α & 0\\ \sin α & \cos α & 0\\ 0 & 0 & 1\end{pmatrix}
```

be the rotation about the ``z`` axis that takes ``x`` towards ``y`` for small ``α > 0``. A frame has
``N_p`` field periods if there is a direction ``σ ∈ \{1, -1\}`` with

```math
\mathbf f(q^1, q^2, ζ + a) = R(σa)\,\mathbf f(q^1, q^2, ζ).
```

For a G-frame, this is ``W(ζ + a) = R(σa)\,W(ζ)`` with the matrix ``W = (\mathbf X_0\;\mathbf N\;\mathbf B)``: take
``(q^1, q^2) = (0, 0)``, ``(1, 0)`` and ``(0, 1)`` for one direction, and combine the columns for the other.

## What is periodic

The derivative of the condition gives ``\mathrm{DF}(ζ + a) = R(σa)\,\mathrm{DF}(ζ)``. A rotation has the
determinant 1, and ``R^⊤R = I``. Therefore

```math
J(ζ + a) = J(ζ), \qquad g^♭(ζ + a) = \mathrm{DF}^⊤R^⊤R\,\mathrm{DF} = g^♭(ζ),
```

and an integral of such quantities over one turn is ``N_p`` times the integral over one period. The
note that [Frames, Jacobians and metrics](frames.md) names, which is not public, proves this for the
composed map, in `prop:periods`. For ``N_p > 1`` the position itself does not have the period ``a``,
except on the ``z`` axis.

## The turning frame

Let ``U(ζ) = R(-σζ)\,W(ζ)``. Rotations about one axis commute and their angles add, so

```math
U(ζ + a) = R(-σζ - σa)\,R(σa)\,W(ζ) = U(ζ).
```

In the frame that turns with the field periods, the data have the period ``a`` in every component. The
constructor turns all samples back in this way and compares the periods with the first one. The
largest difference of a column of ``W``, divided by the largest entry of this column over all samples,
must not exceed the tolerance. Each column has its own size, because a large curve must not hide a fault of a vector.

## The direction

Let the data turn in the direction ``σ``, and test them with ``-σ``. The two conditions differ by

```math
R(σa)\mathbf v - R(-σa)\mathbf v = 2\sin(σa)\,\mathbf e_z × \mathbf v,
```

since ``R(α)\mathbf v`` has the part ``\sin α\;\mathbf e_z × \mathbf v`` and its other parts are even in ``α``. Its length
is ``2|\sin a|\,|\mathbf v_⊥|``, with the part ``\mathbf v_⊥`` of ``\mathbf v`` in the plane of ``x`` and ``y``.

- **``N_p ≥ 3``.** Here ``0 < a ≤ 2π/3``, so ``\sin a > 0``. The wrong direction fails for every vector
  that is not parallel to ``z``. The data decide the direction, and the constructor takes the one with
  the smaller deviation over all three columns. If all columns are parallel to ``z`` for all ``ζ``, both
  directions give the same map.
- **``N_p ≤ 2``.** Here ``a = 2π`` or ``a = π``, and ``\sin a = 0``. Both directions pass for all data. The
  constructor takes ``σ = 1``.

For ``N_p ≤ 2`` the two turning frames differ, and so do the interpolants. Let ``U_-`` belong to ``σ = -1``
and ``U_+`` to ``σ = 1``. Then

```math
U_+(ζ) = R(-ζ)\,W(ζ) = R(-2ζ)\,U_-(ζ).
```

The entries of ``R(-2ζ)`` have the mode number 2, which is the harmonic ``2/N_p`` of a field period. If
``U_-`` has ``K`` harmonics, ``U_+`` has up to ``K + 2/N_p``: two more for one field period and one more
for two. With ``n`` samples per period, the interpolation is exact in the frame of the constructor if
``(n - 1)/2 ≥ K + 2/N_p``.

## What is proved, measured and assumed

| statement | status |
|:--|:--|
| ``U`` has the period ``a``; ``J`` and ``g^♭`` have it too | proved above |
| The data decide the direction for ``N_p ≥ 3``, and not for ``N_p ≤ 2`` | proved above |
| Data of the other direction need ``2/N_p`` more harmonics | proved above; the tests measure it for one and two field periods |
| The tolerance `cbrt(eps(T))^2` separates round-off from a fault | assumed; the tests accept `Float64` data with 12 digits and refuse a shift of ``10^{-3}`` |
