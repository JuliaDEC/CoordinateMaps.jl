# Frames, Jacobians and metrics

This page belongs to [`AbstractReferenceMap`](@ref) and its functions, and to the three maps. Labels
such as `prop:frame` name the same statement in the note *Three-dimensional MHD equilibria with nested
surfaces: definitions and derivations*, which this page follows. The note is not public, and the
derivations on this page do not need it.

## Setting

Let ``U ⊂ \mathbb R^2`` be open. A frame is a twice continuously differentiable map
``\mathbf f(q^1, q^2, ζ)`` from ``U × \mathbb R`` to ``\mathbb R^3`` (`def:frame`). The note demands that it is
``2π``-periodic in ``ζ``. The straight cylinder is periodic up to the translation by ``L`` along ``z``,
which identifies its two ends. Its tangents are constant, and everything below holds for it.

With ``q^3 = ζ``, the tangents are ``\mathbf t_i = ∂_i\mathbf f``. The code stores them as the columns of

```math
\mathrm{DF} = (\mathbf t_1\;\mathbf t_2\;\mathbf t_3).
```

The Jacobian is ``J = \mathbf t_1·(\mathbf t_2 × \mathbf t_3)``. This is the expansion of a determinant, so

```math
J = \det \mathrm{DF}.
```

The metric is ``g_{ij} = \mathbf t_i·\mathbf t_j``. The entry ``(i, j)`` of ``\mathrm{DF}^⊤\mathrm{DF}`` is the
product of the columns ``i`` and ``j`` of ``\mathrm{DF}``, so

```math
g^♭ = \mathrm{DF}^⊤\,\mathrm{DF}, \qquad \det g^♭ = J^2 .
```

Where ``J ≠ 0``, the map is a local diffeomorphism by the inverse function theorem, and

```math
g^♯ = (g^♭)^{-1} = \mathrm{DF}^{-1}\,\mathrm{DF}^{-⊤}.
```

The rows of ``\mathrm{DF}^{-1}`` are the gradients ``∇q^i``, because ``∇q^i·\mathbf t_j = δ^i_j``. The entries of
``g^♯`` are their products.

**Why the code inverts ``\mathrm{DF}``.** In the 2-norm the condition number of ``g^♭`` is
``κ(\mathrm{DF})^2``, because the singular values of ``\mathrm{DF}^⊤\mathrm{DF}`` are the squares of those of
``\mathrm{DF}``. An inversion of ``g^♭`` can lose twice as many digits as one of ``\mathrm{DF}``.

## Composition with two functions in the plane

An equilibrium code composes a frame with two functions ``X^1`` and ``X^2`` of ``(ρ, θ, ζ)``:

```math
\mathbf x(ρ, θ, ζ) = \mathbf f\bigl(X^1(ρ, θ, ζ),\,X^2(ρ, θ, ζ),\,ζ\bigr).
```

The chain rule gives (`prop:frame`)

```math
(∂_ρ\mathbf x\;∂_θ\mathbf x\;∂_ζ\mathbf x) = \mathrm{DF}\;M, \qquad
M = \begin{pmatrix} X^1_ρ & X^1_θ & X^1_ζ\\ X^2_ρ & X^2_θ & X^2_ζ\\ 0 & 0 & 1\end{pmatrix}.
```

Therefore the Jacobian of ``\mathbf x`` is ``\det M · J = (X^1_ρ X^2_θ - X^1_θ X^2_ρ)\,J``, and its metric is
``M^⊤ g^♭ M``. The position and ``\mathrm{DF}`` are all that such a code needs from a frame. The sign of ``J``
enters the sign of the composed Jacobian, which is why the code keeps it. This package does not
know ``X^1`` and ``X^2`` and does not test the composed map.

## The three frames

The statements of this section are `prop:frames`.

**The straight cylinder** ``\mathbf f = (q^1, q^2, Lζ/2π)`` has the tangents ``(1, 0, 0)``, ``(0, 1, 0)`` and
``(0, 0, L/2π)``. Hence ``J = L/2π`` and ``g^♭ = \operatorname{diag}(1, 1, (L/2π)^2)``.

**Cylinder coordinates** ``\mathbf f = (q^1\cos ζ, -q^1\sin ζ, q^2)`` have the tangents

```math
\mathbf t_1 = (\cos ζ, -\sin ζ, 0), \qquad \mathbf t_2 = (0, 0, 1), \qquad
\mathbf t_3 = (-q^1\sin ζ, -q^1\cos ζ, 0).
```

They are orthogonal, so ``g^♭ = \operatorname{diag}(1, 1, (q^1)^2)``. The product
``\mathbf t_2 × \mathbf t_3 = (q^1\cos ζ, -q^1\sin ζ, 0) = q^1\,\mathbf t_1`` gives ``J = q^1``. At ``q^1 = 0`` the third
tangent is zero and ``g^♯`` does not exist.

**The G-frame** ``\mathbf f = \mathbf X_0(ζ) + q^1\mathbf N(ζ) + q^2\mathbf B(ζ)`` has the tangents

```math
\mathbf t_1 = \mathbf N, \qquad \mathbf t_2 = \mathbf B, \qquad
\mathbf t_3 = \mathbf X_0' + q^1\mathbf N' + q^2\mathbf B',
```

with the derivative in ``ζ``. The cyclic symmetry of the triple product gives

```math
J = (\mathbf N × \mathbf B)·(\mathbf X_0' + q^1\mathbf N' + q^2\mathbf B').
```

This is affine in ``(q^1, q^2)``. Let ``(\mathbf N × \mathbf B)·\mathbf X_0' > 0`` for all ``ζ``. The minimum over
one turn is positive, because the function is continuous and periodic. The other two terms are at most
a constant times ``|(q^1, q^2)|``. Hence ``J > 0`` in a neighbourhood of the curve, and nothing ensures
it further away.

In code, [`at`](@ref CoordinateMaps.at) returns the matrix ``W = (\mathbf X_0\;\mathbf N\;\mathbf B)`` and its
derivative ``W'``. Then

```math
\mathbf f = W\begin{pmatrix}1\\q^1\\q^2\end{pmatrix}, \qquad
\mathbf t_3 = W'\begin{pmatrix}1\\q^1\\q^2\end{pmatrix}.
```

[Field periods](field_periods.md) and [Interpolation in the turning frame](interpolation.md) say how
``W`` follows from the data.

## The conformance test

`interface_violations` compares the columns ``F_i`` of `DF` with the columns ``D_i`` of the
derivative of ``\mathbf f`` by dual numbers. This derivative is exact up to round-off and uses the code of the
position alone. An entry is reported unless

```math
|F_i - D_i| ≤ 1000\,ε\,\bigl(|D_i| + |\mathbf f|\bigr)
```

with the machine precision ``ε``. The position is in the bound because its terms can cancel in the
derivative.

## What is proved, measured and assumed

| statement | status |
|:--|:--|
| The formulas for ``J``, ``g^♭``, ``g^♯`` and the three frames | proved above, in exact arithmetic |
| ``J > 0`` near the curve of a G-frame | proved above, under ``(\mathbf N × \mathbf B)·\mathbf X_0' > 0`` |
| The code agrees with the closed forms and their derivatives | measured in the tests, in `Float32`, `Float64` and `BigFloat` |
| The round-off of a correct map stays below 1000 ``ε`` in the conformance test | assumed; measured for the maps of the tests |
