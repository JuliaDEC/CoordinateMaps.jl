# Interpolation in the turning frame

This page belongs to the constructor of [`GFrame`](@ref) and to its method of
[`at`](@ref CoordinateMaps.at). The note that the other pages follow, which is not public,
has no statement on this interpolation, so this page derives it.

## The problem

Let ``U(ζ) = R(-σζ)\,W(ζ)`` be the data in the turning frame, with the period ``a = 2π/N_p``
([Field periods](field_periods.md)). The samples are ``U_j = U(ζ_j)`` at

```math
ζ_j = ζ_1 + (j - 1)\,\frac{a}{n}, \qquad j = 1, \dots, n, \qquad n = 2K + 1 .
```

We look for the trigonometric polynomial of one field period with ``K`` harmonics,

```math
U_K(ζ) = C_0 + \sum_{k=1}^K \bigl(C_k\cos(kN_pζ) + S_k\sin(kN_pζ)\bigr),
```

that takes the values ``U_j`` at ``ζ_j``. The coefficients are 3 × 3 matrices, one column for each of
``\mathbf X_0``, ``\mathbf N`` and ``\mathbf B``. The code calls them `mean`, `cosines` and `sines`.

## The coefficients

For an integer ``m``, the geometric sum gives

```math
\sum_{j=1}^n e^{imN_pζ_j} = e^{imN_pζ_1}\sum_{j=0}^{n-1} e^{2πimj/n}
 = \begin{cases} n\,e^{imN_pζ_1}, & n \text{ divides } m,\\ 0, & \text{otherwise.}\end{cases}
```

Let ``1 ≤ k, l ≤ K``. Then ``k + l`` and ``|k - l|`` are at most ``2K < n``, and ``n`` divides none of them
except ``k - l = 0``. With ``2\cos α\cos β = \cos(α-β) + \cos(α+β)`` and the two similar identities,

```math
\sum_j \cos(kN_pζ_j)\cos(lN_pζ_j) = \sum_j \sin(kN_pζ_j)\sin(lN_pζ_j) = \frac n2\,δ_{kl}, \qquad
\sum_j \cos(kN_pζ_j)\sin(lN_pζ_j) = 0,
```

and the sum of each of these modes alone is zero. The ``n`` modes are orthogonal on the samples, for every
offset ``ζ_1``. They are therefore a basis of ``\mathbb R^n``: the interpolant exists and is unique. The
product with each mode gives

```math
C_0 = \frac1n\sum_j U_j, \qquad
C_k = \frac2n\sum_j \cos(kN_pζ_j)\,U_j, \qquad
S_k = \frac2n\sum_j \sin(kN_pζ_j)\,U_j .
```

**Why ``n`` is odd.** For even ``n``, the harmonic ``k = n/2`` has
``\cos(kN_pζ_j + φ) = (-1)^{j-1}\cos(kN_pζ_1 + φ)``. On the samples, its sine and its cosine are both
multiples of one vector, so the data do not determine both. Its derivative would depend on an arbitrary choice.

## The map and its derivative

The columns of the map are ``W_K(ζ) = R(σζ)\,U_K(ζ)``, and the product rule gives

```math
W_K' = \frac{d R(σζ)}{dζ}\,U_K + R(σζ)\,U_K', \qquad
\frac{d R(σζ)}{dζ} = \begin{pmatrix} -\sin ζ & -σ\cos ζ & 0\\ σ\cos ζ & -\sin ζ & 0\\ 0 & 0 & 0\end{pmatrix},
```

because ``\cos(σζ) = \cos ζ`` and ``\sin(σζ) = σ\sin ζ``, and

```math
U_K' = \sum_{k=1}^K kN_p\,\bigl(S_k\cos(kN_pζ) - C_k\sin(kN_pζ)\bigr).
```

[`at`](@ref CoordinateMaps.at) returns ``W_K`` and ``W_K'``. The derivative is that of the interpolant, so
the tangent ``\mathbf t_3`` is the exact derivative of the position that the code returns. It costs one sine
and one cosine per harmonic, and the plane coordinates enter only afterwards.

At a sample of a later field period, the map gives ``R(σ(ζ_j + la))\,U_j``, which is the datum there
because the data are periodic in the turning frame.

## The error

**Exact case.** If ``U`` has at most ``K`` harmonics, then ``U`` is itself a trigonometric polynomial that
takes the values ``U_j``. The interpolant is unique, so ``U_K = U``.

**General case.** Let ``U(ζ) = \sum_m \hat U_m e^{imN_pζ}``, with coefficients for which
``\sum_m |m|\,|\hat U_m|`` is finite. For each ``m`` there is one ``m'`` with ``|m'| ≤ K`` and
``m - m' = ln`` for an integer ``l``. On the samples,

```math
e^{imN_pζ_j} = e^{ilnN_pζ_1}\,e^{im'N_pζ_j},
```

since ``lnN_p(j-1)a/n = 2πl(j-1)``. The right-hand side is a trigonometric polynomial with at most ``K``
harmonics, so it is the interpolant of the left-hand side. For ``|m| ≤ K`` both are equal. For ``|m| > K``
they differ by at most 2 in absolute value, and their derivatives by at most
``N_p(|m| + |m'|) ≤ 2N_p|m|``. The interpolation is linear, so

```math
|U - U_K| ≤ 2\sum_{|m|>K}|\hat U_m|, \qquad
|U' - U_K'| ≤ 2N_p\sum_{|m|>K}|m|\,|\hat U_m| .
```

``R`` preserves lengths, and so does ``dR/dζ`` in the plane of ``x`` and ``y``. Hence ``W - W_K`` satisfies the first
bound, and ``W' - W_K'`` the sum of both.

**Order of convergence.** For data that are analytic in a strip around the real axis, ``|\hat U_m|`` falls
geometrically, and so does the error. If ``|\hat U_m| ≤ c\,|m|^{-r-1}`` with ``r > 1``, the sums are
bounded by integrals, and

```math
|U - U_K| ≤ \frac{4c}{r}\,K^{-r}, \qquad |U' - U_K'| ≤ \frac{4cN_p}{r-1}\,K^{1-r} .
```

The derivative loses one order. For ``r ≤ 1`` the second bound fails. A frame whose vectors jump, as a Frenet
frame does at an inflection point, is outside the assumptions.

**Round-off.** The phase ``kN_pζ`` carries the rounding of ``ζ``. The error of ``U_K`` from this source
grows like ``ε\,KN_p|ζ|``, so an angle near zero is more accurate than the same angle after many turns.

## What is proved, measured and assumed

| statement | status |
|:--|:--|
| The coefficients, the uniqueness and the exact case | proved above, for angles in exactly equal steps |
| The two bounds of the error | proved above; the tests compare both with the error for ``e^{\cos N_pζ}`` and ``K = 1, \dots, 5`` |
| Angles with an error within the tolerance of the constructor change the map by an amount of the same order | assumed |
| The round-off stays below 200 ``ε`` for the position and 2000 ``ε`` for the tangents | measured in the tests, for up to 9 points per period, ``N_p ≤ 5`` and ``\lvert ζ\rvert ≤ 4`` |
