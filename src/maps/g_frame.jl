"""
    GFrame(ζ, axis, N, B, nfp)

The map ``\\mathbf X_0(ζ) + q^1 \\mathbf N(ζ) + q^2 \\mathbf B(ζ)`` of a closed curve ``\\mathbf X_0`` and
two vectors along it, with `nfp` field periods. The vectors need not be orthogonal or of unit length.

`ζ` holds the angles of one field period: an odd number `n` of them, in equal steps of
``2π/(n\\,n_\\mathrm{fp})``. `axis`, `N` and `B` hold values on one full turn. They are matrices of the size
`(3, nfp * n)`, and the column `k * n + j` belongs to the angle `ζ[j] + 2πk/nfp`.

In the frame that turns with the field periods, the data are interpolated by the trigonometric
polynomial of one field period through the `n` samples. It holds `(n - 1) ÷ 2` harmonics.

**Direction.** From one field period to the next the data turn by ``±2π/n_\\mathrm{fp}`` about the
``z`` axis. For more than two field periods the constructor finds the sign from the data. For one and
two field periods the data do not decide it, and the frame turns ``x`` towards ``y`` with growing `ζ`.
The interpolant between the samples depends on this choice. Data that turn the other way have
`2 ÷ nfp` more harmonics in this frame, and the samples must resolve them too.

The constructor throws

- a `DimensionMismatch` if a matrix does not have the size `(3, nfp * n)`;
- an `ArgumentError` if `nfp` is not positive, if `n` is even or zero, if the steps of the angles
  are not equal to ``2π/(n\\,n_\\mathrm{fp})``, if an entry is not finite, if the data are not real
  numbers of a concrete type, or if the curve or a vector is not periodic. The tolerance is
  `cbrt(eps(T))^2`, about `4e-11` in `Float64`: for the periodicity relative to the largest entry of
  each matrix, and for the steps relative to `1 + abs(ζ[j])`.

`T` is the widest floating-point type of the data. Data of a lower precision miss the tolerance of a
higher one, so convert mixed data to one type first. An array with an abstract element type, such as
`Vector{Real}`, and dual numbers are refused. The map keeps no reference to the arrays.
"""
struct GFrame{T <: AbstractFloat} <: AbstractReferenceMap
    nfp::Int
    direction::Int                          # of the turning frame: 1 turns x towards y
    # Fourier coefficients of the columns X₀, N and B in the turning frame
    mean::SMatrix{3, 3, T, 9}
    cosines::Vector{SMatrix{3, 3, T, 9}}    # of cos(k nfp ζ), k = 1, 2, …
    sines::Vector{SMatrix{3, 3, T, 9}}      # of sin(k nfp ζ)

    function GFrame(ζ::AbstractVector, axis::AbstractMatrix, N::AbstractMatrix,
            B::AbstractMatrix, nfp::Integer)
        S = promote_type(eltype(ζ), eltype(axis), eltype(N), eltype(B))
        # `float(Real)` is `Float64`, which would round the `BigFloat` entries of `Real` data.
        isconcretetype(S) && S <: Real && float(S) <: AbstractFloat || throw(ArgumentError(
            "the data of a G-frame must be real numbers with a common floating-point type, not $S"))
        T = float(S)
        foreach(Base.require_one_based_indexing, (ζ, axis, N, B))
        nfp ≥ 1 ||
            throw(ArgumentError("the number of field periods must be positive, not $nfp"))
        n = length(ζ)
        isodd(n) || throw(ArgumentError(
            "the number of points per field period must be odd, not $n"))
        for V in (axis, N, B)
            size(V) == (3, nfp * n) ||
                throw(DimensionMismatch("the curve and the two vectors " *
                                        "need the size $((3, nfp * n)), one full turn, not $(size(V))"))
        end
        all(V -> all(isfinite, V), (ζ, axis, N, B)) ||
            throw(ArgumentError("the data of a G-frame must be finite"))
        tolerance = cbrt(eps(T))^2
        period = 2 * T(π) / nfp
        all(j -> abs(ζ[j] - ζ[1] - (j - 1) * period / n) ≤ tolerance * (1 + abs(ζ[j])), 1:n) ||
            throw(ArgumentError("the angles must divide one field period into equal steps"))

        angles = [T(z) + k * period for z in ζ, k in 0:(nfp - 1)]
        samples = reshape(
            [hcat(SVector{3, T}(view(axis, :, j)), SVector{3, T}(view(N, :, j)),
                 SVector{3, T}(view(B, :, j))) for j in 1:(nfp * n)],
            n,
            Int(nfp))
        sizes = SVector{3, T}(map(V -> maximum(abs, V), (axis, N, B)))

        frames = turned_back(samples, angles, 1)
        direction = 1
        if nfp > 2
            other = turned_back(samples, angles, -1)
            if aperiodicity(other, sizes) < aperiodicity(frames, sizes)
                frames, direction = other, -1
            end
        end
        change = aperiodicity(frames, sizes)
        change ≤ tolerance ||
            throw(ArgumentError("the curve or a vector is not periodic over a " *
                                "field period: the relative change is $change"))

        # The angles of the samples make the modes orthogonal.
        U = view(frames, :, 1)
        harmonics = 1:(n ÷ 2)
        mean = sum(U) / n
        cosines = [2 * sum(cos(k * nfp * T(z)) * u for (z, u) in zip(ζ, U)) / n
                   for k in harmonics]
        sines = [2 * sum(sin(k * nfp * T(z)) * u for (z, u) in zip(ζ, U)) / n
                 for k in harmonics]
        return new{T}(nfp, direction, mean, cosines, sines)
    end
end

# The rotation about the z axis by the angle with the sine `s` and the cosine `c`.
rotation(s, c) = @SMatrix [c -s 0; s c 0; 0 0 1]

# The samples in the frame that turns in the direction `d`.
function turned_back(samples, angles, d)
    map((W, ζ) -> rotation(sincos(-d * ζ)...) * W, samples, angles)
end

# The largest change of a column from the first field period to another one, relative to its size.
function aperiodicity(frames, sizes)
    change = zero(eltype(sizes))
    for k in axes(frames, 2), j in axes(frames, 1), i in 1:3
        iszero(sizes[i]) && continue
        change = max(change, maximum(abs, frames[j, k][:, i] - frames[j, 1][:, i]) /
                             sizes[i])
    end
    return change
end

# The columns X₀, N and B at `ζ`, and their derivatives.
function at(map::GFrame{T}, ζ) where {T}
    require_finite_angle(ζ)
    z = convert(promote_type(T, typeof(ζ)), ζ)
    U = map.mean * one(z)
    U′ = zero(U)
    for k in eachindex(map.cosines)
        n = k * map.nfp
        s, c = sincos(n * z)
        U += map.cosines[k] * c + map.sines[k] * s
        U′ += map.sines[k] * (n * c) - map.cosines[k] * (n * s)
    end
    s, c = sincos(z)
    d = map.direction
    Q = rotation(d * s, c)
    Q′ = @SMatrix [-s -d*c 0; d*c -s 0; 0 0 0]
    return Q * U, Q′ * U + Q * U′
end

function to_cartesian(::GFrame, (W, _), q¹, q²)
    T = promote_type(eltype(W), typeof(q¹), typeof(q²))
    return W * SVector{3, T}(one(T), q¹, q²)
end

function DF(::GFrame, (W, W′), q¹, q²)
    T = promote_type(eltype(W′), typeof(q¹), typeof(q²))
    return hcat(W[:, 2], W[:, 3], W′ * SVector{3, T}(one(T), q¹, q²))
end
