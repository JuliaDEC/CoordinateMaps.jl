# Closed forms and test maps. The file that includes this one has `CoordinateMaps`, `LinearAlgebra` and
# `StaticArrays` loaded.

# The columns X₀, N and B of a G-frame with `nfp` field periods that turn in the direction `d`:
# a rotation times a trigonometric polynomial of one field period with two harmonics. The entries are
# rational, so each number type gets its own accuracy.
const MEAN = [10 1 1//8; 1//2 1//4 -1//3; 1//5 1//6 -1]
const COS₁ = [1 1//4 1//7; -1//3 1//9 1//5; 1//2 -1//8 1//6]
const SIN₁ = [1//4 -1//6 1//3; 1 1//5 -1//9; 2//3 1//7 1//8]
const COS₂ = [1//5 1//11 -1//8; 1//6 -1//7 1//12; -1//4 1//8 1//9]
const SIN₂ = [-1//7 1//9 1//10; 1//5 1//8 1//6; 1//3 -1//12 1//7]

function frame_columns(d, nfp, ζ)
    s, c = sincos(ζ)
    s₁, c₁ = sincos(nfp * ζ)
    s₂, c₂ = sincos(2 * nfp * ζ)
    return [c -d*s 0; d*s c 0; 0 0 1] *
           (MEAN + COS₁ * c₁ + SIN₁ * s₁ + COS₂ * c₂ + SIN₂ * s₂)
end
frame_position(d, nfp, q) = frame_columns(d, nfp, q[3]) * [1, q[1], q[2]]

# `n` angles in one field period, from an offset in steps.
function frame_angles(T, nfp, n; offset = 1 // 2)
    return [(j + T(offset)) * 2 * T(π) / (nfp * n) for j in 0:(n - 1)]
end

# The arguments (ζ, axis, N, B, nfp) of `GFrame` for a function that gives the three columns at an angle.
function frame_data(columns, ζ::Vector{T}, nfp) where {T}
    W = [columns(z + 2 * T(π) * k / nfp) for k in 0:(nfp - 1) for z in ζ]
    return (ζ, ntuple(i -> reduce(hcat, [w[:, i] for w in W]), 3)..., nfp)
end
function frame_data(T::Type, d, nfp, n = 5; offset = 1 // 2)
    return frame_data(ζ -> frame_columns(d, nfp, ζ), frame_angles(T, nfp, n; offset), nfp)
end

# A map without any symmetry: no column of `DF` is orthogonal to another one, and `J` changes its sign.
struct Skew <: AbstractReferenceMap end
skew_position(q) = [q[1] + 2q[2] + q[3] * q[1], 3q[2] - q[1] * q[3], q[3]^2 + q[1] * q[2]]
skew_tangents(q) = [1+q[3] 2 q[1]; -q[3] 3 -q[1]; q[2] q[1] 2q[3]]
CoordinateMaps.at(::Skew, ζ) = ζ
function CoordinateMaps.to_cartesian(::Skew, ζ, q¹, q²)
    return SVector(q¹ + 2q² + ζ * q¹, 3q² - q¹ * ζ, ζ^2 + q¹ * q²)
end
function CoordinateMaps.DF(::Skew, ζ, q¹, q²)
    return @SMatrix [1+ζ 2 q¹; -ζ 3 -q¹; q² q¹ 2ζ]
end
