# The contract of a map, tested at given points. The extension for ForwardDiff makes this the method of
# `GeometricBase.interface_violations` for a map, with `jacobian = ForwardDiff.jacobian`.

const Violation = @NamedTuple{f::Symbol, kind::Symbol, detail::String}

function map_violations(jacobian, map::AbstractReferenceMap, points)
    isempty(points) && throw(ArgumentError("interface_violations needs at least one point"))
    found = Violation[]
    for q in points
        coords = coordinates(q)
        T = float(promote_type(typeof.(coords)...))
        x = SVector{3, T}(coords)
        append!(found, map_violations_at(jacobian, map, x))
    end
    return found
end

function map_violations_at(jacobian, map, x)
    found = Violation[]
    data = at(map, x[3])
    y = to_cartesian(map, data, x[1], x[2])
    F = DF(map, data, x[1], x[2])
    y isa StaticVector{3} || push!(found,
        (; f = :to_cartesian, kind = :type,
            detail = "the position at $x is a $(typeof(y)), not a static vector of length 3"))
    F isa StaticMatrix{3, 3} || push!(found,
        (; f = :DF, kind = :type,
            detail = "the matrix at $x is a $(typeof(F)), not a static matrix of size (3, 3)"))
    # Only a vector of length 3 and a 3 × 3 matrix with indices from 1 can be compared.
    comparable = y isa AbstractVector && length(y) == 3 &&
                 F isa AbstractMatrix && axes(F) == (1:3, 1:3)
    comparable || return found

    D = jacobian(x -> SVector{3}(to_cartesian(map, at(map, x[3]), x[1], x[2])), x)
    for i in 1:3
        error = norm(F[:, i] - D[:, i])
        error ≤ 1000 * eps(eltype(D)) * (norm(D[:, i]) + norm(y)) || push!(found,
            (; f = :DF, kind = :derivative,
                detail = "column $i at $x differs by $error from the derivative of to_cartesian"))
    end
    return found
end
