"""
Coordinate maps of toroidal and cylindrical domains in Julia, with their derivatives, metrics and
Jacobians.

The package exports the types [`AbstractReferenceMap`](@ref), [`StraightCylinder`](@ref),
[`Cylindrical`](@ref) and [`GFrame`](@ref). The functions [`at`](@ref CoordinateMaps.at),
[`to_cartesian`](@ref CoordinateMaps.to_cartesian), [`DF`](@ref CoordinateMaps.DF),
[`J`](@ref CoordinateMaps.J), [`g♭`](@ref CoordinateMaps.g♭) and [`g♯`](@ref CoordinateMaps.g♯) are
public and not exported.
"""
module CoordinateMaps

using FunctionSpacesBase: AbstractCoordinateMap
using LinearAlgebra: det, norm
using StaticArrays: SMatrix, SVector, StaticMatrix, StaticVector, @SMatrix

export AbstractReferenceMap, StraightCylinder, Cylindrical, GFrame
public at, to_cartesian, DF, J, g♭, g♯

include("reference_map.jl")
include("conformance.jl")
include("maps/straight_cylinder.jl")
include("maps/cylindrical.jl")
include("maps/g_frame.jl")

end
