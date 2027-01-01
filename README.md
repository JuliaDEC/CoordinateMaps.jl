# CoordinateMaps

[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://JuliaDEC.github.io/CoordinateMaps.jl/dev/)
[![Build Status](https://github.com/JuliaDEC/CoordinateMaps.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/JuliaDEC/CoordinateMaps.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Documentation](https://github.com/JuliaDEC/CoordinateMaps.jl/actions/workflows/Documenter.yml/badge.svg?branch=main)](https://github.com/JuliaDEC/CoordinateMaps.jl/actions/workflows/Documenter.yml?query=branch%3Amain)
[![Coverage](https://codecov.io/gh/JuliaDEC/CoordinateMaps.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/JuliaDEC/CoordinateMaps.jl)

Coordinate maps of toroidal and cylindrical domains in Julia, with their derivatives, metrics and
Jacobians. The maps are a periodic straight cylinder, cylinder coordinates, and a frame along a closed
curve (G-frame). Other packages can add their own.

```julia
using CoordinateMaps
using CoordinateMaps: to_cartesian, DF, J

q = [2.0, 0.5, 0.0]            # two coordinates in a plane and an angle
to_cartesian(Cylindrical(), q) # the position
DF(Cylindrical(), q)           # its three tangents, as columns
J(Cylindrical(), q)            # the Jacobian, 2.0
```

The [documentation](https://JuliaDEC.github.io/CoordinateMaps.jl/dev/) has a manual, with a page on
how a package adds a map, and the mathematics of the maps. The package requires Julia 1.13.

The package is under construction and is not registered.
